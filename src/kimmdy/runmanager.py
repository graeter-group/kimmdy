"""
The Runmanager is the main entry point of the program.

It manages the queue of tasks, communicates with the
rest of the program and keeps track of global state.
"""

from __future__ import annotations

import json
from numpy.random import default_rng
import logging
import queue
import re
import shutil
import time
from copy import copy, deepcopy
from dataclasses import dataclass
from datetime import timedelta
from enum import Enum, auto
from functools import partial
from pathlib import Path
from pprint import pformat
from subprocess import CalledProcessError
from typing import Callable, Optional

from kimmdy.config import Config
from kimmdy.constants import (
    MARK_DONE,
    MARK_FAILED,
    MARK_FINISHED,
    MARK_REACION_TIME,
    MARK_STARTED,
    MARKERS,
)
from kimmdy.coordinates import break_bond_plumed, merge_top_slow_growth, place_atom
from kimmdy.kmc import (
    KMCAccept,
    KMCError,
    KMCReject,
    KMCResult,
    dummy_first_kmc,
    extrande,
    extrande_mod,
    frm,
    multi_rfkmc,
    rf_kmc,
)
from kimmdy.parsing import read_mdp, read_top, write_json, write_time_marker, write_top
from kimmdy.plugins import (
    BasicParameterizer,
    ReactionPlugin,
    parameterization_plugins,
    reaction_plugins,
)
from kimmdy.recipe import (
    Bind,
    Break,
    CustomTopMod,
    DeferredRecipeSteps,
    Place,
    RecipeCollection,
    Relax,
)
from kimmdy.tasks import Task, TaskFiles, get_plumed_out
from kimmdy.topology.topology import Topology
from kimmdy.topology.utils import get_is_reactive_predicate_from_config_f
from kimmdy.utils import (
    flatten_recipe_collections,
    get_task_directories,
    run_gmx,
    write_gro_at_reaction_time,
    write_reaction_time_marker,
)

logger = logging.getLogger(__name__)

# file types of which there will be multiple files per type
AMBIGUOUS_SUFFS = ["dat", "xvg", "log", "itp", "mdp"]
# file strings which to ignore
IGNORE_SUBSTR = [
    "_prev.cpt$",
    r"step\d+[bc]\.pdb$",
    r"\.tail$",
    r"_relax\.top$",
    r"_before_with_solvent_bonds\.top$",
    r"_before\.top$",
    r"_after\.top$",
    r"\.\d+#$",
    r"\.log$",
    "rotref",
    r"^\.",  # all hidden files
] + MARKERS
# NOTE: are there cases where we have multiple trr files?
TASKS_WITHOUT_DIR = ["place_reaction_task"]


class State(Enum):
    """State of the system.
    one of IDLE, MD, REACTION, SETUP, DONE.
    """

    SETUP = auto()
    IDLE = auto()
    MD = auto()
    REACTION = auto()
    DONE = auto()


@dataclass
class TimeInfo:
    nsteps: int
    dt: float
    trr_nst: int
    xtc_nst: int
    t_max: float


def get_existing_files(config: Config, section: str = "config") -> dict:
    """Initialize latest_files with every existing file defined in config"""
    files = {}
    attr_names = config.get_attributes()
    for attr_name in attr_names:
        attr = getattr(config, attr_name)
        if isinstance(attr, Path):
            if attr.is_dir() or not attr.exists():
                continue
            # suffix without dot
            key = attr.suffix[1:]

            # AMBIGUOUS_SUFFS -> key whole name
            if key in AMBIGUOUS_SUFFS:
                key = attr.name

            if attr_name == "plumed":
                key = "plumed"

            files[key] = attr
        elif isinstance(attr, Config):
            files.update(get_existing_files(attr, section=attr_name))

    # for starting reactions from existing trajectories,
    # we need to read the name of the plumed output file
    # from the plumed input file and interpret it
    # relative to the parent directory of the trajectory
    # or coordinate files (xtc, trr, tpr, gro).
    if section == "config" and hasattr(config, "plumed"):
        for f in ["xtc", "tpr", "trr", "gro"]:
            if hasattr(config, f):
                plumed_out = get_plumed_out(files["plumed"])
                trajectory_dir = files[f].parent
                files["plumed_out"] = trajectory_dir / plumed_out
                logger.debug(
                    f"Setting up plumed_out from {f} file. Plumed out: {plumed_out} in {trajectory_dir}"
                )
                break

    return files


class RunManager:
    """The Runmanager is the main entry point of the program.

    Manages the queue of tasks, communicates with the
    rest of the program and keeps track of global state.

    Attributes
    ----------
    config
        The configuration object.
    tasks
        Tasks from config.
    priority_tasks
        Additional tasks added during the run by other tasks.
    iteration
        Current iteration.
    state
        Current state of the system.
    recipe_collections
        Dictionary of recipe collections. Keyed by the name of the reaction plugin.
    latest_files
        Dictionary of latest files.
    histfile
        Path to history file.
    top
        Topology object.
    filehist
        List of dictionaries of TaskFiles.
    task_mapping
        Mapping of task names to runmanager methods.
    reaction_plugins
        List of initialized reaction plugins used in the sequence.
    """

    def __init__(self, config: Config):
        self.config: Config = config
        self.tasks: queue.Queue[Task] = queue.Queue()
        self.priority_tasks: queue.Queue[Task] = queue.Queue()
        self.iteration: int = -1  # start at -1 to have iteration 0 be the initial setup
        self.state: State = State.IDLE
        self.recipe_collections: dict[str, RecipeCollection] = {}
        self.kmcresult: KMCResult | None = None
        self.time: float = 0.0  # [ps]
        self.latest_files: dict[str, Path] = get_existing_files(config)
        logger.debug(f"Initialized latest files:\n{pformat(self.latest_files)}")
        self.histfile: Path = self.config.out / "kimmdy.history"
        self.cptfile: Path = self.config.out / "kimmdy.cpt"
        self.kmc_algorithm: str
        # keep track of mdp files for MD instances
        self.mdps = {}
        self.timeinfos: dict[str, TimeInfo] = {}

        with open(self.histfile, "w") as f:
            f.write("KIMMDY task file history\n")
            f.write(
                "Filepaths in the output directory are shortened to be relative to the output directory.\n\n"
            )

        logger.info(f"Initialized KIMMDY at cwd: {config.cwd}")
        logger.info(f"with output directory {config.out}")
        try:
            if self.config.changer.topology.parameterization == "basic":
                self.parameterizer = BasicParameterizer()
            else:
                self.parameterizer = parameterization_plugins[
                    self.config.changer.topology.parameterization
                ](**self.config.changer.topology.parameterization_kwargs.__dict__)
        except KeyError as e:
            raise KeyError(
                f"The parameterization tool chosen in the configuration file: "
                f"'{self.config.changer.topology.parameterization}' can not be found in "
                f"the parameterization plugins: {list(parameterization_plugins.keys())}"
            ) from e

        nrexcl = getattr(self.config.topology, "nrexcl", None)
        product_template_sources = tuple(
            getattr(self.config.topology, "product_template_sources", ["rtp"])
        )
        product_template_itp_glob = getattr(
            self.config.topology,
            "product_template_itp_glob",
            "*.itp",
        )
        transition_config = getattr(
            self.config.topology,
            "product_template_transitions",
            None,
        )
        if transition_config is None:
            product_template_transitions = {}
        elif isinstance(transition_config, dict):
            product_template_transitions = dict(transition_config)
        else:
            product_template_transitions = dict(vars(transition_config))
        self.top = Topology(
            top=read_top(self.config.top, self.config.ff),
            parametrizer=self.parameterizer,
            is_reactive_predicate_f=get_is_reactive_predicate_from_config_f(
                self.config.topology.reactive
            ),
            radicals=getattr(self.config, "radicals", None),
            residuetypes_path=getattr(self.config, "residuetypes", None),
            reactive_nrexcl=nrexcl,
            product_template_sources=product_template_sources,
            product_template_itp_glob=product_template_itp_glob,
            product_template_transitions=product_template_transitions,
            **self._topology_fix_options(),
        )
        self.filehist: list[dict[str, TaskFiles]] = [
            {"0_setup": TaskFiles(self.get_latest)}
        ]

        # Initialize reaction plugins used in the sequence
        self.reaction_plugins: list[ReactionPlugin] = []
        for name in self.config.reactions.get_attributes():
            logger.debug(f"Initializing reaction: {name}")
            Plugin = reaction_plugins[name]
            reaction_plugin = Plugin(name=name, runmng=self)
            self.reaction_plugins.append(reaction_plugin)

        self.kmc_mapping: dict[str, Callable[..., KMCResult]] = {
            "extrande": extrande,
            "rfkmc": rf_kmc,
            "frm": frm,
            "extrande_mod": extrande_mod,
            "multi_rfkmc": multi_rfkmc,
            "dummy_first": dummy_first_kmc,
        }

        self.task_mapping = {
            "md": {
                "f": self._run_md,
                "kwargs": {},
                "out": None,
            },  # name of out director is inferred from the instance
            "reactions": [
                {
                    "f": self._place_reaction_tasks,
                    "kwargs": {},
                    "out": None,
                },  # has no output directory
                {
                    "f": self._decide_recipe,
                    "kwargs": {},
                    "out": "decide_recipe",
                },
                {"f": self._apply_recipe, "kwargs": {}, "out": "apply_recipe"},
            ],
        }
        """Mapping of task names to functions and their keyword arguments."""

        self._setup_mdps()
        self._setup_tasks()

    def run(self):
        logger.info("Start run")
        self.start_time = time.time()

        if self.config.restart:
            logger.info(f"Restarting from previous run in: {self.config.out.name}")
            if (self.config.out / MARK_FINISHED).exists():
                m = f"Run in {self.config.out} already finished. Exiting."
                logger.info(m)
                return
            self._setup_restart()

        while (
            self.state is not State.DONE
            and (self.iteration <= self.config.max_tasks or self.config.max_tasks == 0)
            and (
                (time.time() - self.start_time) / 3600 < self.config.max_hours
                or self.config.max_hours == 0
            )
        ):
            next(self)

        write_time_marker(self.config.out / MARK_FINISHED, "finished")
        logger.info(
            f"Finished running last task, state: {self.state} after "
            f"{timedelta(seconds=(time.time() - self.start_time))} "
            f"In output directory {self.config.out}"
        )

    def _topology_fix_options(self) -> dict[str, bool]:
        """Read the on/off switches of the topology fixes from kimmdy.yml.

        Looks in changer.topology and returns a dict such as
        {"repeated_topology_lines": "merge", ...}, ready to pass to
        Topology(...). A switch that is not in kimmdy.yml holds its schema
        default.
        """
        changer_topology = self.config.changer.topology
        return {
            name: getattr(changer_topology, name)
            for name in (
                "repeated_topology_lines",
                "conserve_transferred_h_charge",
            )
        }

    def _radicals_after_picked_recipe(
        self, radicals: list[str], radicals_file: Path, kept_task_dirs: list[Path]
    ) -> list[str]:
        """Bring a saved radical list up to date with the reaction applied after it was saved.

        radicals.json is written in the decide step, before the chosen reaction
        is applied. If that reaction was applied before the job stopped, the
        saved list is one reaction behind. This reads the chosen reaction from
        recipes.csv in the same folder and replays it on the list: a broken
        bond makes both atoms radicals, a new bond takes both off the list.
        Returns the updated list; stops the restart if recipes.csv cannot be read.
        """
        # nothing to do unless the list comes from a decide folder whose
        # reaction was applied later (a later apply_recipe folder that wrote
        # the reaction-time marker; an apply step after a rejected choice
        # leaves an empty folder without it)
        decide_dir = radicals_file.parent
        if not decide_dir.name.endswith("_decide_recipe"):
            return radicals
        decide_nr = int(decide_dir.name.split("_")[0])
        applied = any(
            d.name.endswith("_apply_recipe")
            and int(d.name.split("_")[0]) > decide_nr
            and (d / MARK_REACION_TIME).exists()
            for d in kept_task_dirs
        )
        if not applied:
            return radicals

        # read the chosen reaction; without it the radicals are unknown
        recipes_csv = decide_dir / "recipes.csv"
        try:
            _, picked = RecipeCollection.from_csv(recipes_csv)
        except (OSError, ValueError, SyntaxError) as error:
            m = (
                f"{radicals_file} was written before the recipe of a later "
                f"apply_recipe task, and the picked recipe could not be read from "
                f"{recipes_csv} (needs save_recipes: true): {error}. Aborting restart."
            )
            logger.error(m)
            raise RuntimeError(m) from error
        if picked is None:
            return radicals

        # replay its steps on the list, in order
        updated = list(radicals)
        for step in picked.recipe_steps:
            if isinstance(step, Break):
                for atom_id in (step.atom_id_1, step.atom_id_2):
                    if atom_id not in updated:
                        updated.append(atom_id)
            elif isinstance(step, Bind):
                for atom_id in (step.atom_id_1, step.atom_id_2):
                    if atom_id in updated:
                        updated.remove(atom_id)
        logger.info(
            "Applied the recipe picked in %s to the restored radicals: %s",
            decide_dir.name,
            picked.recipe_steps,
        )
        return updated

    def _restore_restart_radicals(self, kept_task_dirs: list[Path]) -> Optional[str]:
        """Find the radicals a restarted run must continue with.

        Uses the newest radicals.json among the task folders kept for the
        restart, brought up to date with _radicals_after_picked_recipe. The
        radicals: list of kimmdy.yml is only used when no reaction has been
        applied yet, because it is the state at the start of the run. If a
        reaction was applied but no readable radicals.json exists, the
        restart stops with an error. Returns the atom ids as one
        space-separated string, as Topology expects.
        """
        # radicals.json files are looked up in the decide folders directly,
        # because get_latest("json") can also return other json files (for
        # example a sample folder's xtc cleanup record)
        restart_radicals = getattr(self.config, "radicals", None)
        radicals_files = [
            d / "radicals.json"
            for d in kept_task_dirs
            if d.name.endswith("_decide_recipe") and (d / "radicals.json").is_file()
        ]
        # a reaction was applied if an apply_recipe folder wrote the reaction-time
        # marker; when every reaction was rejected the folder exists but stays
        # empty, and the decide step writes no radicals.json either
        reaction_applied = any(
            d.name.endswith("_apply_recipe") and (d / MARK_REACION_TIME).exists()
            for d in kept_task_dirs
        )

        # no saved list: fine before the first reaction, an error after it
        if not radicals_files:
            if reaction_applied:
                m = (
                    "A reaction was already applied in this run, but no "
                    "radicals.json was found in the kept decide_recipe folders, "
                    "so the current radicals are unknown. Aborting restart."
                )
                logger.error(m)
                raise RuntimeError(m)
            logger.info(
                "No reaction applied yet; using the radicals from the config."
            )

        # otherwise read the newest saved list and bring it up to date
        else:
            radicals_file = radicals_files[-1]
            try:
                with open(radicals_file) as handle:
                    saved_radicals = json.load(handle).get("radicals")
                if not isinstance(saved_radicals, list):
                    raise ValueError("it has no 'radicals' list")
            except (OSError, TypeError, ValueError, AttributeError) as error:
                m = f"Could not restore radicals from {radicals_file}: {error}. Aborting restart."
                logger.error(m)
                raise RuntimeError(m) from error
            saved_radicals = self._radicals_after_picked_recipe(
                [str(radical) for radical in saved_radicals],
                radicals_file,
                kept_task_dirs,
            )
            restart_radicals = " ".join(saved_radicals)
            logger.info(
                "Restored %d radical atom(s) from %s",
                len(saved_radicals),
                radicals_file,
            )
        return restart_radicals

    def _setup_restart(self):
        """Set up RunManager to restart from an existing run directory"""

        task_dirs = get_task_directories(self.config.out)
        if task_dirs == []:
            # no tasks found in the output directory. this is a fresh run
            return

        logger.info(
            f"Found task directories in existing output directory ({self.config.out.name}): {[p.name for p in task_dirs]}"
        )
        logger.info(f"Task queue: {self.tasks}")

        found_restart_point = False
        restart_task_name = None
        restart_from_incomplete = False

        # restarting during or after MD except for relaxation/slow_growth MDs are valid restart points
        if hasattr(self.config.changer, "coordinates") and hasattr(
            self.config.changer.coordinates, "md"
        ):
            relax_md_name = self.config.changer.coordinates.md
        else:
            relax_md_name = None
        if hasattr(self.config, "mds"):
            md_task_names = [
                name
                for name in self.config.mds.get_attributes()
                if name != relax_md_name
            ]
        else:
            md_task_names = []

        # keep track of how often we have completed each md instance
        # such that we can later restart correctly at the latest instance
        md_instance_dir_counter = {}
        for name in md_task_names:
            md_instance_dir_counter[name] = 0

        # discover completed or half completed tasks
        logger.info("Checking for restart point in existing task dirs.")
        for task_dir in task_dirs:
            task_n, task_name = task_dir.name.split(sep="_", maxsplit=1)
            task_n = int(task_n)
            logger.info(f"Checking task: {task_n}_{task_name}")
            if (task_dir / MARK_FAILED).exists():
                m = (
                    f"Task in directory `{task_dir.name}` is indicated to "
                    "have failed. Aborting restart. Remove this task "
                    "directory if you want to restart from before the failed task."
                )
                logger.warning(m)
                inp = input(
                    "Do you want to continue and delete this task directory? [y/n]"
                )
                if inp.lower() != "y":
                    exit(1)
            elif (
                (task_dir / MARK_STARTED).exists()
                and not (task_dir / MARK_DONE).exists()
                and task_name in md_task_names
            ):
                # Continue from started but not finished md task is a valid restart point
                # if it got so far that is has written at least one checkpoint file
                checkpoint_files = list(task_dir.glob("*.cpt"))
                if len(checkpoint_files) == 0:
                    m = f"Last started but not done task is {task_dir.name}, but no checkpoint file found. Using an earlier MD or setup task as restart point instead."
                    logger.warning(m)
                    continue
                logger.info(f"Found started but not finished task {task_dir.name}.")
                logger.info(f"Will continue task {task_dir.name}")
                found_restart_point = True
                self.iteration = task_n
                restart_task_name = task_name
                restart_from_incomplete = True
                md_instance_dir_counter[task_name] += 1
                # no need to search further, as this task is unfinished
                break
            elif (
                (task_dir / MARK_STARTED).exists()
                and (task_dir / MARK_DONE).exists()
                and task_name in md_task_names
            ):
                # Continue after last finished MD task is a valid restart point
                # but continue searching for newer tasks after this
                logger.info(f"Found completed task {task_dir.name}")
                logger.info(f"Will continue after task {task_dir.name}")
                found_restart_point = True
                self.iteration = task_n
                restart_task_name = task_name
                restart_from_incomplete = False
                md_instance_dir_counter[task_name] += 1
            elif (
                (task_dir / MARK_STARTED).exists()
                and (task_dir / MARK_DONE).exists()
                and task_name == "setup"
            ):
                # Continuing just after 0_setup is a valid restart point
                found_restart_point = True
                self.iteration = task_n
                restart_task_name = task_name
                restart_from_incomplete = False
            elif (task_dir / MARK_STARTED).exists() and (task_dir / MARK_DONE).exists():
                # Completed task, but not an MD task
                pass
            elif (task_dir / MARK_STARTED).exists() and not (
                task_dir / MARK_DONE
            ).exists():
                # Started but not done task, not an MD task
                m = f"Last started but not done task is {task_dir.name}, which can not be restarted from. Restarting instead from after the last completed MD task."
                logger.info(m)
                break
            else:
                m = f"Encountered task directory {task_dir.name} but kimmdy does not know how to handle this task. Aborting restart."
                logger.error(m)
                raise RuntimeError(m)

        if not found_restart_point or not restart_task_name:
            m = "No valid restart point found in existing task directories."
            logger.error(m)
            raise RuntimeError(m)

        m = f"Restarting from iteration (task number) {self.iteration} with name {restart_task_name}"
        logger.info(m)

        # pop from the task queue until the restart point
        # all md tasks from which we may restart are in the task queue.
        # Only e.g. relax mds would just show up in the runtime prioroty queue,
        # regular md tasks are known before the run starts from the config.sequence.
        task = None
        instance = None
        found_restart_task = False
        md_instance_task_counter = {k: 0 for k in md_instance_dir_counter.keys()}
        while not self.tasks.empty():
            task = self.tasks.get()
            if task.name == restart_task_name and restart_task_name == "setup":
                # this is the case if setup ends up as the restart point
                instance = "setup"
                found_restart_task = True
                break
            if task.name == "run_md":
                instance = task.kwargs["instance"]
                md_instance_task_counter[instance] += 1
                logger.debug(
                    f"{task}, {md_instance_task_counter[instance]}, {md_instance_dir_counter[instance]}"
                )
                if (
                    instance == restart_task_name
                    and md_instance_task_counter[instance]
                    == md_instance_dir_counter[instance]
                ):
                    # restart from the last completed (or half completed) valid restart point
                    found_restart_task = True
                    # put the task back in the queue
                    if restart_from_incomplete:
                        logger.info(
                            "Restarting from incomplete task. Will continue this task."
                        )
                        # append to the front of the queue
                        task.kwargs.update({"continue_md": True})
                        self.tasks.queue.appendleft(task)
                    else:
                        logger.info("Restarting after completed task.")
                    break

        if not isinstance(task, Task) or not found_restart_task or not instance:
            m = f"Could not find task {restart_task_name} in task queue. Either '{task}' is no 'Task', restart task found state is False: '{found_restart_task}' or MD task instance is None: '{instance}'. Aborting restart."
            logger.error(m)
            raise RuntimeError(m)
        if restart_from_incomplete:
            fragment = "within"
        else:
            fragment = "after"
        logger.info(
            f"Restarting from {fragment} task {task.name} with instance {instance}"
        )

        # clean up old task directories that will be overwritten
        for task_dir in task_dirs[self.iteration + 1 :]:
            shutil.rmtree(task_dir)

        # discover after it is clear which tasks are in queue
        for task_dir in task_dirs[: self.iteration + 1]:
            task_name = "_".join(task_dir.name.split(sep="_")[1:])
            task_files = TaskFiles(
                self.get_latest, {}, {}, self.config.out / task_dir.name
            )
            self._discover_output_files(taskname=task_name, files=task_files)

        # Preserve the pre-replay restart behavior unless explicitly enabled.
        restart_radicals = getattr(self.config, "radicals", None)
        if self.config.replay_radicals_on_restart:
            logger.warning(
                "Radical replay on restart is enabled. This requires saved "
                "radical lists and, when replay is needed, recipe CSV output "
                "(save_recipes: true). Combined multi-KMC recipes, deferred "
                "recipes and custom topology modifications are not reliably "
                "supported and may cause restart failure or incorrect radical "
                "IDs. Set replay_radicals_on_restart: false to use the "
                "previous restart behavior."
            )
            restart_radicals = self._restore_restart_radicals(
                task_dirs[: self.iteration + 1]
            )

        # plumed fix
        for md_config in self.config.mds.__dict__.values():
            if getattr(md_config, "use_plumed"):
                plumed_out_name = get_plumed_out(self.latest_files["plumed"]).name
                plumed_out = self.get_latest(plumed_out_name)
                if plumed_out is not None:
                    self.latest_files["plumed_out"] = plumed_out
                    self.latest_files.pop(plumed_out_name)
                else:
                    logger.warning(
                        f"Plumed out file {plumed_out_name} not found. Continuing without it."
                    )

        # product-template settings in the same form as at a fresh start,
        # so the restarted topology is built with the same settings
        restart_transition_config = getattr(
            self.config.topology, "product_template_transitions", None
        )
        if restart_transition_config is None:
            restart_product_template_transitions = {}
        elif isinstance(restart_transition_config, dict):
            restart_product_template_transitions = dict(restart_transition_config)
        else:
            restart_product_template_transitions = dict(vars(restart_transition_config))

        # use latest top file
        top_path = self.get_latest("top")
        if top_path is None:
            m = "No topology file found in output directory."
            logger.error(m)
            raise FileNotFoundError(m)
        self.top = Topology(
            top=read_top(top_path, self.config.ff),
            parametrizer=self.parameterizer,
            is_reactive_predicate_f=get_is_reactive_predicate_from_config_f(
                self.config.topology.reactive
            ),
            radicals=restart_radicals,
            residuetypes_path=getattr(self.config, "residuetypes", None),
            reactive_nrexcl=getattr(self.config.topology, "nrexcl", None),
            product_template_sources=tuple(
                getattr(self.config.topology, "product_template_sources", ["rtp"])
            ),
            product_template_itp_glob=getattr(
                self.config.topology, "product_template_itp_glob", "*.itp"
            ),
            product_template_transitions=restart_product_template_transitions,
            **self._topology_fix_options(),
        )

        # if we restart from within an imcomplete task,
        # decrement the iteration because if will be incremented
        # when the task starts again
        if restart_from_incomplete:
            self.iteration -= 1

    def _setup_tasks(self):
        """Populates the tasks queue.
        Allows for mapping one sequence entry in the config to multiple tasks
        """
        logger.info("Building task list")
        # setup task
        task = Task(
            self,
            f=self._setup,
            kwargs={},
            out="setup",
        )
        self.tasks.put(task)

        # configured sequence
        for task_name in self.config.sequence:
            if task_name in self.config.mds.get_attributes():
                # entry is a type of MD
                md_task = self.task_mapping["md"]
                kwargs: dict = copy(md_task["kwargs"])
                kwargs.update({"instance": task_name})
                if task_name is None:
                    raise ValueError("MD task name is None")
                task = Task(
                    self,
                    f=md_task["f"],
                    kwargs=kwargs,
                    out=task_name,
                )
                self.tasks.put(task)

            elif task_name in self.config.reactions.get_attributes():
                # entry is a single reaction
                task_list = copy(self.task_mapping["reactions"])
                # 0 is place_reaction_tasks
                task_list[0] = copy(task_list[0])
                task_list[0]["kwargs"] = {"selected": task_name}

                for task_kwargs in task_list:
                    self.tasks.put(Task(self, **task_kwargs))
            elif task_name == "reactions":
                # check all reactions
                for task_kwargs in self.task_mapping["reactions"]:
                    self.tasks.put(Task(self, **task_kwargs))
            else:
                m = f"Unknown task encountered in the sequence: {task_name}"
                logger.error(m)
                raise ValueError(m)
        logger.info(f"Task list build:\n{pformat(list(self.tasks.queue), indent=8)}")

    def _setup_mdps(self):
        # parse mdps of md tasks
        if hasattr(self.config, "mds"):
            for md_name in self.config.mds.get_attributes():
                md_config = self.config.mds.attr(md_name)
                mdp_path: Path = md_config.mdp
                mdp = read_mdp(mdp_path)
                self.mdps[md_name] = mdp

        # parse mdp of trajectories used as input
        trr_path: Path | None = None
        xtc_path: Path | None = None
        if hasattr(self.config, "trr"):
            trr_path = self.config.trr
        if hasattr(self.config, "xtc"):
            xtc_path = self.config.xtc
        if hasattr(self.config, "mdp"):
            mdp_path: Path = self.config.mdp
            mdp = read_mdp(mdp_path)
            self.mdps[mdp_path.stem] = mdp
        elif trr_path is not None or xtc_path is not None:
            # if mdp is not defined, try to infer it from the name of the input trr or xtc
            if trr_path is not None:
                mdp_path = trr_path.with_suffix(".mdp")
            elif xtc_path is not None:
                mdp_path = xtc_path.with_suffix(".mdp")
            else:
                m = "No trr or xtc file defined in the config. Specify the path to the mdp file manually with the mdp: option in the config."
                logger.error(m)
                raise FileNotFoundError(m)
            if not mdp_path.exists():
                m = f"MDP file for {trr_path} with name {mdp_path} does not exist. Specify the path to the mdp file manually with the mdp: option in the config."
                logger.error(m)
                raise FileNotFoundError(m)
            mdp = read_mdp(mdp_path)
            self.mdps[mdp_path.stem] = mdp

        # validate
        relax_md = None
        relax_is_slow_growth = {}
        if hasattr(self.config.changer.coordinates, "md"):
            relax_config = self.config.changer.coordinates
            relax_md = relax_config.md
            relax_is_slow_growth[relax_md] = (
                relax_config.slow_growth is not False
            )  # it's either morse_only or True
        md_names = (
            self.config.mds.get_attributes() if hasattr(self.config, "mds") else []
        )
        for k, v in self.mdps.items():
            # only mds run by kimmdy get the edissoc_gromacs copy for grompp
            if (
                v.get("morse") is True
                and k in md_names
                and not hasattr(self.config, "edissoc_gromacs")
            ):
                m = f"MDP file for {k} sets morse = yes, but edissoc_gromacs is not set in the config. GROMACS will use its built-in edissoc.dat."
                logger.warning(m)

            if k == relax_md and relax_is_slow_growth.get(k) is True:
                if v.get("free-energy") is not True:
                    m = f"Specified relaxation md {relax_md} designated as slow-growth md, but its mdp file doesn't set free-energy = true/yes."
                    logger.error(m)
                    raise ValueError(m)
                if v.get("gen-vel") is True:
                    m = f"Specified relaxation md {relax_md} has gen-vel true, which may make the trajectory less continuous and the transition."
                    logger.warning(m)

            nsteps = v.get("nsteps")
            dt = v.get("dt")
            trr_nst = v.get("nstxout")
            xtc_nst = v.get("nstxtcout")
            if xtc_nst is None:
                xtc_nst = v.get("nstxout-compressed")
            if nsteps is None:
                m = f"MDP file for {k} does not contain nsteps."
                logger.error(m)
                raise ValueError(m)
            if dt is None:
                m = f"MDP file for {k} does not contain dt."
                logger.error(m)
                raise ValueError(m)
            if xtc_nst is None:
                m = f"MDP file for {k} does not contain nstxtcout or nstxout-compressed."
                logger.error(m)
                raise ValueError(m)
            if trr_nst is None:
                m = f"MDP file for {k} does not contain nstxout."
                logger.error(m)
                raise ValueError(m)
            else:
                trr_nst = int(trr_nst)

            if trr_nst == 0:
                vout = v.get("nstvout")
                fout = v.get("nstfout")
                if vout is not None and vout != 0:
                    m = f"nstvout is {vout} for mdp {k}, but nstxout is 0. This will create useless trr files."
                    logger.error(m)
                    raise ValueError(m)
                if fout is not None and fout != 0:
                    m = f"nstfout is {fout} for mdp {k}, but nstxout is 0. This will create useless trr files."
                    logger.error(m)
                    raise ValueError(m)
                m = "This MD will not write trr files because nstxout is 0. This will be a pure xtc run."
                logger.warning(m)

            # keep track of time info for each md instance
            self.timeinfos[k] = TimeInfo(
                nsteps=int(nsteps),
                dt=float(dt),
                trr_nst=trr_nst,
                xtc_nst=int(xtc_nst),
                t_max=int(nsteps) * float(dt),
            )

    def get_latest(self, suffix: str) -> Path | None:
        """Returns path to latest file of given type.

        For .dat files (in general ambiguous extensions) use full file name.
        Return None if file is not found.
        """
        logger.debug("Getting latest suffix: " + suffix)
        try:
            path = self.latest_files[suffix]
            logger.debug("Found: " + str(path))
            return path
        except Exception:
            m = f"File {suffix} requested but not found!"
            logger.warning(m)
            return None

    def __iter__(self):
        return self

    def __next__(self):
        if self.tasks.empty() and self.priority_tasks.empty():
            self.state = State.DONE
            return
        if not self.priority_tasks.empty():
            task = self.priority_tasks.get()
        else:
            task = self.tasks.get()
        if self.config.dryrun:
            logger.info(f"Pretend to run: {task.name} with args: {task.kwargs}")
            return
        files = task()
        if files is not None:
            self._discover_output_files(taskname=task.name, files=files)
        # after every task: delete trajectories no restart can need any more;
        # a failure here is logged but never stops the run
        try:
            self._delete_xtc_before_reactions(task)
        except Exception:
            logger.exception(
                "Reaction-trajectory cleanup failed; continuing without aborting KIMMDY"
            )

    def _reaction_trajectory_cleanup_enabled(self) -> bool:
        """Tell whether kimmdy.yml asks for reaction-input trajectories to be deleted (delete_xtc_before_reactions)."""
        return self.config.delete_xtc_before_reactions

    def _regular_md_instances(self) -> set[str]:
        """Return the names of the normal MD steps (all MD steps except the relax).

        KIMMDY restarts only from these, never from a relax.
        """
        if not hasattr(self.config, "mds"):
            return set()
        relax = None
        if hasattr(self.config.changer, "coordinates") and hasattr(
            self.config.changer.coordinates, "md"
        ):
            relax = self.config.changer.coordinates.md
        return set(self.config.mds.get_attributes()) - {relax}

    def _reaction_input_md_dirs(self) -> list[Path]:
        """List the MD folders whose trajectory a reaction read.

        That is every normal MD folder directly followed by a reaction folder,
        for example 20_sample when 21_hat_reaction comes next. Returned in
        folder-number order.
        """
        # map folder number -> (folder, step name)
        reaction_names = set(self.config.reactions.get_attributes())
        md_names = self._regular_md_instances()
        by_number = {}
        for path in self.config.out.iterdir():
            head, _, name = path.name.partition("_")
            if path.is_dir() and head.isdigit():
                by_number[int(head)] = (path, name)

        # keep MD folders whose next folder is a reaction
        return [
            path
            for number, (path, name) in sorted(by_number.items())
            if name in md_names and by_number.get(number + 1, (None, ""))[1] in reaction_names
        ]

    def _delete_trajectory(self, md_dir: Path, reason: str, verified_by: str) -> None:
        """Delete the trajectory (.xtc) of one MD folder and leave a note why.

        Also removes the small index files MDAnalysis made for it, and writes
        <step>_xtc_cleanup.json in the folder with the file name, its size,
        the reason and what showed that deleting is safe. Does nothing if the
        trajectory is already gone.
        """
        # delete the trajectory
        instance = md_dir.name.partition("_")[2]
        xtc = md_dir / f"{instance}.xtc"
        if not xtc.is_file():
            return
        deleted_bytes = xtc.stat().st_size
        # log the intention first, so the log shows it even if deleting fails
        logger.info(f"Deleting {xtc} ({deleted_bytes} bytes): {reason}")
        xtc.unlink()

        # delete MDAnalysis's index files for it
        removed_offsets = []
        for suffix in ("npz", "lock"):
            offsets = md_dir / f".{xtc.name}_offsets.{suffix}"
            if offsets.is_file():
                offsets.unlink()
                removed_offsets.append(offsets.name)

        # write the note next to where the file was
        record = {
            "deleted_file": xtc.name,
            "deleted_bytes": deleted_bytes,
            "removed_offset_files": removed_offsets,
            "reason": reason,
            "verified_by": verified_by,
        }
        with open(md_dir / f"{instance}_xtc_cleanup.json", "w") as handle:
            json.dump(record, handle, indent=2)
        logger.info(
            f"Deleted {xtc} ({deleted_bytes / 1024**3:.3f} GiB): {reason}"
        )

    def _delete_xtc_before_reactions(self, task: Task) -> None:
        """After a normal MD step finishes, delete the older trajectories no restart can need.

        Only with delete_xtc_before_reactions. KIMMDY restarts from normal
        MD steps only, never from a relax, so once a normal MD step has
        finished, a restart begins there or later and never reads an earlier
        reaction-input trajectory again. Trajectories without a later
        completed normal MD step are kept, also when the run finishes.
        """
        # only after a finished normal MD step, and only when switched on
        if task.name != "run_md" or not self._reaction_trajectory_cleanup_enabled():
            return
        if task.kwargs.get("instance") not in self._regular_md_instances():
            return
        files = task.kwargs.get("files")
        md_dir = getattr(files, "outputdir", None)
        if md_dir is None or not (md_dir / MARK_DONE).exists():
            return

        # delete every reaction-input trajectory from an earlier folder
        md_number = int(md_dir.name.partition("_")[0])
        for reaction_md_dir in self._reaction_input_md_dirs():
            if int(reaction_md_dir.name.partition("_")[0]) < md_number:
                self._delete_trajectory(
                    reaction_md_dir,
                    reason="a later regular MD task completed, so a restart begins there and never re-reads this trajectory",
                    verified_by=str(md_dir / MARK_DONE),
                )

    def _discover_output_files(
        self, taskname: str, files: TaskFiles
    ) -> Optional[TaskFiles]:
        """Discover further files written by a task.

        and add those files to the `files` as well as
        the file history and latest files.
        and check if double suffs are properly defined declared files by the task
        """

        if not hasattr(files, "outputdir"):
            logger.debug("No output directory found for task: " + taskname)
            return None

        discovered_files = [
            p
            for p in files.outputdir.iterdir()
            if not any(re.search(s, p.name) for s in IGNORE_SUBSTR)
        ]
        suffs = [p.suffix[1:] for p in discovered_files]
        counts = [suffs.count(s) for s in suffs]
        for suff, c, path in zip(suffs, counts, discovered_files):
            if c != 1 and suff not in AMBIGUOUS_SUFFS:
                if files.output.get(suff) is None:
                    e = (
                        "ERROR: Task produced multiple files with same suffix but "
                        "did not define with which to continue!\n"
                        f"Task {taskname}, Suffix {suff} found {c} times"
                    )
                    logger.error(e)
                    raise RuntimeError(e)

        # register discovered output files
        for path in discovered_files:
            suffix = path.suffix[1:]
            if suffix in AMBIGUOUS_SUFFS:
                suffix = path.name
            # don't overwrite manually added keys in files.output
            if files.output.get(suffix) is not None:
                continue
            files.output[suffix] = files.outputdir / path

        # remove double entries
        if "plumed" in files.input.keys():
            if plumed := files.output.get("plumed"):
                files.output.pop(plumed.name)
            if plumed_out := files.output.get("plumed_out"):
                files.output.pop(plumed_out.name)

        logger.debug(f"Update latest files with:\n{pformat(files.output)}")
        self.latest_files.update(files.output)
        self.filehist.append({files.outputdir.name: files})

        shortpaths_input = ""
        for k, v in files.input.items():
            if v is not None:
                shortpaths_input += (
                    f"  {k}: {str(v).removeprefix(str(self.config.out) + '/')}\n"
                )

        shortpaths_output = ""
        for k, v in files.output.items():
            if v is not None:
                shortpaths_output += (
                    f"  {k}: {str(v).removeprefix(str(self.config.out) + '/')}\n"
                )

        with open(self.histfile, "a") as f:
            f.write(f"Task: {files.outputdir.name}\n")
            f.write(f"Input:\n{shortpaths_input}")
            f.write(f"Output:\n{shortpaths_output}\n")

        return files

    def _setup(self, files: TaskFiles) -> TaskFiles:
        """A setup task to collect files processed by kimmdy such as the topology"""
        logger = files.logger
        logger.info("Start setup task")
        self.state = State.SETUP
        logger.info("Writing initial topology after parsing")

        if self.config.parameterize_at_setup:
            self.top.parameterization_focus_ids = set(self.top.atoms.keys())
            self.top.needs_parameterization = True
            self.top.update_parameters()
            self.top.parameterization_focus_ids = set(self.top.radicals)

        write_top(self.top.to_dict(), files.outputdir / self.config.top.name)
        files.output["top"] = files.outputdir / self.config.top.name

        # copy small configuration files, but not full trajectories, to 0_setup
        for f in ["tpr", "gro", "mdp", "plumed"]:
            if hasattr(self.config, f):
                if path := self.latest_files.get(f):
                    logger.debug(f"Copying {path} to {files.outputdir}")
                    shutil.copy(
                        path, files.outputdir / path.name, follow_symlinks=False
                    )
                    files.output[f] = files.outputdir / path.name

        if hasattr(self.config, "mds"):
            for md_name in self.config.mds.get_attributes():
                md_config = self.config.mds.attr(md_name)
                mdp_path: Path = md_config.mdp
                logger.debug(f"Copying {mdp_path} to {files.outputdir}")
                shutil.copy(
                    mdp_path, files.outputdir / mdp_path.name, follow_symlinks=False
                )

        logger.info("Done with setup")

        return files

    def _run_md(
        self,
        instance: str,
        files: TaskFiles,
        continue_md: bool = False,
        time: float | None = None,
    ) -> TaskFiles:
        """General MD simulation"""
        logger = files.logger
        logger.info(f"Start MD {instance}")
        self.state = State.MD

        md_config = self.config.mds.attr(instance)
        grompp_prefix = self.config.grompp_prefix
        gmx_alias = self.config.gromacs_alias
        mdrun_prefix = self.config.mdrun_prefix
        gmx_mdrun_flags = self.config.gmx_mdrun_flags
        top = files.input["top"]
        gro = files.input["gro"]
        files.input["mdp"] = md_config.mdp
        mdp = files.input["mdp"]
        ndx = files.input["ndx"]
        logger.debug(
            f"Using the following input files: top: {top}, gro: {gro}, mdp: {mdp}"
        )

        outputdir = files.outputdir

        # copy mdp file to output directory for reference
        # using the name of the instance for inferability
        shutil.copy(mdp, outputdir / f"{instance}.mdp")

        # grompp reads Morse dissociation energies from ./edissoc.dat
        if hasattr(self.config, "edissoc_gromacs"):
            shutil.copy(self.config.edissoc_gromacs, outputdir / "edissoc.dat")

        # to continue MD after timeout
        if continue_md:
            cpt = files.input["cpt"]
            logger.info(f"Restart from checkpoint file: {cpt}")
            grompp_cmd = None
        else:
            cpt = f"{instance}.cpt"

            # running grompp again fails for pulling MD, skip it for restart because it is not necessary
            grompp_cmd = (
                f"{grompp_prefix + ' ' if grompp_prefix else ''}{gmx_alias} grompp -p {top} -c {gro} "
                f"-f {mdp} -n {ndx} -o {instance}.tpr -maxwarn 5"
            )
            # optional files for grompp:
            if self.latest_files.get("trr") is not None:
                trr = files.input["trr"]
                grompp_cmd += f" -t {trr}"
                if time is not None:
                    # start the relaxation or next MD from the chosen reaction time
                    # that is already rounded to the nearest trr frame in _decide_recipe.
                    grompp_cmd += f" -time {time}"
                    logger.info(f"Starting MD from time: {time} ps of the trr")

        timings = self.timeinfos.get(instance)
        if timings is None:
            m = f"Time info from mdp file for instance {instance} not found."
            logger.error(m)
            raise ValueError(m)

        if timings.trr_nst is not None:
            # no trr output, only xtc
            trr_out = f"-o {instance}.trr "
        else:
            trr_out = ""

        mdrun_cmd = (
            f"{mdrun_prefix + ' ' if mdrun_prefix else ''}{gmx_alias} mdrun -s {instance}.tpr -cpi {cpt} "
            f"-x {instance}.xtc "
            f"{trr_out}"
            f"-cpo {instance}.cpt "
            f"-c {instance}.gro -g {instance}.log -e {instance}.edr "
            f"-px {instance}_pullx.xvg -pf {instance}_pullf.xvg "
            f"-ro {instance}-rotation.xvg -ra {instance}-rotangles.log "
            f"-rs {instance}-rotslabs.log -rt {instance}-rottorque.log "
            f"{gmx_mdrun_flags}  "
        )

        if getattr(md_config, "use_plumed"):
            plumed_in = files.input["plumed"]
            if plumed_in is None:
                m = "Plumed input file not found in input files."
                logger.error(m)
                raise FileNotFoundError(m)
            mdrun_cmd += f" -plumed {plumed_in}"

            plumed_out = files.outputdir / get_plumed_out(plumed_in)
            files.output["plumed_out"] = plumed_out

        try:
            if not continue_md and grompp_cmd is not None:
                logger.info(f"starting grompp: {grompp_cmd}")
                run_gmx(grompp_cmd, outputdir)

            logger.info(f"starting mdrun: {mdrun_cmd}")
            run_gmx(mdrun_cmd, outputdir)

            # specify trr to prevent rotref trr getting set as standard trr
            path = files.outputdir / f"{instance}.trr"
            if path.exists():
                files.output["trr"] = path

        except CalledProcessError as e:
            write_time_marker(files.outputdir / MARK_FAILED, "failed")
            logger.error(f"Error occured during MD {instance}:\n{e}")
            raise e

        logger.info(f"Done with MD {instance}")
        return files

    def _place_reaction_tasks(self, selected: Optional[str] = None) -> None:
        logger.info("Start query reactions")
        self.state = State.REACTION
        # empty collection for every new round of queries
        self.recipe_collections = {}

        # placing tasks in priority queue
        strategies = []
        for reaction_plugin in self.reaction_plugins:
            if selected is not None:
                if reaction_plugin.name != selected:
                    continue

            self.priority_tasks.put(
                Task(
                    self,
                    f=self._query_reaction,
                    kwargs={"reaction_plugin": reaction_plugin},
                    out=reaction_plugin.name,
                )
            )

            # get supported kmc algorithm
            strategies.append(reaction_plugin.config.kmc)

        # find decision strategy
        if len(kmc := self.config.kmc) > 0:
            # algorithm overwrite
            self.kmc_algorithm = kmc.lower()

        else:
            # get algorithm from reaction
            if len(set(strategies)) > 1:
                raise RuntimeError(
                    "Incompatible kmc algorithms chosen in the same reaction.\n"
                    "Split the reactions in separate tasks or choose different algorithms\n"
                    "Attempted to combine:\n"
                    f"{ {rp.name: rp.config.kmc for rp in self.reaction_plugins} }"
                )
            self.kmc_algorithm = strategies[0].lower()

        logger.info(f"Queued {len(self.reaction_plugins)} reaction plugin(s)")
        return None

    def _query_reaction(
        self, reaction_plugin: ReactionPlugin, files: TaskFiles
    ) -> TaskFiles:
        logger = files.logger
        logger.info(f"Start query {reaction_plugin.name}")

        new_recipes = reaction_plugin.get_recipe_collection(files).recipes
        self.recipe_collections[reaction_plugin.name] = RecipeCollection(
            recipes=new_recipes
        )

        logger.info(
            f"Done with Query reactions, {len(new_recipes)} "
            f"recipes recived from {reaction_plugin.name}"
        )

        return files

    def _decide_recipe(
        self,
        files: TaskFiles,
    ) -> TaskFiles:
        logger = files.logger
        logger.info(
            f"Start Decide recipe using {self.kmc_algorithm}, "
            f"{sum(len(collection.recipes) for collection in self.recipe_collections.values())} total recipes available. "
            f"from {len(self.recipe_collections.keys())} reaction plugins."
        )
        kmc = self.kmc_mapping.get(self.kmc_algorithm, None)
        if kmc is None:
            m = f"Unknown KMC algorithm: {self.kmc_algorithm}"
            logger.error(m)
            raise ValueError(m)

        # FIXME: Hotfix for #355 aggregate not working for big systems
        if "rfkmc" != self.kmc_algorithm:
            for collection in self.recipe_collections.values():
                # NOTE: this is making the implicit assumption that
                # different reaction plugins produce different types
                # of reactions.
                # If this changes we can flatten before aggregating
                collection.aggregate_reactions()
        if "extrande" in self.kmc_algorithm:
            kmc = partial(kmc, tau_scale=self.config.tau_scale)
        elif "multi" in self.kmc_algorithm:
            logger.debug(
                f"Setting {self.kmc_algorithm} up to pick "
                f"{self.config.multi_kmc} reactions."
            )
            kmc = partial(kmc, n=self.config.multi_kmc)

        # fixed seed (kmc_seed): every decide step draws its own random numbers
        # from (seed, task number). Without a seed each run picks different
        # reactions; with the seed alone every cycle would draw the same numbers.
        # A restart redoes a task with the same number, so it picks the same reaction.
        kmc_seed = getattr(self.config, "kmc_seed", None)
        if kmc_seed is not None and self.kmc_algorithm != "dummy_first":
            task_number = int(files.outputdir.name.split("_")[0])
            logger.info(
                f"Seeding the KMC generator with seed {kmc_seed} and task number {task_number}"
            )
            kmc = partial(kmc, rng=default_rng([int(kmc_seed), task_number]))

        self.kmcresult = kmc(flatten_recipe_collections(self.recipe_collections))
        if not isinstance(self.kmcresult, KMCAccept):
            # rejection or error, nothing to be done
            if isinstance(self.kmcresult, KMCReject):
                logger.info(f"Rejected recipe: {self.kmcresult.reason}")
            elif isinstance(self.kmcresult, Exception):
                logger.error(f"Error during KMC: {self.kmcresult}")
            return files

        # round time_start to the nearest frame in the trr or xtc if no trr is written
        latest_trr = self.get_latest("trr")
        if latest_trr is not None:
            md_instance_name = latest_trr.stem
            timings = self.timeinfos.get(md_instance_name)
            if timings is None:
                m = f"MD instance {md_instance_name} not found in timeinfos."
                logger.error(m)
                raise ValueError(m)
            logger.info(f"time_start: {self.kmcresult.time_start}")
            nst = timings.trr_nst
            if nst is None:
                nst = timings.xtc_nst
            dt_frame = timings.dt * nst
            # round to nearest frame and then to 3 decimals (1 fs) to avoid floating point errors
            self.kmcresult.time_start = round(
                round(self.kmcresult.time_start / dt_frame) * dt_frame, 3
            )
            logger.info(
                f"adjusted time_start: {self.kmcresult.time_start} to nearest trr frame of {md_instance_name} with timings {timings} and dt_trr {dt_frame}"
            )

        n_recipes_per_plugin = [
            sum([len(r.rates) for r in v.recipes])
            for v in self.recipe_collections.values()
        ]
        logger.info(f"Plugins: {[k for k in self.recipe_collections.keys()]}")
        logger.info(f"Number of recipes per reaction plugin: {n_recipes_per_plugin}")

        recipe = self.kmcresult.recipe
        if self.config.save_recipes:
            flatten_recipe_collections(self.recipe_collections).to_csv(
                files.outputdir / "recipes.csv", recipe
            )

        self.time += self.kmcresult.time_delta
        if len(recipe.rates) == 0:
            logger.info("No reaction selected")
        else:
            logger.info(
                f"Reaction jumps ahead in time: {self.kmcresult.time_delta * 10e-12:.4e} s. Overall new time {self.time * 10e-12:.4e} s"
            )

        # capture state of radicals
        write_json(
            {
                "overall_time": self.time,
                "residence_time": self.kmcresult.time_delta,
                "radicals": list(self.top.radicals.keys()),
            },
            files.outputdir / "radicals.json",
        )

        if self.config.just_sample:
            logger.info(
                "Just sampling reactions, not applying recipes. KIMMDY will exit."
            )
            self.state = State.DONE
            return files

        logger.info("Done with Decide recipe.")
        return files

    def _slow_growth_options(self) -> dict:
        """Collect the relax options for merge_top_slow_growth from kimmdy.yml.

        Unset options already hold their schema defaults, so they are read directly.
        """
        coordinates = self.config.changer.coordinates
        return {
            # the moving H's size grows in during the relax
            "retype_transferred_h": coordinates.retype_transferred_h,
            # merge the relax dihedrals on several CPUs
            "parallel_dihedral_merge": coordinates.parallel_dihedral_merge,
            "parallel_dihedral_workers": coordinates.parallel_dihedral_workers,
            # optional spring pulling the moving H onto its acceptor
            "harmonic_acceptor_h_relax_term": coordinates.harmonic_acceptor_h_relax_term,
            "harmonic_acceptor_h_relax_k": coordinates.harmonic_acceptor_h_relax_k,
        }

    def _apply_recipe(self, files: TaskFiles) -> TaskFiles:
        logger = files.logger

        if self.kmcresult is None:
            m = "Attempting to _apply_recipe without having chosen one with _decide_recipe."
            logger.error(m)
            write_time_marker(files.outputdir / MARK_FAILED, "failed")
            raise RuntimeError(m)
        elif isinstance(self.kmcresult, KMCReject):
            m = f"No reaction has been accepted (KMCRejection {self.kmcresult})."
            logger.info(m)
            return files
        elif isinstance(self.kmcresult, KMCError):
            m = f"No reaction has been accepted (KMCError {self.kmcresult})."
            logger.warning(m)
            return files

        recipe = self.kmcresult.recipe
        logger.info(f"Start Recipe in KIMMDY iteration {self.iteration}")
        logger.info(f"Recipe: {recipe.get_recipe_name()}")

        # Set time to chosen 'time_start' of KMCResult
        ttime = self.kmcresult.time_start

        shadow_files_binding = None

        logger.info(f"Chosen time_start: {ttime} ps")

        if isinstance(recipe.recipe_steps, list):
            recipe.recipe_steps = recipe.recipe_steps
        elif isinstance(recipe.recipe_steps, DeferredRecipeSteps):
            logger.info(
                f"Steps of recipe where deferred, calling callback with key {recipe.recipe_steps.key} and time {ttime}"
            )
            recipe.recipe_steps = recipe.recipe_steps.callback(
                recipe.recipe_steps.key, ttime
            )
            logger.info(
                f"Got {len(recipe.recipe_steps)} steps in recipe {recipe.get_recipe_name()}"
            )
        else:
            m = f"Recipe steps of {recipe} are neither a list nor a DeferredRecipeSteps object."
            logger.error(m)
            raise ValueError(m)
        if any([isinstance(step, Place) for step in recipe.recipe_steps]):
            # only first time of interval is valid for placement
            ttime = recipe.timespans[0][0]

        # get vmd selection (after deferred steps are resolved)
        vmd_selection = recipe.get_vmd_selection()
        logger.info(f"VMD selection: {vmd_selection}")
        with open(files.outputdir / "vmd_selection.txt", "w") as f:
            f.write(vmd_selection)

        # write time marker for reaction time
        # in the current task dir (<n>_apply_recipe)
        # but also in the output dir of the MD task
        # onto which the reaction is applied
        write_reaction_time_marker(dir=files.outputdir, time=ttime)
        gro = files.input["gro"]
        if gro is None:
            m = "No gro file found from the previous md run."
            logger.error(m)
        else:
            write_reaction_time_marker(dir=gro.parent, time=ttime)

        # because the gro_reaction file is written to files.output
        # it will be discovered by _discover_output_files
        # and set as the latest gro file for the next tasks
        # but this only happens after the apply_recipe task
        # so we need to set it manually here for intermediate tasks
        # like Relax and Place to have the correct coordinates
        logger.info(f"Writing coordinates gro for starting time of the reaction.")
        if ttime is not None:
            # don't use trr and edr, use the `-time` flag of gmx grompp instead
            write_gro_at_reaction_time(
                files=files,
                time=ttime,
                whole_molecules=bool(
                    getattr(self.config, "reaction_frame_whole_molecules", False)
                ),
            )
            self.latest_files["gro"] = files.output["gro"]

        top_initial = deepcopy(self.top)
        pending_charge_steps: list[Break | Bind] = []
        for step in recipe.recipe_steps:
            if isinstance(step, Break):
                self.top.break_bond((step.atom_id_1, step.atom_id_2))
                if (
                    hasattr(self.config, "plumed")
                    and self.config.changer.topology.break_plumed
                ):
                    break_bond_plumed(
                        files,
                        (step.atom_id_1, step.atom_id_2),
                        files.outputdir / self.config.plumed.name.replace(".", "_mod."),
                    )
                # Keep standalone breaks pending through Relax, preserving the
                # established homolysis slow-growth topology.
                pending_charge_steps.append(step)
            elif isinstance(step, Bind):
                bind_atom_ids = {step.atom_id_1, step.atom_id_2}
                associated_breaks = [
                    pending_step
                    for pending_step in pending_charge_steps
                    if isinstance(pending_step, Break)
                    and bind_atom_ids
                    & {pending_step.atom_id_1, pending_step.atom_id_2}
                ]
                if associated_breaks:
                    # Apply a transfer-related break before bind_bond() moves
                    # the shared atom, usually H, into the acceptor residue.
                    self.top.update_partial_charges(associated_breaks)
                    pending_charge_steps = [
                        pending_step
                        for pending_step in pending_charge_steps
                        if pending_step not in associated_breaks
                    ]
                self.top.bind_bond((step.atom_id_1, step.atom_id_2))
                if associated_breaks:
                    # Product templates become available during bind_bond().
                    self.top.update_partial_charges([step])
                else:
                    pending_charge_steps.append(step)
            elif isinstance(step, CustomTopMod):
                self.top = step.f(self.top)
            elif isinstance(step, Place):
                relax_task = Task(
                    self,
                    f=place_atom,
                    # The input TRR is no longer truncated at the reaction time.
                    # Use the same frame as the reaction GRO and Place coordinates.
                    kwargs={"step": step, "ttime": ttime},
                    out="place_atom",
                )
                place_files = relax_task()
                if place_files is not None:
                    self._discover_output_files(
                        taskname=relax_task.name, files=place_files
                    )
                    shadow_files_binding = place_files
                if step.id_to_place is not None:
                    self.top.parameterization_focus_ids.update([step.id_to_place])
            elif isinstance(step, Relax):
                logger.info("Starting relaxation md as part of reaction..")
                if not hasattr(self.config.changer.coordinates, "md"):
                    logger.warning("Relax task requested but no MD specified for it!")
                    continue

                if self.config.changer.coordinates.slow_growth:
                    # Create a temporary slow growth topology for sub-task run_md, afterwards, top will be reset properly.

                    parameterization = self.top.prepare_product_parameters()

                    # write out original topology (topA) and target (topB) for easier debugging
                    write_top(
                        top_initial.to_dict(),
                        files.outputdir
                        / self.config.top.name.replace(".top", "_before.top"),
                    )
                    write_top(
                        self.top.to_dict(),
                        files.outputdir
                        / self.config.top.name.replace(".top", "_after.top"),
                    )

                    # top_initial is still the topology before the reaction
                    # we need to do some (temporary) changes to it to stabilize
                    # the slow_growth
                    # First we find out if there are solvent atoms among the involved atoms
                    solvent_atoms: set[str] = set()
                    logger.debug(f"Checking for reacting solvent residues..")
                    for ai in parameterization.event_focus_ids:
                        if top_initial.atoms[ai].residue == "SOL":
                            solvent_atoms.add(ai)
                            logger.debug(
                                f"Reacting solvent atom: {top_initial.atoms[ai]}"
                            )
                    if len(solvent_atoms) > 0:
                        logger.info(
                            f"{len(solvent_atoms)} solvent atoms are involved "
                            "in the reaction, they will get temporary bonds for "
                            "the start of the slow growth simulation."
                        )
                        ow = None
                        hw1 = None
                        hw2 = None
                        for ai in solvent_atoms:
                            a = top_initial.atoms[ai]
                            if a.atom == "OW":
                                ow = a
                            if a.atom == "HW1":
                                hw1 = a
                            if a.atom == "HW2":
                                hw2 = a
                        if ow is not None and hw1 is not None and hw2 is not None:
                            logger.info(
                                "Found one complete water molecule that takes part in the reaction."
                            )
                            top_initial.bind_bond((ow.nr, hw1.nr))
                            top_initial.bind_bond((ow.nr, hw2.nr))
                            b1 = top_initial.bonds.get((ow.nr, hw1.nr))
                            b2 = top_initial.bonds.get((ow.nr, hw2.nr))
                            logger.info(f"Added bonds: {b1}, {b2}")

                    write_top(
                        top_initial.to_dict(),
                        files.outputdir
                        / self.config.top.name.replace(
                            ".top", "_before_with_solvent_bonds.top"
                        ),
                    )

                    # top_a was copied before parameters are updated
                    # top_b is parameterized for after the reaction
                    # top_a is modified and returned as the merged top
                    merge_top_slow_growth(
                        top_a=top_initial,
                        top_b=self.top,
                        morse_only=self.config.changer.coordinates.slow_growth
                        == "morse_only",
                        **self._slow_growth_options(),
                    )
                    top_merge_path = files.outputdir / self.config.top.name.replace(
                        ".top", "_relax.top"
                    )
                    write_top(top_initial.to_dict(), top_merge_path)
                    # declare this temporary topolgy the latest topology
                    # such that it will be used for the subsequent relax md task
                    self.latest_files["top"] = top_merge_path
                md_instance = self.config.changer.coordinates.md
                relax_task = Task(
                    self,
                    f=self._run_md,
                    kwargs={"instance": md_instance, "time": self.kmcresult.time_start},
                    out=md_instance,
                )
                relax_task_files = relax_task()
                if relax_task_files is not None:
                    self._discover_output_files(relax_task.name, relax_task_files)
                    shadow_files_binding = relax_task_files

        if pending_charge_steps:
            logger.info("Updating partial charges for remaining recipe steps")
            self.top.update_partial_charges(pending_charge_steps)
        logger.info("Updating parameters")
        self.top.prepare_product_parameters()

        # this is the new topology after the reaction
        # not the temporay topology <name>_relax.top for slow_growth
        write_top(self.top.to_dict(), files.outputdir / self.config.top.name)
        files.output["top"] = files.outputdir / self.config.top.name

        # Recipe done, reset runmanger state
        self.kmcresult = None

        if shadow_files_binding is not None:
            # if a relaxation or placement task was run,
            # we overwrite the coordinate output files of
            # the files object with the files from the relaxation or placement task
            # (whichever was later)
            # such that the next task will use these files
            for ext in ["gro", "trr", "xtc", "edr"]:
                out = shadow_files_binding.output.get(ext)
                if out is not None:
                    files.output[ext] = out
            # but not the `top`, because the top for the relaxation
            # is only temporary and should not be used for the next task

        logger.info("Done with Apply recipe")
        return files

    def __repr__(self):
        return "Runmanager"
