from types import SimpleNamespace
from unittest.mock import MagicMock

import MDAnalysis as mda
import numpy as np
import pytest

import kimmdy.runmanager as runmanager
from kimmdy.kmc import KMCAccept
from kimmdy.recipe import Place, Recipe
from kimmdy.tasks import TaskFiles


@pytest.mark.parametrize("arranged_tmp_path", ["test_coordinates"], indirect=True)
def test_apply_recipe_places_atoms_in_reaction_frame(arranged_tmp_path, monkeypatch):
    """Place must use the recipe frame, retaining earlier placements in that frame."""
    source = mda.Universe(
        str(arranged_tmp_path / "pull.tpr"),
        str(arranged_tmp_path / "pull.trr"),
    )
    source.trajectory[0]
    expected = source.atoms.positions.copy()
    # The existing pull fixture only supplies a frame at 100 ps. Build an
    # explicit two-frame trajectory so this regression does not depend on its
    # frame count, timestamps, or natural motion.
    reaction_time, last_time = 38.0, 100.0
    trajectory_path = arranged_tmp_path / "placement_frames.trr"
    with mda.Writer(str(trajectory_path), n_atoms=source.atoms.n_atoms) as writer:
        source.trajectory.ts.time = reaction_time
        writer.write(source.atoms)
        source.trajectory.ts.time = last_time
        source.atoms.positions = expected + np.array([5.0, 6.0, 7.0])
        writer.write(source.atoms)

    # Verify the on-disk input before exercising RunManager.
    trajectory = mda.Universe(
        str(arranged_tmp_path / "pull.tpr"), str(trajectory_path)
    )
    assert len(trajectory.trajectory) == 2
    assert trajectory.trajectory[0].time == pytest.approx(reaction_time)
    np.testing.assert_allclose(trajectory.atoms.positions, expected, rtol=0, atol=1e-5)
    assert trajectory.trajectory[-1].time == pytest.approx(last_time)
    assert not np.allclose(expected[2:], trajectory.atoms.positions[2:])

    steps = [
        Place(id_to_place="1", new_coords=(1.0, 2.0, 3.0)),
        Place(id_to_place="2", new_coords=(4.0, 5.0, 6.0)),
    ]
    expected[0] = steps[0].new_coords
    expected[1] = steps[1].new_coords
    recipe = Recipe(steps, rates=[1.0], timespans=[(reaction_time, last_time)])
    manager = object.__new__(runmanager.RunManager)
    # Place uses the first recipe-frame time, even if KMC chose a later time.
    manager.kmcresult = KMCAccept(recipe, None, 0.0, last_time)
    manager.iteration = 0
    # _apply_recipe reads the charge options before the steps; use the
    # schema defaults.
    manager.config = SimpleNamespace(
        reaction_frame_whole_molecules=False,
        changer=SimpleNamespace(
            apply_recipe=SimpleNamespace(
                charges=SimpleNamespace(
                    template_tolerance=1e-3,
                    conservation_tolerance=1e-3,
                    conservation_check="warn",
                )
            )
        ),
    )
    manager.top = MagicMock()
    manager.latest_files = {
        "tpr": arranged_tmp_path / "pull.tpr",
        "trr": trajectory_path,
        "gro": arranged_tmp_path / "input.gro",
    }
    files = TaskFiles(manager.latest_files.get, outputdir=arranged_tmp_path)

    # Isolate frame selection from GROMACS and final topology serialization.
    def write_reaction_gro(files, time, **kwargs):
        assert time == reaction_time
        files.output["gro"] = arranged_tmp_path / "reaction.gro"

    monkeypatch.setattr(runmanager, "write_gro_at_reaction_time", write_reaction_gro)
    outputs = []

    class PlacementTask:
        name = "place_atom"

        def __init__(self, manager, f, kwargs, out):
            self.manager, self.f, self.kwargs = manager, f, kwargs

        def __call__(self):
            outputdir = arranged_tmp_path / f"placement_{len(outputs)}"
            outputdir.mkdir()
            task_files = TaskFiles(self.manager.latest_files.get, outputdir=outputdir)
            result = self.f(task_files, **self.kwargs)
            outputs.append(result)
            return result

    monkeypatch.setattr(runmanager, "Task", PlacementTask)
    manager._discover_output_files = lambda taskname, files: manager.latest_files.update(
        files.output
    )

    class PlacementsFinished(Exception):
        pass

    # Stop at the topology update after the last step (no Relax in the
    # recipe), so only the placements run.
    manager.top.update_all.side_effect = PlacementsFinished
    with pytest.raises(PlacementsFinished):
        manager._apply_recipe(files)

    assert len(outputs) == 2
    result = mda.Universe(
        str(arranged_tmp_path / "pull.tpr"), str(outputs[-1].output["trr"])
    )
    assert len(result.trajectory) == 1
    assert result.trajectory[0].time == pytest.approx(reaction_time)
    np.testing.assert_allclose(result.atoms.positions, expected, rtol=0, atol=1e-5)


def test_run_md_passes_gro_as_restraint_reference(tmp_path, monkeypatch):
    """grompp gets the -c coordinates as -r: GROMACS >= 2018 stops without -r
    when position restraints are active."""
    mdp = tmp_path / "md.mdp"
    mdp.write_text("")
    manager = object.__new__(runmanager.RunManager)
    manager.config = SimpleNamespace(
        mds=SimpleNamespace(
            attr=lambda name: SimpleNamespace(mdp=mdp, use_plumed=False)
        ),
        grompp_prefix=None,
        gromacs_alias="gmx",
        mdrun_prefix=None,
        gmx_mdrun_flags="",
    )
    manager.timeinfos = {"md": SimpleNamespace(trr_nst=None)}
    manager.latest_files = {
        "top": tmp_path / "topol.top",
        "gro": tmp_path / "start.gro",
        "ndx": tmp_path / "index.ndx",
    }
    outputdir = tmp_path / "1_md"
    outputdir.mkdir()
    files = TaskFiles(manager.latest_files.get, outputdir=outputdir)
    commands = []
    monkeypatch.setattr(
        runmanager, "run_gmx", lambda cmd, outdir: commands.append(cmd)
    )

    manager._run_md("md", files)

    grompp = [c.split() for c in commands if " grompp " in c]
    assert len(grompp) == 1
    args = grompp[0]
    assert args[args.index("-r") + 1] == str(tmp_path / "start.gro")
    assert args[args.index("-r") + 1] == args[args.index("-c") + 1]
