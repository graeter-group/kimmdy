"""
Read and validate kimmdy.yml configuration files
and package into a parsed format for internal use.
"""

from __future__ import annotations

import logging
import logging.config
import math
import os
import shutil
from copy import deepcopy
from pathlib import Path
from pprint import pformat
from typing import Any

import yaml

from kimmdy.plugins import (
    broken_parameterization_plugins,
    broken_reaction_plugins,
    parameterization_plugins,
    reaction_plugins,
)
from kimmdy.constants import CONFIG_LOGS, OPTIONAL_CONFIG_PATHS
from kimmdy.schema import get_combined_scheme
from kimmdy.utils import (
    check_file_exists,
    check_gmx_version,
    get_gmx_dir,
    longFormatter,
)


def configure_logger(config: Config):
    """Configure logging.

    Parameters
    ----------
    config
        configuration that contains
        log.level and log.file
    """
    log_conf = {
        "version": 1,
        "formatters": {
            "short": {
                "format": "%(name)-15s %(levelname)s: %(message)s",
                "datefmt": "%H:%M",
            },
            "full": {
                "format": "%(asctime)s %(name)-17s %(levelname)s: %(message)s",
                "datefmt": "%d-%m-%y %H:%M:%S",
            },
            "full_cut": {
                "()": longFormatter,
                "format": "%(asctime)s %(name)-12s %(levelname)s: %(message)s",
                "datefmt": "%d-%m-%y %H:%M:%S",
            },
        },
        "handlers": {
            "cmd": {
                "class": "logging.StreamHandler",
                "formatter": "short",
            },
            "file": {
                "class": "logging.FileHandler",
                "formatter": "full_cut",
                "filename": config.log.file,
            },
            "null": {
                "class": "logging.NullHandler",
            },
        },
        "loggers": {
            "kimmdy": {
                "level": config.log.level.upper(),
                "handlers": ["cmd", "file"],
                "propagate": False,
            },
        },
        # Mute others, e.g. tensorflow, matplotlib
        "root": {
            "level": "CRITICAL",
            "handlers": ["null"],
        },
    }

    # flush all handlers
    logging.shutdown()

    # clean up old loggers and handlers
    logger_names = list(logging.Logger.manager.loggerDict.keys())
    for name in logger_names:
        logger = logging.getLogger(name)
        logger.handlers = []

    logging.config.dictConfig(log_conf)

    # symlink logfile of the latest run to kimmdy.log in cwd
    log: Path = config.cwd.joinpath(f"{config.out.name}.kimmdy.log")
    if log.is_symlink():
        log.unlink()
    if log.exists():
        os.remove(log)

    log.symlink_to(config.out / config.log.file)


# string options whose case has external meaning and is not lowered:
# names are used for output directories, ITP globs are matched against
# case-sensitive file systems and bond selections refer to case-sensitive
# atom and residue names.
CASE_SENSITIVE_OPTIONS = {
    "name",
    "product_template_itp_glob",
    "bond_selection",
    "bond_exclude",
    "model_tag",  # kimmdy-hat model registry tags are case-sensitive
}


def _schema_enum_value(value, option):
    """Compare enum values using the parser's existing casing and aliases."""
    if not isinstance(value, str):
        return value
    if option.rsplit(".", 1)[-1] not in CASE_SENSITIVE_OPTIONS:
        value = value.lower()
    if option == "config.changer.coordinates.slow_growth":
        value = {"yes": "full", "true": "full", "no": "", "false": ""}.get(value, value)
    return value


class Config:
    """Internal representation of the configuration generated
    from the input file, which enables validation before running
    and computationally expensive operations.

    Parameters
    ----------
    input_file
        Path to the config yaml file.
    recursive_dict
        For internal use only, used in reading settings in recursively.
    scheme
        dict containing types and defaults for casting and validating settings.
    section
        current section e.g. to determine the level of recursion in nested configs
        e.g. "config", "config.mds" or "config.reactions.homolysis"
    """

    # override get and set attributes to satisy type checker and
    # acknowledge that we don't actually statically type-check the attributes
    def __getattribute__(self, name) -> Any:
        return object.__getattribute__(self, name)

    def __setattr__(self, name, value: Any):
        object.__setattr__(self, name, value)

    def __init__(
        self,
        input_file: Path | None = None,
        opts: dict | None = None,
        scheme: dict | None = None,
        section: str = "config",
        logfile: Path | None = None,
        loglevel: str | None = None,
        restart: bool = False,
    ):
        # initial scheme
        if scheme is None:
            scheme = get_combined_scheme()

        if input_file is None and opts is None:
            # No input file was provided for Config
            # and not currently in recursion
            # creating config object from the default scheme
            raise ValueError("No input file or opts dict provided to Config.")

        # read initial input file
        if input_file is not None:
            with open(input_file, "r") as f:
                raw = yaml.safe_load(f)
            if raw is None or not isinstance(raw, dict):
                m = "Could not read input file"
                raise ValueError(m)
            opts = raw

        assert opts is not None
        assert scheme is not None
        # go over parsed yaml file recursively
        # this is what is in the config
        for k, v in opts.items():
            if isinstance(v, dict):
                # recursive case

                # merge ".*" and specific schemes
                # before recursing
                general_subscheme = scheme.get(".*")
                subscheme = scheme.get(k)
                if subscheme is None:
                    subscheme = general_subscheme
                if general_subscheme is not None:
                    general_subscheme.update(subscheme)
                    subscheme = general_subscheme
                if subscheme is None:
                    raise RuntimeError(
                        "Config could not be generated. \nCheck installed "
                        "plugins with --show-plugins and your input .yml\n"
                        f"k: {k}\nv: {v}\nscheme: {scheme}"
                    )
                subsection = f"{section}.{k}"
                subconfig = Config(opts=v, scheme=subscheme, section=subsection)
                self.__setattr__(k, subconfig)
            else:
                # base case for recursion
                subscheme = scheme.get(k)
                if subscheme is None:
                    if scheme.get("additionalProperties"):
                        # property "additionalProperties" marks objects that have additional properties
                        # so we can just set them
                        self.__setattr__(k, v)
                        continue
                    m = f"Unknown option {section}.{k} found in config file."
                    if "reactions." in section:
                        m += "\nCheck installed plugins with --show-plugins and your input .yml"
                    raise ValueError(m)
                deprecated = subscheme.get("deprecated")
                if deprecated is not None:
                    description = subscheme.get("description")
                    m = f"Deprecated option in {section}.{k}: {deprecated}, {description}"
                    CONFIG_LOGS["warnings"].append(m)
                pytype = subscheme.get("pytype")
                if pytype is None:
                    if deprecated:
                        # untyped deprecated options are kept as given
                        self.__setattr__(k, v)
                        continue
                    m = f"No type found for {section}.{k}"
                    raise ValueError(m)

                v = pytype(v)
                if pytype is str and k not in CASE_SENSITIVE_OPTIONS:
                    # make sure all strings are lowercase
                    # except for values whose case has external meaning
                    v = v.lower()
                self.__setattr__(k, v)

        # validate on initial construction
        if section == "config":
            # edissoc was renamed to edissoc_kimmdy, because GROMACS needs
            # a separate file in its own format (edissoc_gromacs)
            if hasattr(self, "edissoc"):
                if hasattr(self, "edissoc_kimmdy"):
                    m = "Both the deprecated config.edissoc and config.edissoc_kimmdy are set. Only set edissoc_kimmdy."
                    raise ValueError(m)
                self.edissoc_kimmdy = self.edissoc
                del self.edissoc

            # defaults from the scheme
            self._set_defaults(
                section=section, scheme=deepcopy(scheme), restart=restart
            )
            # Existing validation converts settings such as slow_growth into
            # runtime values. Check the schema against their original form.
            schema_config = deepcopy(self)
            self._validate(section=section, cwd=self.cwd)
            schema_config._validate_schema(scheme=scheme, section=section)

            # merge with command line arguments
            self.input_file = input_file
            if logfile is None:
                self.log.file = self.out / self.log.file
            else:
                self.log.file = logfile
            if loglevel is None:
                loglevel = self.log.level
            else:
                self.log.level = loglevel

            # write a copy of the config file to the output directory
            if input_file is not None:
                shutil.copy(input_file, self.out)
            else:
                CONFIG_LOGS["infos"].append(
                    "Config initialized without input file, can't copy to output directory."
                )

            configure_logger(self)

    def _set_defaults(
        self, section: str = "config", scheme: dict = {}, restart: bool = False
    ):
        """
        Set defaults for attributes not set in yaml file but
        specified in scheme (generated from the schema).
        """
        # don't do anything for the description of a section
        scheme.pop("description", None)
        # Object-level schema metadata describes the section itself; it must
        # not be materialized as configuration attributes during recursion.
        scheme.pop("additionalProperties", None)
        scheme.pop("default", None)
        scheme.pop("required", None)

        # if the section has a general subscheme
        # merge it into all specific subschemes
        # (yes, this has to happen twice, first in __init__ for setting
        # the types and here for setting the defaults)
        general_subscheme = scheme.pop(".*", None)
        if general_subscheme is not None:
            subsections = self.get_attributes()
            for subsection in subsections:
                subscheme = scheme.get(subsection, None)
                if subscheme is None:
                    scheme[subsection] = general_subscheme
                else:
                    general_subscheme.update(subscheme)
                    scheme[subsection] = general_subscheme

        for k, v in scheme.items():
            if type(v) is not dict:
                # raise ValueError(f"Scheme entry {section}.{k}: {v} is not a dict.")
                continue

            pytype = v.get("pytype")
            if pytype is None and v.get("deprecated") is not None:
                # untyped deprecated options are leaves without defaults,
                # not sections
                continue
            if pytype is not None:
                # this is a base case since
                # only leaves have a pytype
                if not hasattr(self, k):
                    # get default if not set in yaml
                    default = v.get("default")
                    if default is None:
                        # f"No default for required option {section}.{k} in schema and not set in yaml"
                        continue
                    default = pytype(default)
                    self.__setattr__(k, default)

            else:
                # this is a recursive case
                if not hasattr(self, k):
                    # the current section doen't exist
                    # but might have a default in a subsection

                    # don't set sections for all known reactions,
                    # as only those requested by the user
                    # should be defined
                    if section == "config.reactions":
                        continue

                    empty_config = Config.__new__(type(self))
                    empty_config._set_defaults(f"{section}.{k}", v)
                    self.__setattr__(k, empty_config)
                else:
                    # the current section exists
                    # and might have defaults in a subsection
                    self.__getattribute__(k)._set_defaults(f"{section}.{k}", v)

        # implicit defaults not in the schema
        # but defined in terms of other attributes
        # or from the cli
        if section == "config":
            # restart flag is true if set, otherwise false
            if restart is True:
                self.restart = restart

            self.name = self.name.replace(" ", "_")
            if not hasattr(self, "cwd"):
                self.cwd = Path.cwd()
            if not hasattr(self, "out"):
                self.out = self.cwd / Path(self.name)

            # make sure self.out is empty unless restart is set
            # Atomic creation loop to prevent race conditions
            while True:
                try:
                    # Atomic directory creation: fails with FileExistsError if another process created it
                    self.out.mkdir(parents=True, exist_ok=False)
                    CONFIG_LOGS["infos"].append(f"Created output dir {self.out}")
                    break
                except FileExistsError:
                    if self.restart:
                        CONFIG_LOGS["infos"].append(
                            f"Restarting in output dir {self.out}"
                        )
                        break

                    # Directory exists and self.restart is False: increment name and retry
                    CONFIG_LOGS["debugs"].append(
                        f"Output dir {self.out} exists, incrementing name"
                    )
                    name = self.out.name.split("_")
                    out_end = name[-1]
                    if out_end.isdigit():
                        self.out = self.out.with_name(
                            f"{'_'.join(name[:-1])}_{int(out_end) + 1:03}"
                        )
                    else:
                        self.out = self.out.with_name(self.out.name + "_001")

    def _validate(self, section: str = "config", cwd: Path = Path(".")):
        """Validates config."""
        # globals / interconnected
        if section == "config":
            ffdir = self.ff
            if ffdir == Path("*.ff"):
                ffs = list(self.cwd.glob("*.ff"))
                if len(ffs) > 1:
                    CONFIG_LOGS["warnings"].append(
                        f"Found {len(ffs)} forcefields in cwd, using first one: {ffs[0]}"
                    )
                if len(ffs) == 0:
                    m = f"Found 0 forcefields in cwd. Please specify a forcefield to be used from the gromacs directory or add a .ff folder to the cwd or preceed at your own risk."
                    CONFIG_LOGS["warnings"].append(m)
                    ffdir = None
                else:
                    ffdir = ffs[0].resolve()
                    assert ffdir.is_dir(), "Forcefield should be a directory!"
            elif ffdir is not None and not ffdir.exists():
                gmxdir = get_gmx_dir(self.gromacs_alias, self.grompp_prefix)
                if gmxdir is None:
                    CONFIG_LOGS["warnings"].append(
                        f"Could not find gromacs data directory for {self.gromacs_alias}"
                    )
                    gmxdir = self.cwd
                gmx_builtin_ffs = gmxdir / "top"
                ffdir = gmx_builtin_ffs / ffdir
                if not ffdir.exists():
                    CONFIG_LOGS["warnings"].append(
                        f"Could not find forcefield {ffdir} in cwd or gromacs data directory"
                    )
            self.ff = ffdir

            # Validate changer reference
            if hasattr(self, "changer"):
                if hasattr(self.changer, "coordinates"):
                    if "md" in self.changer.coordinates.get_attributes():
                        assert (
                            self.changer.coordinates.md in self.mds.get_attributes()
                        ), f"Relax MD {self.changer.coordinates.md} not in MD section!"
                        relax_config = self.changer.coordinates
                        if relax_config.slow_growth in ["yes", "true", "full"]:
                            relax_config.slow_growth = True
                        elif relax_config.slow_growth in ["morse_only"]:
                            relax_config.slow_growth = "morse_only"
                        elif relax_config.slow_growth in ["no", "false", ""]:
                            relax_config.slow_growth = False

            # Validate reaction plugins
            if hasattr(self, "reactions"):
                for reaction_name in self.reactions.get_attributes():
                    if reaction_name not in (ks := list(reaction_plugins.keys())):
                        if reaction_name in (list(broken_reaction_plugins.keys())):
                            m = f"Reaction plugin {reaction_name} could not be loaded."
                            CONFIG_LOGS["errors"].append(m)
                            raise broken_reaction_plugins[reaction_name]
                        else:
                            m = f"Reaction plugin {reaction_name} not found!\nAvailable plugins: {ks}"
                            CONFIG_LOGS["errors"].append(m)
                            raise ModuleNotFoundError(m)

            # Validate parameterization plugins
            parameterizer_name = self.changer.topology.parameterization
            if parameterizer_name != "basic":
                if parameterizer_name not in (
                    ks := list(parameterization_plugins.keys())
                ):
                    if parameterizer_name in (
                        list(broken_parameterization_plugins.keys())
                    ):
                        m = f"Parameterization plugin {parameterizer_name} could not be loaded."
                        CONFIG_LOGS["errors"].append(m)
                        raise broken_parameterization_plugins[parameterizer_name]
                    else:
                        m = f"Parameterization plugin {parameterizer_name} not found!\nAvailable plugins: {ks}"
                        CONFIG_LOGS["errors"].append(m)
                        raise ModuleNotFoundError(m)

            # Validate sequence
            if not hasattr(self, "sequence"):
                m = "No sequence defined in config!"
                CONFIG_LOGS["warnings"].append(m)
                raise AssertionError(m)

            for task in self.sequence:
                if not hasattr(self, task):
                    if hasattr(self, "mds"):
                        if hasattr(self.mds, task):
                            continue
                    if hasattr(self.reactions, task):
                        continue
                    raise AssertionError(
                        f"Task {task} listed in sequence, but not defined!"
                    )

            # Validate plumed defined if requested in md run
            if hasattr(self, "mds"):
                needs_plumed = False
                for attr_name in self.mds.get_attributes():
                    # also check whether section has mdp file
                    if not hasattr(getattr(self.mds, attr_name), "mdp"):
                        raise AssertionError(
                            "MD instance defined but contains no mdp file."
                        )
                    if hasattr(getattr(self.mds, attr_name), "use_plumed"):
                        if getattr(getattr(self.mds, attr_name), "use_plumed"):
                            needs_plumed = True
                if needs_plumed:
                    if not hasattr(self, "plumed"):
                        raise AssertionError(
                            "Plumed requested in md section, but not defined at config root"
                        )

                check_gmx_version(self)

        # individual attributes, recursively
        for name, attr in self.__dict__.items():
            if type(attr) is Config:
                attr._validate(section=f"{section}.{name}", cwd=cwd)
                continue

            # Check files from scheme
            elif isinstance(attr, Path):
                path = attr
                if (
                    not f"{section}.{name}" in ["config.cwd", "config.out"]
                    and not path.is_absolute()
                ):
                    path = cwd / path
                path = path.absolute()
                self.__setattr__(name, path)
                if (
                    not path.is_dir()
                    and not f"{section}.{name}" in OPTIONAL_CONFIG_PATHS
                ):
                    check_file_exists(
                        path=path,
                        option_name=f"{section}.{name}",
                    )

        return

    def _validate_schema(self, scheme: dict, section: str = "config"):
        """Check supported schema constraints after defaults are populated."""
        for name in scheme.get("required", []):
            # Deprecated options stay optional even if listed as required.
            if scheme.get(name, {}).get("deprecated") is not None:
                continue
            if not hasattr(self, name):
                raise ValueError(
                    f"Missing required configuration option {section}.{name}."
                )

        for name in self.get_attributes():
            value = getattr(self, name)
            constraints = {**scheme.get(".*", {}), **scheme.get(name, {})}
            if not constraints:
                continue
            option = f"{section}.{name}"
            if isinstance(value, Config):
                value._validate_schema(constraints, section=option)
                continue

            if constraints.get("pytype") is float and not math.isfinite(value):
                raise ValueError(f"{option} must be finite; got {value!r}.")
            if "enum" in constraints:
                allowed = [
                    _schema_enum_value(item, option) for item in constraints["enum"]
                ]
                if _schema_enum_value(value, option) not in allowed:
                    raise ValueError(
                        f"{option} must be one of {constraints['enum']!r}; "
                        f"got {value!r}."
                    )
            if "minimum" in constraints and value < constraints["minimum"]:
                raise ValueError(
                    f"{option} must be >= {constraints['minimum']}; got {value!r}."
                )
            if (
                "exclusiveMinimum" in constraints
                and value <= constraints["exclusiveMinimum"]
            ):
                raise ValueError(
                    f"{option} must be > {constraints['exclusiveMinimum']}; "
                    f"got {value!r}."
                )

    def attr(self, attribute):
        """Get the value of a specific attribute.
        Alias for self.__getattribute__
        """
        return self.__getattribute__(attribute)

    def get_attributes(self):
        """Get a list of all attributes without hidden ones (_<...>)."""
        return list(filter(lambda x: not x.startswith("_"), self.__dict__.keys()))

    def __repr__(self):
        return pformat(self.__dict__, indent=2)
