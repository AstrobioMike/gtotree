"""
Where GToTree keeps the reference data it downloads (HMM sets, the GTDB and NCBI
tables, KOfamScan and Pfam data).

Each kind of data has its own environment variable. The conda package sets all of
them when the environment is activated, but they are not set when GToTree is run
without an activation: in a Docker/Singularity/Apptainer container, through
`conda run`, or from a plain pip install. So nothing reads those variables directly
any more. The command entry points call ensure_data_env() first, which fills in any
that are missing, and everything downstream finds them set as before.

For each variable the location is, in order:

  1. the variable itself, if it is set (so nothing changes for an activated conda env)
  2. a subdirectory of $GTOTREE_DATA_DIR, if that is set. One variable to point
     everything at, e.g. shared storage for a pipeline
  3. the install's own share/gtotree/ subdirectory, if it is (or can be made) writable
  4. a per-user directory: $XDG_DATA_HOME/gtotree/ or ~/.local/share/gtotree/

Only standard-library imports here: this runs at the start of every command.
"""

import os
import sys

UMBRELLA_VARIABLE = "GTOTREE_DATA_DIR"

# variable -> subdirectory name (the names the conda package uses under share/gtotree/)
DATA_SUBDIRS = {
    "NCBI_ASSEMBLY_DATA_DIR": "ncbi_assembly_summaries",
    "GToTree_HMM_dir": "hmm_sets",
    "GTDB_DIR": "gtdb_tax_info",
    "KO_data_dir": "kofamscan_data",
    "Pfam_data_dir": "pfam_data",
}

ORIGIN_VARIABLE = "variable"
ORIGIN_UMBRELLA = "umbrella"
ORIGIN_INSTALL = "install"
ORIGIN_USER = "user"

ORIGIN_DESCRIPTIONS = {
    ORIGIN_VARIABLE: "set in the environment",
    ORIGIN_UMBRELLA: f"under ${UMBRELLA_VARIABLE}",
    ORIGIN_INSTALL: "the install's own data area",
    ORIGIN_USER: "the per-user default",
}

# variable -> origin, for the ones ensure_data_env() had to fill in during this process
filled_in = {}


def user_data_root():
    base = os.environ.get("XDG_DATA_HOME") or os.path.join(
        os.path.expanduser("~"), ".local", "share")
    return os.path.join(base, "gtotree")


def install_data_root():
    return os.path.join(sys.prefix, "share", "gtotree")


def resolve_data_dir(variable):
    """
    (path, origin) for one data variable, following the order in the module docstring.
    Doesn't create anything. The path ends with a separator, as the conda-set ones do.
    """
    subdir = DATA_SUBDIRS[variable]

    current = os.environ.get(variable)
    if current:
        return current, ORIGIN_VARIABLE

    umbrella = os.environ.get(UMBRELLA_VARIABLE)
    if umbrella:
        return os.path.join(os.path.abspath(os.path.expanduser(umbrella)), subdir, ""), \
            ORIGIN_UMBRELLA

    # the subdirectory itself may not be there yet (hmm_sets/ is only made on first
    # use), in which case what matters is whether it can be made
    installed = os.path.join(install_data_root(), subdir, "")
    check = installed if os.path.isdir(installed) else install_data_root()
    if os.path.isdir(check) and os.access(check, os.W_OK):
        return installed, ORIGIN_INSTALL

    return os.path.join(user_data_root(), subdir, ""), ORIGIN_USER


def ensure_data_env():
    """
    Set any data variable that isn't set, so the rest of the program (and anything it
    launches) can rely on all of them. A location this had to pick is created if it
    isn't there yet. Failing to create one doesn't stop the command (`-h` shouldn't die
    over a data directory), but it is said up front: otherwise the first download into
    it fails later with what looks like a network problem.
    """
    uncreatable = []
    for variable in DATA_SUBDIRS:
        path, origin = resolve_data_dir(variable)
        if origin == ORIGIN_VARIABLE:
            continue
        if not os.path.isdir(path):
            try:
                os.makedirs(path, exist_ok=True)
            except OSError:
                uncreatable.append(path)
        os.environ[variable] = path
        filled_in[variable] = origin

    if uncreatable:
        _warn_uncreatable(uncreatable)


def _warn_uncreatable(paths):
    root = os.path.dirname(os.path.dirname(paths[0]))
    source = (f"${UMBRELLA_VARIABLE}" if os.environ.get(UMBRELLA_VARIABLE)
              else "the per-user default")
    sys.stderr.write(
        f"\n  GToTree can't create its data directories under:\n      {root}\n"
        f"  (from {source}). Downloads of reference data will fail until that\n"
        f"  location exists and is writable. In a container, it also has to be\n"
        f"  bound into the container (e.g. `-B {root}` for Singularity/Apptainer).\n\n")
