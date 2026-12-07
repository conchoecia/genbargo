"""genbargo: embargo status and publication tracking for genome assemblies."""

import os
import sysconfig

__version__ = "0.2.0"


_PACKAGE_DIR = os.path.dirname(os.path.realpath(__file__))
_REPO_ROOT = os.path.dirname(_PACKAGE_DIR)


def data_path(relpath):
    """Resolve a data file (e.g. ``assembly_specifications/x.tsv``).

    Checks the repo root, then the package directory, then the CWD.
    """
    for base in (_REPO_ROOT, _PACKAGE_DIR, os.path.join(sysconfig.get_path("data"), "share", "genbargo"), os.getcwd()):
        candidate = os.path.join(base, relpath)
        if os.path.exists(candidate):
            return candidate
    # Fall back to the repo-root path so callers get a sensible error message.
    return os.path.join(_REPO_ROOT, relpath)
