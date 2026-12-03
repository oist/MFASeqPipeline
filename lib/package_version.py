# The versions reported by the --version option of arubaito and the mfaseq_*
# commands. The versions are defined only in the pyproject.toml files of
# mfaseq-pipeline and of VeloGP (the pipelines/steps/velogp submodule).
import os
import re

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")


def pyproject_version(path, dist=None):
    """The version in the pyproject.toml file at path. If there is no such
    file, the version of the installed distribution dist, if given."""
    try:
        with open(path) as f:
            m = re.search(r'^version\s*=\s*"([^"]*)"', f.read(), re.MULTILINE)
        if m:
            return m.group(1)
    except OSError:
        pass
    if dist is not None:
        try:
            from importlib.metadata import version
            return version(dist)
        except Exception:
            pass
    return "unknown"


def package_version():
    # pip doesn't install mfaseq-pipeline's pyproject.toml, so for an installed
    # package, the version comes from the package metadata
    return pyproject_version(os.path.join(ROOT, "pyproject.toml"), "mfaseq-pipeline")


def velogp_version():
    # VeloGP's pyproject.toml is installed with the rest of pipelines/steps/
    return pyproject_version(os.path.join(ROOT, "pipelines", "steps", "velogp", "pyproject.toml"))
