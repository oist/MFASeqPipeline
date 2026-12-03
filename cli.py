# Entry points of the commands installed by pip besides arubaito (see
# pyproject.toml).
#
# The pipelines' helper scripts in pipelines/steps/ and VeloGP (the
# pipelines/steps/velogp submodule) are scripts that run on import. These
# functions execute them exactly as the pipelines do, i.e. as
# `python3 pipelines/steps/<script>.py` and `python -m velogp`.
import os
import runpy
import sys

STEPS_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "pipelines", "steps")

# lib/ holds the Python modules shared by arubaito and the mfaseq_* commands
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "lib"))
from package_version import package_version, velogp_version


def _handle_version(with_velogp=False):
    # The scripts don't know the version, so the commands report it. Only if
    # --version is the sole argument, so that it never takes an argument meant
    # for the script (e.g. one that mappability.py passes on to bwa mem).
    if sys.argv[1:] != ["--version"]:
        return
    version = package_version()
    if with_velogp:
        version += f" (velogp: {velogp_version()})"
    print(f"{os.path.basename(sys.argv[0])} {version}")
    sys.exit(0)


def _run_step(script):
    _handle_version()
    # Not runpy.run_path, which would set sys.argv[0] to the script, so that
    # usage messages show the name of the command
    path = os.path.join(STEPS_DIR, script)
    with open(path) as f:
        code = compile(f.read(), path, "exec")
    exec(code, {"__name__": "__main__", "__file__": path, "__builtins__": __builtins__})


def _run_velogp(module):
    _handle_version(with_velogp=True)
    sys.path.insert(0, os.path.join(STEPS_DIR, "velogp"))
    runpy.run_module(module, run_name="__main__", alter_sys=True)


def mappability():
    _run_step("mappability.py")


def mapstats():
    _run_step("mapping_statistics.py")


def abundance():
    _run_step("abundance.py")


def velogp():
    _run_velogp("velogp")


def velomix():
    _run_velogp("velogp.velomix")
