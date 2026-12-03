#!/usr/bin/env python3
import yaml
import argparse
import atexit
import subprocess
import sys
import os
import io
import shutil
import tempfile
import concurrent.futures
import signal
import threading
from collections import ChainMap

# lib/ holds the Python modules shared by arubaito and the mfaseq_* commands
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "lib"))
from package_version import package_version

# Exceptions
class ArgumentError(Exception):
    pass
    
class ConfigurationError(Exception):
    pass
    
class ExecutionError(Exception):
    pass

# Raised by jobs that stop because the run was interrupted
class Interrupted(Exception):
    pass

# Argument handling
parser = argparse.ArgumentParser(
    prog="arubaito",
    description="Run workflows defined in YAML configuration files")

parser.add_argument("--version", action="version", version=f"%(prog)s {package_version()}")
parser.add_argument("--list-targets", default=False, action='store_true',
                    help="list all defined targets")
parser.add_argument("--jobs", default=1, type=int,
                    help="number of parallel jobs to run")
parser.add_argument("--quiet", default=None, action='store_true',
                    help="do not log to stdout (defaults to true in case of parallel jobs)")
parser.add_argument("--no-quiet", dest='quiet', action='store_false')
parser.add_argument("--dry", default=None, action='store_true',
                    help="don't run steps, only print input and output files")
parser.add_argument("--catch", default=None, action='store_true',
                    help="continue with other targets if a target fails")
parser.add_argument("--no-catch", dest='catch', action='store_false',
                    help="stop if a target fails")
parser.add_argument("--keep", default=False, action='store_true',
                    help="Save ouputs of failed targets")
parser.add_argument("--verbose", default=False, action='store_true',
                    help="more extensive logging")
parser.add_argument("--steps", type=lambda s: s.split(","),
                    help="comma-separated list of steps to run")
parser.add_argument("--use", action="append", default=[], type=lambda s: s.split(","),
                    metavar="CONFIG[,CONFIG...]",
                    help="load these configuration files on top of the config file, "
                         "e.g. --use local or --use slurm (may be repeated)")
parser.add_argument("config",
                    help="config file in YAML format")
parser.add_argument("targets", nargs="*", metavar="target_group",
                    help="target groups to process")
parser.add_argument("settings", nargs="*", metavar="KEY=VALUE",
                    help="override config file settings")

# Print a line with a single write(), so that lines printed by different
# threads (e.g. a job failure reported while the next job runs) don't mix
def print_atomic(text, file=None):
    (file or sys.stdout).write(text + "\n")

# Set by the SIGINT handler. Running steps receive Ctrl-C from the terminal
# themselves; arubaito only stops starting new jobs and steps.
STOP = threading.Event()

def handle_sigint(signum, frame):
    if not STOP.is_set():
        STOP.set()
        print_atomic("interrupted, waiting for running steps to finish", file=sys.stderr)

# Set later
ARGS = None

# The configuration of the run: the merged configuration files, and the settings
# given on the command line. There is a single instance, Config.instance, which
# main() creates. The static methods look up and expand variables in a context,
# e.g. the configuration of a job or a step.
class Config:
    # The directory that contains the pipelines, searched for configuration
    # files after the directories of the files that use them, see load_file()
    PIPELINES_DIR = os.path.join(os.path.dirname(os.path.realpath(__file__)), "pipelines")

    # The single instance
    instance = None

    def __init__(self):
        if Config.instance is not None:
            raise RuntimeError("Config is a singleton, use Config.instance")
        Config.instance = self
        # The merged configuration files, set by load()
        self.files = None
        # The command-line cfg overrides, set by apply_settings()
        self.cmdline = None

    # Load configuration file name, the one given on the command line, and the
    # files given with --use, see load_file()
    def load(self, name, uses=()):
        self.files = Config.load_file(name, uses=uses)

    # Split the command-line arguments targets_or_settings into actual targets and
    # KEY=VALUE settings. Put the settings and steps (from --steps) into cmdline,
    # and return the targets.
    def apply_settings(self, targets_or_settings, steps):
        self.cmdline = {}

        # Steps is special-cased to support comma-separated lists
        if steps is not None:
            self.cmdline["steps"] = steps

        targets = []
        in_targets = True
        for i in range(0, len(targets_or_settings)):
            arg = targets_or_settings[i]
            in_targets = in_targets and "=" not in arg
            if in_targets:
                if arg == "all":
                    if not self.files.get("targets"):
                        raise ArgumentError("target 'all' requested, but the configuration defines no targets")
                    targets.extend(self.files["targets"].keys())
                else:
                    targets.append(arg)
            else:
                key_value = arg.split("=", maxsplit=1)
                if len(key_value) < 2:
                    raise ArgumentError(f"invalid argument {arg}, must be of the form KEY=VALUE")
                try:
                    key, value = key_value[0], yaml.safe_load(io.StringIO(key_value[1]))
                except yaml.YAMLError as e:
                    raise ArgumentError(f"invalid YAML syntax in: {key_value[0]}={key_value[1]}\n{e}") from e
                self.cmdline[key] = value
        Config.check_schema(self.cmdline, "command line")
        return targets

    # The configuration of a job with the given variables: settings from the
    # command line win over the job's variables, which win over the files
    def job_context(self, variables):
        return ChainMap(self.cmdline, variables, self.files)

    # Check the variables that arubaito interprets itself: use, steps, and step
    # definitions (variables <name>_step). Other variables may have any type;
    # they must be strings only where they are expanded, see expand_var(). The
    # targets are checked by Targets. where says where the variables come from,
    # for error messages.
    @staticmethod
    def check_schema(variables, where):
        for key, value in variables.items():
            if key == "use":
                if not (isinstance(value, str) or
                        (isinstance(value, list) and all(isinstance(v, str) for v in value))):
                    raise ConfigurationError(f"{where}: 'use' must be a string or a list of strings, but is {value!r}")
            elif key == "steps":
                if not (isinstance(value, list) and all(isinstance(v, str) for v in value)):
                    raise ConfigurationError(f"{where}: 'steps' must be a list of strings, but is {value!r}")
            elif isinstance(key, str) and key.endswith("_step"):
                Step.check_schema(key[:-len("_step")], value, where)

    # Load configuration file name and the files it uses, and return the merged
    # configuration.
    #
    # loading lists the files whose loading is in progress, i.e. the chain of "use"
    # entries that led to this file. It is used to detect circular "use" entries,
    # and determines where the file is searched: if A uses B, which uses C, then
    # a file used by C is searched in A's directory, then B's, then C's, and
    # finally in PIPELINES_DIR. A file can thus override any file used by the
    # files it uses, directly or indirectly, by placing a file with the same
    # name next to it. The file given on the command line (loading is empty) is
    # a path relative to the current directory, or else a file in PIPELINES_DIR.
    #
    # uses lists the files given with --use. They are searched in the current
    # directory, then like entries of the file's own "use". They are merged on
    # top of the file, i.e. win over it, and later entries win over earlier ones.
    # first_dirs are searched before the usual search path.
    @staticmethod
    def load_file(name, loading=(), uses=(), first_dirs=()):
        # Turn config name into a filename
        file_name = f"{name}.yaml" if not name.endswith(".yaml") else name
        name = name if not name.endswith(".yaml") else name[0:-5]
        # Locate file on search path
        user_dirs = [ os.path.dirname(f) or "." for _, f in loading ] if loading else [ "." ]
        search_path = []
        for dir in list(first_dirs) + user_dirs + [ Config.PIPELINES_DIR ]:
            if dir not in search_path:
                search_path.append(dir)
        file_path = None
        for dir in search_path:
            candidate = os.path.join(dir, file_name)
            if os.path.exists(candidate):
                file_path = candidate
                break
        if file_path is None:
            raise ConfigurationError(f"unable to locate configuration file {file_name} in {', '.join(search_path)}")
        # Refuse to load a file that (indirectly) uses itself
        real_path = os.path.realpath(file_path)
        if real_path in [ p for p, _ in loading ]:
            chain = " -> ".join([ f for _, f in loading ] + [ file_path ])
            raise ConfigurationError(f"circular 'use': {chain}")
        loading = loading + ((real_path, file_path),)
        # Load configuration. An empty file is an empty configuration.
        with open(file_path, "r") as cfg_file:
            cfg = yaml.safe_load(cfg_file)
        if cfg is None:
            cfg = {}
        if not isinstance(cfg, dict):
            raise ConfigurationError(f"configuration file {file_path} must contain a mapping, but contains a {type(cfg).__name__}")
        Config.check_schema(cfg, f"configuration file {file_path}")
        # Set _<name>_dir to the directory that contains the configuration file,
        # this allows pipelines to refer to tools by a relative path. If the
        # configuration was given as a path, <name> is the file's base name.
        cfg[f"_{os.path.basename(name)}_dir"] = os.path.dirname(file_path)
        # Recursively load configurations listed in "use"
        if "use" in cfg:
            base_names = cfg["use"]
            if isinstance(base_names, str):
                base_names = [ base_names ]
            for base_name in base_names:
                base = Config.load_file(base_name, loading)
                base.update(cfg)
                cfg = base
        # Merge the files given with --use on top, the last one wins
        for use_name in uses:
            cfg.update(Config.load_file(use_name, loading, first_dirs=[ "." ]))
        return cfg

    # Return the value of a boolean setting, which must be True or False
    @staticmethod
    def get_bool(cfg, name, default=False):
        value = cfg.get(name, default)
        if not isinstance(value, bool):
            raise ConfigurationError(f"{name} must be True or False, not '{value}'")
        return value

    # Return the value of variable name, which must be defined
    @staticmethod
    def get_var(cfg, name):
        try:
            return cfg[name]
        except KeyError:
            raise ConfigurationError(f"variable '{name}' is not defined") from None

    # Return the expanded value of variable name, which must be defined and a string
    @staticmethod
    def expand_var(cfg, name):
        value = Config.get_var(cfg, name)
        if not isinstance(value, str):
            raise ConfigurationError(f"variable '{name}' must be a string, but is {value!r}")
        return Config.expand(value, cfg)

    # Function to expand configuration settings
    @staticmethod
    def expand(value, cfg):
        if not isinstance(value, str):
            raise ConfigurationError(f"expected a string but found {value!r}")
    
        # format_map() uses {{ and }} to represent literal { and }, i.e.
        # double-curly braces are replaced by single braces. This works fine
        # if format_map() is called once, but not if it's called repeatedly
        # until no more replacements are made -- it will eventually reduce
        # any number of curly braces to a single one, and then interpret it,
        # leaving users with no way of producing strings that contain single
        # curly braces. We thus 'quote' {{ and }} by replacing them with {{{{
        # and }}}}, which format_map() then undoes to arrive at the original
        # string. This makes it possible to use {{ and }} to represent { and }
        # despite our iterated calls of format_map()
        # stack holds the original value and the results of each round of
        # expansion, for error messages
        stack = [value]
        vp = Config.expand_once(value, cfg, stack)
        i = 0
        while value != vp:
            if i > 100:
              raise ConfigurationError(f"expansion does not terminate (circular variable references?) for:\n{stack[0]}")
            value = vp
            stack.append(value)
            vp = Config.expand_once(value, cfg, stack)
            i += 1
        return value.replace("{{", "{").replace("}}", "}")

    # One round of expansion of value, see expand(). stack lists value and the
    # values it was produced from, for error messages.
    @staticmethod
    def expand_once(value, cfg, stack):
        # Quote {{ and }}, see expand()
        vq = value.replace("{{", "{{{{").replace("}}", "}}}}")
        try:
            return vq.format_map(cfg)
        except KeyError as e:
            ctxt = "\nproduced by expanding\n".join(reversed(stack))
            raise ConfigurationError(f"configuration key {e} is undefined during expansion of:\n{ctxt}")
        except (ValueError, IndexError, AttributeError, TypeError) as e:
            # E.g. a single { or }, or {} -- format_map()'s messages don't say where
            ctxt = "\nproduced by expanding\n".join(reversed(stack))
            raise ConfigurationError(f"invalid use of {{ or }} in:\n{ctxt}\n({e}). Write {{{{ and }}}} for literal braces.")

# The targets defined in the configuration, mapping each target name to its jobs.
# There is a single instance, Targets.instance, which main() creates once the
# configuration is loaded.
class Targets:
    # The single instance
    instance = None

    # Build the list of targets from the configuration
    def __init__(self):
        if Targets.instance is not None:
            raise RuntimeError("Targets is a singleton, use Targets.instance")
        Targets.instance = self
        self.targets = {}
        if "targets" in Config.instance.files:
            self.add_target_group(Config.instance.files["targets"])

    # List all targets and their jobs (--list-targets)
    def list(self):
        for tname, tgts in self.targets.items():
            print_atomic(f'=== TARGET: {tname}')
            for tgt in tgts:
                tjob, tpath = tgt["job"], tgt["path"]
                first = True
                for n, v in tjob.items():
                    print_atomic(f'  {"-" if first else " "} {n}: {v}')
                    first = False

    # Execute all jobs in the targets with the given names, return the exit code
    def run(self, names):
        # Check all names before running anything
        for target in names:
            if target not in self.targets:
                raise ArgumentError(f"invalid target {target}")

        error_code = 0
        POOL = concurrent.futures.ThreadPoolExecutor(max_workers=ARGS.jobs)
        for target in names:
            if STOP.is_set():
                break
            if not ARGS.quiet:
                print_atomic(f'=== TARGET: {target}')
            for r in POOL.map(Job.run, [ Job(t['job']) for t in self.targets[target] ]):
                if isinstance(r, Interrupted):
                    error_code = 1
                elif isinstance(r, Exception):
                    print_atomic(f'JOB FAILED: {r}')
                    error_code = 1
            if not ARGS.quiet:
                print_atomic(f'=== COMPLETED TARGET: {target}')
        return error_code

    # Add the targets in dictionary tdefs, a target group
    def add_target_group(self, tdefs, tpath=[], tcfg=None):
        if (not isinstance(tdefs, dict)):
            raise ConfigurationError(f"'targets' must be a dictionary, but found a {type(tdefs)}")
        for tname, tdef in tdefs.items():
            if (tname not in self.targets):
                self.targets[tname] = list()
            self.add_target(tdef, tpath + [tname], tcfg)

    # Add a target defined by tdef
    #
    # A target can be
    #   a) A "target group" comprising named targets. Target groups are represented by a dictionary.
    #      A special key "override" can be used to override configuration settings for the whole group
    #   b) A "job list" comprising a list of jobs. Job lists are represented either by a list of dictionaries,
    #      with each dictionary containing the configuration settings for one job. Or by a dictionary
    #      where the special key "targets" contains the job list. In this case, the special key "override"
    #      can be used to override configuration settings for the whole list. If any other key is present,
    #      it is treated as a named subtarget as in (a), making the target both a job list and a target group
    #
    # The top-level "targets" setting must be a target group. Below that, target groups and job lists can
    # be nested freely, with one restriction: the elements of a plain list are always jobs, never nested
    # groups. To nest job lists inside job lists, the outer level must be a dictionary, i.e. a target group
    # or a dictionary with a "targets" key.
    #
    # Every named target at every level becomes a target of its own, containing all jobs below it.
    #
    # Examples:
    #
    # 1. A target "jobs_A_and_B" which simply lists jobs
    # targets:
    #   jobs_A_and_B:
    #     - sample: A
    #       some_setting: value_for_sample_A
    #     - sample: B
    #       some_setting: value_for_sample_B
    #
    # 2. Three targets where "jobs_C_D_and_more" contains all jobs in "jobs_C_D" and all jobs in "more_jobs".
    #   jobs_C_D_and_more:
    #     jobs_C_D:
    #       override:
    #         some_other_setting: value_for_samples_C_and_D
    #       targets:
    #         - sample: C
    #           some_setting: value_for_sample_C
    #         - sample: D
    #           some_setting: value_for_sample_D
    #     more_jobs:
    #       ...
    #
    # 3. A target "jobs_E-H" which contains jobs for samples E-H with some settings shared between the jobs.
    #    Equivalent to a simple job list that repeats the shared settings for each job. The sub-groups
    #    must be named, and thus also become targets "jobs_E_F" and "jobs_G_H".
    #   jobs_E-H:
    #     override:
    #       some_other_setting: value_for_samples_E-H
    #     jobs_E_F:
    #       override:
    #         some_third_setting: value_for_samples_E_F
    #       targets:
    #         - sample: E
    #         - sample: F
    #     jobs_G_H:
    #       override:
    #         some_third_setting: value_for_samples_G_H
    #       targets:
    #         - sample: G
    #         - sample: H
    def add_target(self, tdef, tpath=[], tcfg=None):
        if isinstance(tdef, list):
            # Job list
            for job in tdef:
                if not isinstance(job, dict):
                    raise ConfigurationError(f"in target '{'/'.join(tpath)}', jobs must be mappings, but found {job!r}")
                Config.check_schema(job, f"target '{'/'.join(tpath)}'")
                jcfg = ChainMap(job, tcfg) if tcfg is not None else job
                for tname in tpath:
                    self.targets[tname].append({'job': jcfg, 'path': tpath})
        elif isinstance(tdef, dict):
            # Target group
            tdef = tdef.copy()
            if "override" in tdef:
                if (not isinstance(tdef["override"], dict)):
                    raise ConfigurationError(f"in target '{'/'.join(tpath)}', 'override' must be a dictionary but found a {type(tdef['override'])}")
                Config.check_schema(tdef["override"], f"target '{'/'.join(tpath)}' override")
                tcfg = ChainMap(tdef["override"], tcfg) if tcfg is not None else tdef["override"]
                del tdef["override"]
            if "targets" in tdef:
                self.add_target(tdef["targets"], tpath, tcfg)
                del tdef["targets"]
            self.add_target_group(tdef, tpath, tcfg)
        else:
            raise ConfigurationError(f"target '{'/'.join(tpath)}' should be a list or a dictionary but found {type(tdef)}")

# A job: a set of variables, and the steps it runs with them. It owns what lives
# as long as the job: its configuration, its temporary directory, and the copies
# of files in that directory, which later steps of the job reuse.
class Job:
    def __init__(self, variables):
        # Job-specific config. Once the temporary directory exists, a layer on
        # top binds tmp_dir to it.
        self.cfg = Config.instance.job_context(variables)
        # Temporary directory for job, created by create_tmp_dir()
        self.tmp_dir = None
        # Keep track for each file whether the newest version is in tmp, maps
        # input and output variables to their copy in tmp_dir
        self.tempfiles = {}

    # Execute the job. If failures of jobs are caught (--catch), return the
    # error instead of raising it.
    def run(self):
        try:
            self.execute()
        except Exception as e:
            if ARGS.catch:
                return e
            else:
                raise e

    # Execute all requested steps
    def execute(self):
        atexit.register(self.remove_tmp_dir)
        try:
            if STOP.is_set():
                raise Interrupted()
            self.create_tmp_dir()
            for step_name in Config.get_var(self.cfg, "steps"):
                if STOP.is_set():
                    raise Interrupted()
                Step(self, step_name).execute()
        finally:
            # Remove temporary files
            self.remove_tmp_dir()
            atexit.unregister(self.remove_tmp_dir)

    # Create temporary directory for job. Its name starts with tmp_dir, so a
    # tmp_dir without a directory part creates it in the current directory.
    def create_tmp_dir(self):
        tmp_dir_cfg = Config.expand_var(self.cfg, "tmp_dir")
        tmp_dir_base = os.path.dirname(tmp_dir_cfg) or "."
        tmp_dir_prefix = os.path.basename(tmp_dir_cfg)
        os.makedirs(tmp_dir_base, exist_ok=True)
        self.tmp_dir = tempfile.mkdtemp(dir=tmp_dir_base, prefix=tmp_dir_prefix)
        self.cfg = ChainMap({'tmp_dir': self.tmp_dir}, self.cfg)

    def remove_tmp_dir(self):
        if self.tmp_dir is not None:
            shutil.rmtree(self.tmp_dir)

# A step of a job. It owns what lives as long as the step: its configuration
# (the step's override, and the paths its script uses for inputs and outputs),
# its log, its script file, and the outputs it writes under a temporary name.
class Step:
    # The keys a step definition may have
    KEYS = ["script", "input", "output", "override"]

    # Check definition, the definition of step name (variable <name>_step).
    # where says where it comes from, for error messages.
    @staticmethod
    def check_schema(name, definition, where=None):
        prefix = f"{where}: " if where is not None else ""
        if not isinstance(definition, dict):
            raise ConfigurationError(f"{prefix}step '{name}' must be a mapping, but is {definition!r}")
        for key in definition:
            if key not in Step.KEYS:
                raise ConfigurationError(f"{prefix}step '{name}' has unknown key '{key}'")
        if "script" not in definition:
            raise ConfigurationError(f"{prefix}step '{name}' has no 'script'")
        if not isinstance(definition["script"], str):
            raise ConfigurationError(f"{prefix}step '{name}': 'script' must be a string, but is {definition['script']!r}")
        for key in ["input", "output"]:
            if key in definition:
                value = definition[key]
                if not (isinstance(value, list) and all(isinstance(v, str) for v in value)):
                    raise ConfigurationError(f"{prefix}step '{name}': '{key}' must be a list of strings, but is {value!r}")
        if "override" in definition:
            if not isinstance(definition["override"], dict):
                raise ConfigurationError(f"{prefix}step '{name}': 'override' must be a mapping, but is {definition['override']!r}")
            Config.check_schema(definition["override"], f"{prefix}step '{name}' override")

    # Look up and check the definition of step name. Errors in the definition
    # are not reported as failures of the step.
    def __init__(self, job, name):
        self.job = job
        self.name = name
        if f"{name}_step" not in job.cfg:
            raise ConfigurationError(f"step '{name}' is not defined (no variable '{name}_step')")
        step = job.cfg[f"{name}_step"]
        # Definitions are checked when they are loaded, but check the definition
        # this job actually uses once more
        Step.check_schema(name, step)
        step_override = step["override"] if "override" in step else {}
        # Within each step, we search for configuration keys first within the
        # step's override and then in the job's configuration. Configuration
        # updates are ephemeral, i.e. lost once the step is completed. This is
        # achieved by putting an empty dictionary which receives all updates as
        # the first entry of the dictionary chain we use for lookups and updates
        self.cfg = ChainMap({"step": name}, step_override, job.cfg)

        # Get input and output variables, and step script
        self.input_names = step["input"] if "input" in step else []
        self.output_names = step["output"] if "output" in step else []
        self.script = step["script"]

        # Set by expand_paths()
        self.input_files = None
        self.output_files = None
        self.log_file = None
        # The log file the step writes, once it was opened, for error messages
        self.log_written = None
        # Where the step's output goes: the log file, or the tee process that
        # writes it, or stdout. close_log() closes the log, so that it is
        # complete when the step is done.
        self.stdout = sys.stdout
        self.log_stream = None
        self.log_tee = None
        # Whether inputs are copied to tmp_dir, and outputs created there. Until
        # perform() reads the settings, nothing is copied.
        self.copy_inputs = False
        self.copy_outputs = False
        # Map input and output directories to temp directories
        self.temp_file_dir_map = {}
        # Outputs that the step writes under a temporary name, mapping the
        # output to the temporary name, if outputs are not copied. They are
        # renamed when the step succeeds, and removed when it fails unless
        # --keep is given.
        self.in_progress = {}

    # Execute the step. Errors are reported as failures of the step.
    def execute(self):
        try:
            self.perform()
        except Exception as e:
            raise self.failure(e)
        finally:
            # Close the log, and remove outputs of a failed step
            self.close_log()
            if not self.copy_outputs:
                self.discard_inplace_outputs()

    # Wrap error e, raised while running the step, in an error that names the
    # step, and the step's log file if one was written
    def failure(self, e):
        if isinstance(e, subprocess.CalledProcessError):
            if e.returncode < 0:
                msg = f"script was killed by signal {-e.returncode}"
            else:
                msg = f"script exited with status {e.returncode}"
        else:
            msg = str(e)
        log = f" (log: {self.log_written})" if self.log_written is not None else ""
        return ExecutionError(f"step '{self.name}' failed: {msg}{log}")

    def perform(self):
        self.expand_paths()

        # Check if the step needs to be executed
        if self.outputs_exist():
            # Only write to stdout if we're not running jobs concurrently
            if not ARGS.quiet:
                self.write_header(sys.stdout)
                print_atomic(f"    all outputs already exists, skipping step...")
            return

        # Redirect stdout to the log file. Now that we have a log file, write header
        self.open_log()
        self.write_header(self.stdout)

        # Check whether we should copy input files to tmp_dir and read from there,
        # and whether we should create outputs in tmp_dir and copy from there
        self.copy_inputs = Config.get_bool(self.cfg, "execute_copy_inputs")
        self.copy_outputs = Config.get_bool(self.cfg, "execute_copy_outputs")

        self.bind_inputs()
        self.bind_outputs()
        subprocess_failed = self.run_script()

        # In dry mode, we're done
        if ARGS.dry:
            return

        self.collect_outputs(subprocess_failed)
        # If the step failed, outputs written under a temporary name are removed
        # (or kept, with --keep) by execute()
        if not self.copy_outputs and subprocess_failed is None:
            self.commit_inplace_outputs()

        if ARGS.verbose:
            if subprocess_failed is None:
                print_atomic(f"    step done.", file=self.stdout)
            else:
                print_atomic(f"    step failed.", file=self.stdout)

        # Finally, re-raise failed subprocess error we caught earlier
        if subprocess_failed:
            raise subprocess_failed

    # Get expanded input and output file names, and the name of the log file
    # NOTE: Expansion of file names takes place in the *job* context, since the
    # names are supposed to agree between different steps
    def expand_paths(self):
        self.input_files = [Config.expand_var(self.job.cfg, f) for f in self.input_names]
        self.output_files = [Config.expand_var(self.job.cfg, f) for f in self.output_names]
        if "log_file" in self.cfg:
            self.log_file = Config.expand_var(self.cfg, "log_file")
        else:
            self.log_file = None

    def outputs_exist(self):
        return all([os.path.exists(f) for f in self.output_files if f != ""])

    # Write log header listing input and outputs
    def write_header(self, file):
        title_name = self.name.upper()
        print_atomic(f"*** {title_name}", file=file)

        # Report input and output files
        print_atomic("    input:", file=file)
        for f in self.input_files:
            if f != "":
                print_atomic(f"         - {f}", file=file)
        print_atomic("    output:", file=file)
        for f in self.output_files:
            if f != "":
                print_atomic(f"         - {f}", file=file)

        # Report log
        if self.log_file is not None:
            print_atomic(f"    log: {self.log_file}", file=file)

    def open_log(self):
        if self.log_file is not None and not ARGS.dry:
            # Create directory if it does not exist
            log_dir_name = os.path.dirname(self.log_file)
            if len(log_dir_name) > 0:
                os.makedirs(log_dir_name, exist_ok=True)
            # Only shadow output to stdout if we're not running jobs concurrently
            self.log_written = self.log_file
            if ARGS.quiet:
                self.log_stream = open(self.log_file, "w+", buffering=1)
            else:
                self.log_tee = subprocess.Popen(["tee", self.log_file], stdin=subprocess.PIPE,
                                                text=True, bufsize=1, close_fds=True)
                self.log_stream = self.log_tee.stdin
            self.stdout = self.log_stream
        else:
            self.stdout = sys.stdout

    def close_log(self):
        if self.log_stream is not None:
            try:
                self.log_stream.close()
            except BrokenPipeError:
                # tee is gone, e.g. killed by Ctrl-C
                pass
            self.log_stream = None
        if self.log_tee is not None:
            self.log_tee.wait()
            self.log_tee = None

    # Copy input files to tmp and update config accordingly
    def bind_inputs(self):
        job_cfg, step_cfg, tempfiles = self.job.cfg, self.cfg, self.job.tempfiles
        for input_name in self.input_names:
            # Copy file to tmp dir unless that's where the current version is
            # NOTE: Expansion happens in the *job* context here. For the input file the
            # reason is again that the expansion must agree between steps. For the temp file
            # we could in principle allow step-specific overrides, but then the name of the
            # temp file would depend on the step which created it, which seems silly.
            input_file = Config.expand_var(job_cfg, input_name)
            # Skip inputs which expand to an empty string
            if input_file == "":
                step_cfg[input_name] = ""
                continue
            if self.copy_inputs and input_name not in tempfiles:
                # Create a temp file for the input.
                # Create subdirs in tmp_dir for different inputs to avoid name clashes
                # should the basename of different input files be the same. But re-use
                # the same temp dir for input files from the same dir since sometimes
                # files are expected to be in the same directory (like a BAM file and its
                # index)
                input_file_dir = os.path.dirname(input_file)
                if input_file_dir in self.temp_file_dir_map:
                    temp_file_dir = self.temp_file_dir_map[input_file_dir]
                else:
                    temp_file_dir = os.path.join(self.job.tmp_dir, input_name)
                    os.makedirs(temp_file_dir, exist_ok=True)
                    self.temp_file_dir_map[input_file_dir] = temp_file_dir
                # Build final temp file name and copy data
                temp_file = os.path.join(temp_file_dir, os.path.basename(input_file))
                if os.path.isdir(input_file) and not ARGS.dry:
                    # Copy input directory to temp dir
                    if ARGS.verbose:
                        print_atomic(f"    copying directory {input_file}", file=self.stdout)
                        print_atomic(f"    to directory {temp_file} ...", file=self.stdout)
                    shutil.copytree(input_file, temp_file)
                elif not ARGS.dry:
                    # Copy input file to temp file
                    if ARGS.verbose:
                        print_atomic(f"    copying {input_file}", file=self.stdout)
                        print_atomic(f"    to {temp_file} ...", file=self.stdout)
                    shutil.copyfile(input_file, temp_file)
                # Future references to this input all re-use the copy we just created
                tempfiles[input_name] = temp_file
            # Update path in step-specific cfg
            if input_name in tempfiles:
                step_cfg[input_name] = tempfiles[input_name]
            else:
                step_cfg[input_name] = input_file

    # Name under which a step writes output path until it succeeds. It is in the
    # same directory, so it can be renamed cheaply, and keeps the extension,
    # which some tools use to choose the format (e.g. whether to compress)
    @staticmethod
    def in_progress_name(path):
        dir_name, base_name = os.path.split(path)
        return os.path.join(dir_name, f".in-progress.{base_name}")

    # Remove a file or directory if it exists
    @staticmethod
    def remove_path(path):
        if os.path.isdir(path) and not os.path.islink(path):
            shutil.rmtree(path)
        elif os.path.lexists(path):
            os.remove(path)

    # Generate temp file names for output files and update config accordingly
    def bind_outputs(self):
        job_cfg, step_cfg, tempfiles = self.job.cfg, self.cfg, self.job.tempfiles
        for output_name in self.output_names:
            output_file = Config.expand_var(job_cfg, output_name)
            # Skip outputs which expand to an empty string
            if output_file == "":
                step_cfg[output_name] = ""
                continue
            # The output file shouldn't already have a tempfile assigned
            if output_name in tempfiles:
                temp_file = tempfiles[output_name]
                raise ExecutionError(f"step output {temp_file} already created by a previous step")
            # If we're not copying outputs, the step writes the output under a
            # temporary name next to it, which is renamed once the step succeeds.
            # So a failed step never leaves an output that looks complete.
            if not self.copy_outputs:
                # Create directory
                dir_name = os.path.dirname(output_file)
                if len(dir_name) > 0:
                    os.makedirs(dir_name, exist_ok=True)
                progress_file = self.in_progress_name(output_file)
                if not ARGS.dry:
                    # Remove leftovers of an earlier failed run
                    self.remove_path(progress_file)
                    self.in_progress[output_file] = progress_file
                step_cfg[output_name] = progress_file
                continue
            # Otherwise, map output file to a file in tmp_dir
            # Same directory reuse logic as for input files
            output_file_dir = os.path.dirname(output_file)
            if output_file_dir in self.temp_file_dir_map:
                temp_file_dir = self.temp_file_dir_map[output_file_dir]
            else:
                temp_file_dir = os.path.join(self.job.tmp_dir, output_name)
                os.makedirs(temp_file_dir, exist_ok=True)
                self.temp_file_dir_map[output_file_dir] = temp_file_dir
            # Build final temp file name
            temp_file = os.path.join(temp_file_dir, os.path.basename(output_file))
            # Remove output file should it already exist
            if os.path.exists(temp_file) and not ARGS.dry:
                os.remove(temp_file)
            # Future references to this data all re-use the temporary copy this step creates
            tempfiles[output_name] = temp_file
            # Update path in step-specific cfg
            step_cfg[output_name] = temp_file

    # Write the script file and run it. If we're supposed to keep outputs of
    # failed steps (--keep), return the error instead of raising it.
    # NOTE: We use the *step* context in the expansions here, i.e. allow step-specific overrides
    def run_script(self):
        step_cfg = self.cfg
        subprocess_failed = None
        try:
            # Create script file
            shell = Config.expand_var(step_cfg, "shell")
            (fd, step_cfg["script_file"]) = tempfile.mkstemp(dir=self.job.tmp_dir)
            with os.fdopen(fd, "w") as f:
                f.write(f"#!{shell}\n")
                f.write(Config.expand(self.script, step_cfg))
            os.chmod(step_cfg["script_file"], 0o755)
            # Echo script for debugging purposes
            if ARGS.verbose:
                print_atomic(f"    step script:", file=self.stdout)
                with open(step_cfg["script_file"], "r") as f:
                    for l in f.readlines():
                        l = l.rstrip()
                        print_atomic(f"    | {l}", file=self.stdout)

            # Run script
            execute_cmd = Config.expand_var(step_cfg, "execute_cmd")
            if ARGS.verbose:
                print_atomic(f"    executor: {execute_cmd}", file=self.stdout)
                if not ARGS.dry:
                    print_atomic(f"    running step ...", file=self.stdout)
            if not ARGS.dry:
                try:
                    subprocess.run(execute_cmd, shell=True, executable=shell,
                                   stdout=self.stdout, stderr=self.stdout, check=True)
                except Exception as e:
                    # If we're supposed to keep outputs of failed steps we mustn't raise here
                    if ARGS.keep:
                        subprocess_failed = e
                    else:
                        raise e
        finally:
            if "script_file" in step_cfg:
                os.remove(step_cfg["script_file"])
        return subprocess_failed

    # Check that the outputs exist, and copy outputs created in tmp_dir to their
    # final location. Only complain about missing outputs for steps that succeeded.
    def collect_outputs(self, subprocess_failed):
        for output_name in self.output_names:
            output_file = Config.expand_var(self.job.cfg, output_name)
            # Skip outputs which expand to an empty string
            if output_file == "":
                continue
            # Just check that the output exists if we're not copying outputs,
            # it is renamed by commit_inplace_outputs() once all outputs are there.
            if not self.copy_outputs:
                if not os.path.lexists(self.in_progress[output_file]) and subprocess_failed is None:
                    raise ExecutionError(f"script did not produce {output_file}")
                continue
            # Otherwise, copy output from tmp_dir
            temp_file = self.job.tempfiles[output_name]
            if not os.path.exists(temp_file):
                if subprocess_failed is None:
                    raise ExecutionError(f"script did not produce {temp_file}")
                else:
                    continue
            if os.path.isdir(temp_file):
                if ARGS.verbose:
                    print_atomic(f"    copying directory {temp_file}", file=self.stdout)
                    print_atomic(f"    to directory {output_file} ...", file=self.stdout)
                shutil.copytree(temp_file, output_file)
            else:
                if ARGS.verbose:
                    print_atomic(f"    copying {temp_file}", file=self.stdout)
                    print_atomic(f"    to {output_file} ...", file=self.stdout)
                # Create directory
                dir_name = os.path.dirname(output_file)
                if len(dir_name) > 0:
                    os.makedirs(dir_name, exist_ok=True)
                # Copy
                shutil.copy(temp_file, output_file)

    # Rename outputs written under a temporary name, once the step succeeded.
    # Only used if outputs are not copied.
    def commit_inplace_outputs(self):
        assert not self.copy_outputs
        for output_file, progress_file in self.in_progress.items():
            if ARGS.verbose:
                print_atomic(f"    moving {progress_file}", file=self.stdout)
                print_atomic(f"    to {output_file} ...", file=self.stdout)
            os.replace(progress_file, output_file)
        self.in_progress.clear()

    # Remove outputs written under a temporary name that were not renamed, i.e.
    # outputs of a failed step, unless --keep is given. Only used if outputs are
    # not copied.
    def discard_inplace_outputs(self):
        assert not self.copy_outputs
        if not ARGS.keep:
            for progress_file in self.in_progress.values():
                self.remove_path(progress_file)
        self.in_progress.clear()

# Parse the command line. The parser cannot actually distinguish between targets
# and configuration overrides, and thus puts all extra arguments in targets, see
# Config.apply_settings().
def parse_command_line():
    global ARGS
    ARGS = parser.parse_args()

    if ARGS.quiet is None:
        ARGS.quiet = (ARGS.jobs > 1)

    if ARGS.catch is None:
        ARGS.catch = (len(ARGS.targets) > 0)

def main():
    # Make output unbuffered
    sys.stdout = io.TextIOWrapper(open(sys.stdout.fileno(), 'wb', 0), write_through=True)

    error_code = 0
    try:
        parse_command_line()

        # On Ctrl-C, let running steps end and start no new ones (see STOP)
        signal.signal(signal.SIGINT, handle_sigint)

        config = Config()
        config.load(ARGS.config, [ u for us in ARGS.use for u in us if u ])
        # The parser puts targets and settings together into ARGS.targets
        ARGS.targets = config.apply_settings(ARGS.targets, ARGS.steps)
        ARGS.settings = []
        targets = Targets()

        # List targets if requested and exit
        if ARGS.list_targets:
            targets.list()
            sys.exit(0)

        if len(ARGS.targets) > 0:
            error_code = targets.run(ARGS.targets)
        else:
            # Without targets, run a single job with the global configuration,
            # and don't catch its failure
            Job({}).execute()
    except Interrupted:
        pass
    except Exception as e:
        print_atomic(f"ERROR: {e}", file=sys.stderr)
        error_code = 1

    if STOP.is_set():
        print_atomic("interrupted", file=sys.stderr)
        error_code = 130
    sys.exit(error_code)

if __name__ == "__main__":
    main()
