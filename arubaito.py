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
parser.add_argument("config",
                    help="config file in YAML format")
parser.add_argument("targets", nargs="*", metavar="target_group",
                    help="target groups to process")
parser.add_argument("settings", nargs="*", metavar="KEY=VALUE",
                    help="override config file settings")

CFG_SEARCHPATH = [ "./", os.path.join(os.path.dirname(os.path.realpath(__file__)), "pipelines") ]

# Set by the SIGINT handler. Running steps receive Ctrl-C from the terminal
# themselves; arubaito only stops starting new jobs and steps.
STOP = threading.Event()

def handle_sigint(signum, frame):
    if not STOP.is_set():
        STOP.set()
        print("interrupted, waiting for running steps to finish", file=sys.stderr)

# Set later
CFG = None
ARGS = None
CFG_CMDLINE = None
TARGETS = None

# Load config
#
# loading lists the files whose loading is in progress, i.e. the chain of "use"
# entries that led to this file. It is used to detect circular "use" entries.
def load_config(name, loading=()):
    # Turn config name into a filename
    file_name = f"{name}.yaml" if not name.endswith(".yaml") else name
    name = name if not name.endswith(".yaml") else name[0:-5]
    # Locate file on search path
    file_path = None
    for dir in CFG_SEARCHPATH:
        candidate = os.path.join(dir, file_name)
        if os.path.exists(candidate):
            file_path = candidate
            break
    if file_path is None:
        raise ConfigurationError(f"unable to locate configuration file {file_name}")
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
    # Set _<name>_dir to the directory that contains the configuration file,
    # this allows pipelines to refer to tools by a relative path. If the
    # configuration was given as a path, <name> is the file's base name.
    cfg[f"_{os.path.basename(name)}_dir"] = os.path.dirname(file_path)
    # Recursively load configurations listed in "use"
    if "use" in cfg:
        base_names = cfg["use"]
        if isinstance(base_names, str):
            base_names = [ base_names ]
        if not isinstance(base_names, list) or not all([ isinstance(v, str) for v in base_names ]):
            raise ConfigurationError("'use' must be a string or a list of string of configurations to load")
        for base_name in base_names:
            base = load_config(base_name, loading)
            base.update(cfg)
            cfg = base
    return cfg

# Return the value of a boolean setting, which must be True or False
def cfg_bool(cfg, name, default=False):
    value = cfg.get(name, default)
    if not isinstance(value, bool):
        raise ConfigurationError(f"{name} must be True or False, not '{value}'")
    return value

# Return the value of variable name, which must be defined
def cfg_get(cfg, name):
    try:
        return cfg[name]
    except KeyError:
        raise ConfigurationError(f"variable '{name}' is not defined") from None

# Return the expanded value of variable name, which must be defined and a string
def expand_var(cfg, name):
    value = cfg_get(cfg, name)
    if not isinstance(value, str):
        raise ConfigurationError(f"variable '{name}' must be a string, but is {value!r}")
    return expand(value, cfg)

# Function to expand configuration settings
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
    vq = value.replace("{{", "{{{{").replace("}}", "}}}}")
    try:
        vp = vq.format_map(cfg)
    except KeyError as e:
        raise ConfigurationError(f"configuration key {e} is undefined during expansion of:\n{value}")
    i = 0
    stack = [value]
    while value != vp:
        if i > 100:
          raise ConfigurationError(f"expansion does not terminate (circular variable references?) for:\n{stack[0]}")
        value = vp
        # Same quoting of {{ and }} as above
        vq = value.replace("{{", "{{{{").replace("}}", "}}}}")
        stack.append(value)
        try:
            vp = vq.format_map(cfg)
        except KeyError as e:
            ctxt = "\nproduced by expanding\n".join(reversed(stack))
            raise ConfigurationError(f"configuration key {e} is undefined during expansion of:\n{ctxt}")
        i += 1
    return value.replace("{{", "{").replace("}}", "}")

# Add targets from dictionary tdefs into global TARGETS list
def add_targets(tdefs, tpath=[], tcfg=None):
    global TARGETS
    if (not isinstance(tdefs, dict)):
        raise ConfigurationError(f"'targets' must be a dictionary, but found a {type(tdefs)}")
    for tname, tdef in tdefs.items():
        if (tname not in TARGETS):
            TARGETS[tname] = list()
        add_target(tdef, tpath + [tname], tcfg)

# Add a target defined by tdef into global TARGETS list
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
def add_target(tdef, tpath=[], tcfg=None):
    global TARGETS
    if isinstance(tdef, list):
        # Job list
        for job in tdef:
            jcfg = ChainMap(job, tcfg) if tcfg is not None else job
            for tname in tpath:
                TARGETS[tname].append({'job': jcfg, 'path': tpath})
    elif isinstance(tdef, dict):
        # Target group
        tdef = tdef.copy()
        if "override" in tdef:
            if (not isinstance(tdef["override"], dict)):
                raise ConfigurationError(f"in target '{'/'.join(tpath)}', 'override' must be a dictionary but found a {type(tdef['override'])}")
            tcfg = ChainMap(tdef["override"], tcfg) if tcfg is not None else tdef["override"]
            del tdef["override"]
        if "targets" in tdef:
            add_target(tdef["targets"], tpath, tcfg)
            del tdef["targets"]
        add_targets(tdef, tpath, tcfg)
    else:
        raise ConfigurationError(f"target '{'/'.join(tpath)}' should be a list or a dictionary but found {type(tdef)}")

# Name under which a step writes output path until it succeeds. It is in the same
# directory, so it can be renamed cheaply, and keeps the extension, which some
# tools use to choose the format (e.g. whether to compress)
def in_progress_name(path):
    dir_name, base_name = os.path.split(path)
    return os.path.join(dir_name, f".in-progress.{base_name}")

# Remove a file or directory if it exists
def remove_path(path):
    if os.path.isdir(path) and not os.path.islink(path):
        shutil.rmtree(path)
    elif os.path.lexists(path):
        os.remove(path)

# Wrap error e, raised while running step step_name, in an error that names the
# step, and the step's log file if one was written
def step_error(step_name, log_file, e):
    if isinstance(e, subprocess.CalledProcessError):
        if e.returncode < 0:
            msg = f"script was killed by signal {-e.returncode}"
        else:
            msg = f"script exited with status {e.returncode}"
    else:
        msg = str(e)
    log = f" (log: {log_file})" if log_file is not None else ""
    return ExecutionError(f"step '{step_name}' failed: {msg}{log}")

# Function to execute all requested steps
def execute_job(job):
    # Create job-specific config
    job_cfg = ChainMap(CFG_CMDLINE, job, CFG)

    # Temporary directory for job, created below
    tmp_dir = None
    def cleanup_tempfiles():
        if tmp_dir is not None:
            shutil.rmtree(tmp_dir)
    atexit.register(cleanup_tempfiles)

    # Keep track for each file whether the newest version is in tmp
    tempfiles = {}

    # The step that is running, and the log file it writes, for error messages
    current_step = None
    current_log = None

    # Outputs of the running step that it writes under a temporary name, mapping
    # the output to the temporary name. They are renamed when the step succeeds,
    # and removed when it fails unless --keep is given.
    in_progress = {}
    def discard_in_progress():
        if not ARGS.keep:
            for progress_file in in_progress.values():
                remove_path(progress_file)
        in_progress.clear()

    # The log file the running step writes, or the tee process that writes it.
    # close_log() closes it, so that the log is complete when the step is done.
    log_stream = None
    log_tee = None
    def close_log():
        nonlocal log_stream, log_tee
        if log_stream is not None:
            try:
                log_stream.close()
            except BrokenPipeError:
                # tee is gone, e.g. killed by Ctrl-C
                pass
            log_stream = None
        if log_tee is not None:
            log_tee.wait()
            log_tee = None

    try:
        if STOP.is_set():
            raise Interrupted()

        # Create temporary directory for job. Its name starts with tmp_dir, so
        # a tmp_dir without a directory part creates it in the current directory.
        tmp_dir_cfg = expand_var(job_cfg, "tmp_dir")
        tmp_dir_base = os.path.dirname(tmp_dir_cfg) or "."
        tmp_dir_prefix = os.path.basename(tmp_dir_cfg)
        os.makedirs(tmp_dir_base, exist_ok=True)
        tmp_dir = tempfile.mkdtemp(dir=tmp_dir_base, prefix=tmp_dir_prefix)
        job_cfg = ChainMap({'tmp_dir': tmp_dir}, job_cfg)

        # Execute steps
        for step_name in cfg_get(job_cfg, "steps"):
            close_log()
            current_step, current_log = None, None
            if STOP.is_set():
                raise Interrupted()
            # Within each step, we search for configuration keys first within the
            # step's 'cfg' entry and then at the configuration root. Configuration
            # updates are emphemeral, i.e. lost once the step is completed. This
            # is achieved by putting an empty dictionary which received all updates
            # as the first entry of the dictionary chain we use for lookups and updates
            if f"{step_name}_step" not in job_cfg:
                raise ConfigurationError(f"step '{step_name}' is not defined (no variable '{step_name}_step')")
            step = job_cfg[f"{step_name}_step"]
            if not isinstance(step, dict):
                raise ConfigurationError(f"step '{step_name}' is not properly defined")
            if "override" in step:
                step_override = step["override"]
                if not isinstance(step_override, dict):
                    raise ConfigurationError(f"step '{step_name}' has invalid 'override' setting (" +
                                             f"{type(step_override)} instead of dictionary)")
            else:
                step_override = {}
            step_cfg = ChainMap({"step": step_name}, step_override, job_cfg)

            # Get upper-case step name, input and output files, and step script
            input_names = step["input"] if "input" in step else []
            output_names = step["output"] if "output" in step else []
            if "script" not in step:
                raise ConfigurationError(f"step '{step_name}' has no 'script'")
            script = step["script"]
            # From here on, errors are reported as failures of this step
            current_step = step_name
            
            # Get expanded input and output file names
            # NOTE: Expansion takes place in the *job* context, since the names
            # are supposed to agree between different steps
            input_files = [expand_var(job_cfg, f) for f in input_names]
            output_files = [expand_var(job_cfg, f) for f in output_names]
            
            # Determine name of log file (if any)
            if "log_file" in step_cfg:
                log_file = expand_var(step_cfg, "log_file")
            else:
                log_file = None
            
            # Function to write log header listing input and outputs
            def log_header(file):
                title_name = step_name.upper()
                print(f"*** {title_name}", file=file)

                # Report input and output files
                print("    input:", file=file)
                for f in input_files:
                    if f != "":
                        print(f"         - {f}", file=file)
                print("    output:", file=file)
                for f in output_files:
                    if f != "":
                        print(f"         - {f}", file=file)
                
                # Report log
                if log_file is not None:
                    print(f"    log: {log_file}", file=file)

            # Check if the step needs to be executed
            if all([os.path.exists(f) for f in output_files if f != ""]):
                # Only write to stdout if we"re not running jobs concurrently
                if not ARGS.quiet:
                    log_header(sys.stdout)
                    print(f"    all outputs already exists, skipping step...")
                continue

            # Redirecet stdout to the log file
            if log_file is not None and not ARGS.dry:
                # Create directory if it does not exist
                log_dir_name = os.path.dirname(log_file)
                if len(log_dir_name) > 0:
                    os.makedirs(log_dir_name, exist_ok=True)
                # Only shadow output to stdout if we're not running jobs concurrently
                current_log = log_file
                if ARGS.quiet:
                    log_stream = open(log_file, "w+", buffering=1)
                else:
                    log_tee = subprocess.Popen(["tee", log_file], stdin=subprocess.PIPE,
                                               text=True, bufsize=1, close_fds=True)
                    log_stream = log_tee.stdin
                step_stdout = log_stream
            else:
                step_stdout = sys.stdout

            # Now that we have a log file, write header
            log_header(step_stdout)
            
            # Check whether we should copy input files to tmp_dir and read from there,
            # and whether we should create ouputs in tmp_dir and copy from there
            execute_copy_inputs = cfg_bool(step_cfg, "execute_copy_inputs")
            execute_copy_outputs = cfg_bool(step_cfg, "execute_copy_outputs")

            # Map input directories to temp directories
            temp_file_dir_map = {}
            
            # Copy input files to tmp and update config accordingly
            for input_name in input_names:
                # Copy file to tmp dir unless that's where the current version is
                # NOTE: Expansion happens in the *global* context here. For the input file the
                # reason is again that the expansion must agree between steps. For the temp file
                # we could in principle allow step-specific overrides, but then the name of the
                # temp file would depend on the step which created it, which seems silly.
                input_file = expand_var(job_cfg, input_name)
                # Skip inputs which expand to an empty string
                if input_file == "":
                    step_cfg[input_name] = ""
                    continue
                if execute_copy_inputs and input_name not in tempfiles:
                    # Create a temp file for the input.
                    # Create subdirs in tmp_dir for different inputs to avoid name clashes
                    # should the basename of different input files be the same. But re-use
                    # the same temp dir for input files from the same dir since sometimes
                    # files are expected to be in the same directory (like a BAM file and its
                    # index)
                    input_file_dir = os.path.dirname(input_file)
                    if input_file_dir in temp_file_dir_map:
                        temp_file_dir = temp_file_dir_map[input_file_dir]
                    else:
                        temp_file_dir = os.path.join(tmp_dir, input_name)
                        os.makedirs(temp_file_dir, exist_ok=True)
                        temp_file_dir_map[input_file_dir] = temp_file_dir
                    # Build final temp file name and copy data
                    temp_file = os.path.join(temp_file_dir, os.path.basename(input_file))
                    if os.path.isdir(input_file) and not ARGS.dry:
                        # Copy input diretory to temp dir
                        if ARGS.verbose:
                            print(f"    copying directory {input_file}", file=step_stdout)
                            print(f"    to directory {temp_file} ...", file=step_stdout)
                        shutil.copytree(input_file, temp_file)
                    elif not ARGS.dry:
                        # Copy input file to temp file
                        if ARGS.verbose:
                            print(f"    copying {input_file}", file=step_stdout)
                            print(f"    to {temp_file} ...", file=step_stdout)
                        shutil.copyfile(input_file, temp_file)
                    # Future references to this input all re-use the copy we just created
                    tempfiles[input_name] = temp_file
                # Update path in step-specific cfg
                if input_name in tempfiles:
                    step_cfg[input_name] = tempfiles[input_name]
                else:
                    step_cfg[input_name] = input_file

            # Generate temp file names for output files
            for output_name in output_names:
                output_file = expand_var(job_cfg, output_name)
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
                if not execute_copy_outputs:
                    # Create directory
                    dir_name = os.path.dirname(output_file)
                    if len(dir_name) > 0:
                        os.makedirs(dir_name, exist_ok=True)
                    progress_file = in_progress_name(output_file)
                    if not ARGS.dry:
                        # Remove leftovers of an earlier failed run
                        remove_path(progress_file)
                        in_progress[output_file] = progress_file
                    step_cfg[output_name] = progress_file
                    continue
                # Otherwise, map output file to a file in tmp_dir
                # Same directory reuse logic as for input files
                output_file_dir = os.path.dirname(output_file)
                if output_file_dir in temp_file_dir_map:
                    temp_file_dir = temp_file_dir_map[output_file_dir]
                else:
                    temp_file_dir = os.path.join(tmp_dir, output_name)
                    os.makedirs(temp_file_dir, exist_ok=True)
                    temp_file_dir_map[output_file_dir] = temp_file_dir
                # Build final temp file name
                temp_file = os.path.join(temp_file_dir, os.path.basename(output_file))
                # Remove output file should it already exist
                if os.path.exists(temp_file) and not ARGS.dry:
                    os.remove(temp_file)
                # Future references to this data all re-use the temporary copy this step creates
                tempfiles[output_name] = temp_file
                # Update path in step-specific cfg
                step_cfg[output_name] = temp_file

            # Execute step
            # NOTE: We use the *local* context in the expansions here, i.e. allow step-specific overrides
            subprocess_failed = None
            try:
                # Create script file
                shell = expand_var(step_cfg, "shell")
                (fd, step_cfg["script_file"]) = tempfile.mkstemp(dir=tmp_dir)
                with os.fdopen(fd, "w") as f:
                    f.write(f"#!{shell}\n")
                    f.write(expand(script, step_cfg))
                os.chmod(step_cfg["script_file"], 0o755)
                # Echo script for debugging purposes
                if ARGS.verbose:
                    print(f"    step script:", file=step_stdout)
                    with open(step_cfg["script_file"], "r") as f:
                        for l in f.readlines():
                            l = l.rstrip()
                            print(f"    | {l}", file=step_stdout)
                
                # Run script
                execute_cmd = expand_var(step_cfg, "execute_cmd")
                if ARGS.verbose:
                    print(f"    executor: {execute_cmd}", file=step_stdout)
                    if not ARGS.dry:
                        print(f"    running step ...", file=step_stdout)
                if not ARGS.dry:
                    try:
                        subprocess.run(execute_cmd, shell=True, executable=shell,
                                       stdout=step_stdout, stderr=step_stdout, check=True)
                    except Exception as e:
                        # If we're supposed to keep outputs of failed targets we musn't raise here
                        if ARGS.keep:
                            subprocess_failed = e
                        else:
                            raise e
            finally:
                if "script_file" in step_cfg:
                    os.remove(step_cfg["script_file"])
                
            # In dry mode, we're done
            if ARGS.dry:
                continue
            
            # Copy output files from tmp_dir
            for output_name in output_names:
                output_file = expand_var(job_cfg, output_name)
                # Skip outputs which expand to an empty string
                if output_file == "":
                    continue
                # Just check that the output exists if we're not copying outputs,
                # it is renamed below once all outputs are there.
                # Only complain about missing outputs for targets that succeeded
                if not execute_copy_outputs:
                    if not os.path.lexists(in_progress[output_file]) and subprocess_failed is None:
                        raise ExecutionError(f"script did not produce {output_file}")
                    continue
                # Otherwise, copy output from tmp_dir
                # Only complain about missing ouputs for targets that succeeded
                temp_file = tempfiles[output_name]
                if not os.path.exists(temp_file):
                    if subprocess_failed is None:
                        raise ExecutionError(f"script did not produce {temp_file}")
                    else:
                        continue
                if os.path.isdir(temp_file):
                    if ARGS.verbose:
                        print(f"    copying directory {temp_file}", file=step_stdout)
                        print(f"    to directory {output_file} ...", file=step_stdout)
                    shutil.copytree(temp_file, output_file)
                else:
                    if ARGS.verbose:
                        print(f"    copying {temp_file}", file=step_stdout)
                        print(f"    to {output_file} ...", file=step_stdout)
                    # Create directory
                    dir_name = os.path.dirname(output_file)
                    if len(dir_name) > 0:
                        os.makedirs(dir_name, exist_ok=True)
                    # Copy
                    shutil.copy(temp_file, output_file)

            # Rename outputs written under a temporary name, now that the step
            # succeeded. If it failed, they are removed (or kept, with --keep) below.
            if subprocess_failed is None:
                for output_file, progress_file in in_progress.items():
                    if ARGS.verbose:
                        print(f"    moving {progress_file}", file=step_stdout)
                        print(f"    to {output_file} ...", file=step_stdout)
                    os.replace(progress_file, output_file)
                in_progress.clear()

            if ARGS.verbose:
                if subprocess_failed is None:
                    print(f"    step done.", file=step_stdout)
                else:
                    print(f"    step failed.", file=step_stdout)
                    
            # Finally, re-raise failed subprocess error we caught earlier
            if subprocess_failed:
                raise subprocess_failed
    except Exception as e:
        if current_step is not None:
            e = step_error(current_step, current_log, e)
        if ARGS.catch:
            return e
        else:
            raise e
    finally:
        # Close the log of the last step, and remove temporary files, including
        # outputs of a failed step
        close_log()
        discard_in_progress()
        cleanup_tempfiles()
        atexit.unregister(cleanup_tempfiles)

def main():
    global ARGS, CFG, CFG_CMDLINE, TARGETS

    # Make output unbuffered
    sys.stdout = io.TextIOWrapper(open(sys.stdout.fileno(), 'wb', 0), write_through=True)

    error_code = 0
    try:
        # Parse arguments
        # NOTE: The parser cannot actually distinguish between target and
        # configuration overrides, and thus puts all extra arguments in targets.
        # We thus must split the targets manually into actual targets and seettings.
        ARGS = parser.parse_args()

        if ARGS.quiet is None:
            ARGS.quiet = (ARGS.jobs > 1)
        
        if ARGS.catch is None:
            ARGS.catch = (len(ARGS.targets) > 0)

        # On Ctrl-C, let running steps end and start no new ones (see STOP)
        signal.signal(signal.SIGINT, handle_sigint)

        # Load config
        CFG = load_config(ARGS.config)
    
        # Command-line cfg overrides
        CFG_CMDLINE = {}
    
        # Steps is special-cased to support comma-separated lists
        if ARGS.steps is not None:
            CFG_CMDLINE["steps"] = ARGS.steps

        # Split ARGS.targets into actual targets and settings, apply setting to config
        targets_or_settings = ARGS.targets
        in_targets = True
        ARGS.targets = []
        ARGS.settings = []
        for i in range(0, len(targets_or_settings)):
            arg = targets_or_settings[i]
            in_targets = in_targets and "=" not in arg
            if in_targets:
                if arg == "all":
                    if not CFG.get("targets"):
                        raise ArgumentError("target 'all' requested, but the configuration defines no targets")
                    ARGS.targets.extend(CFG["targets"].keys())
                else:
                    ARGS.targets.append(arg)
            else:
                key_value = arg.split("=", maxsplit=1)
                if len(key_value) < 2:
                    raise ArgumentError(f"invalid argument {arg}, must be of the form KEY=VALUE")
                try:
                    key, value = key_value[0], yaml.safe_load(io.StringIO(key_value[1]))
                except yaml.YAMLError as e:
                    raise ArgumentError(f"invalid YAML syntax in: {key_value[0]}={key_value[1]}\n{e}") from e
                CFG_CMDLINE[key] = value

        # Build list of targets
        TARGETS = {}
        if "targets" in CFG:
            add_targets(CFG["targets"])
    
        # List targets if requested and exit
        if ARGS.list_targets:
            for tname, tgts in TARGETS.items():
                print(f'=== TARGET: {tname}')
                for tgt in tgts:
                    tjob, tpath = tgt["job"], tgt["path"]
                    first = True
                    for n, v in tjob.items():
                        print(f'  {"-" if first else " "} {n}: {v}')
                        first = False
            sys.exit(0)

        # Execute all jobs in target
        if len(ARGS.targets) > 0:
            POOL = concurrent.futures.ThreadPoolExecutor(max_workers=ARGS.jobs)
            for target in ARGS.targets:
                if STOP.is_set():
                    break
                if target not in TARGETS:
                    raise ArgumentError(f"invalid target {target}")
                if not ARGS.quiet:
                    print(f'=== TARGET: {target}')
                for r in POOL.map(execute_job, [ t['job'] for t in TARGETS[target] ]):
                    if isinstance(r, Interrupted):
                        error_code = 1
                    elif isinstance(r, Exception):
                        print(f'JOB FAILED: {r}')
                        error_code = 1
                if not ARGS.quiet:
                    print(f'=== COMPLETED TARGET: {target}')
        else:
            ARGS.catch = False
            execute_job({})
    except Interrupted:
        pass
    except Exception as e:
        print(f"ERROR: {e}", file=sys.stderr)
        error_code = 1

    if STOP.is_set():
        print("interrupted", file=sys.stderr)
        error_code = 130
    sys.exit(error_code)

if __name__ == "__main__":
    main()
