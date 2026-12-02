"""Tests of the engine itself (arubaito.py), with small hand-written configurations
instead of the pipelines."""
import textwrap

import pytest

from conftest import run_arubaito


def write_config(tmp_path, script, *settings):
    """Write a configuration c.yaml with one step s that runs script and has output o
    (out.txt.gz in tmp_path), and run the step locally."""
    (tmp_path / "c.yaml").write_text(textwrap.dedent(f"""\
        shell: /bin/bash
        execute_cmd: '{{script_file}}'
        tmp_dir: '{tmp_path}/tmp/job-'
        steps: [s]
        s_step:
          output: [o]
          script: {script!r}
        o: '{tmp_path}/out.txt.gz'
        """) + "".join(f"{s}\n" for s in settings))


def run(tmp_path, *args):
    return run_arubaito(*args, "c", env=None, cwd=tmp_path)


# Steps write their outputs under a temporary name next to the output, which is
# renamed once the step succeeds

def test_output_is_written_under_temporary_name(tmp_path):
    write_config(tmp_path, "echo '{o}' > '{o}'")
    r = run(tmp_path)
    assert r.returncode == 0
    # The temporary name is in the same directory and keeps the extension
    assert (tmp_path / "out.txt.gz").read_text() == f"{tmp_path}/.in-progress.out.txt.gz\n"
    assert not (tmp_path / ".in-progress.out.txt.gz").exists()


def test_failed_step_leaves_no_output(tmp_path):
    write_config(tmp_path, "echo partial > '{o}'; exit 1")
    r = run(tmp_path)
    assert r.returncode == 1
    assert not (tmp_path / "out.txt.gz").exists()
    assert not (tmp_path / ".in-progress.out.txt.gz").exists()
    # So the next run runs the step again, instead of skipping it
    r = run(tmp_path)
    assert r.returncode == 1
    assert "skipping step" not in r.stdout


def test_failed_step_with_keep_keeps_temporary_output(tmp_path):
    write_config(tmp_path, "echo partial > '{o}'; exit 1")
    r = run(tmp_path, "--keep")
    assert r.returncode == 1
    assert not (tmp_path / "out.txt.gz").exists()
    assert (tmp_path / ".in-progress.out.txt.gz").read_text() == "partial\n"


# Characterization tests of how jobs and steps are run: which context variables
# are looked up in, which paths scripts see, and what is cleaned up when.

def write_yaml(tmp_path, text):
    """Write c.yaml, with the settings to run steps locally, plus text. TMP in text
    stands for tmp_path."""
    (tmp_path / "c.yaml").write_text(textwrap.dedent(f"""\
        shell: /bin/bash
        execute_cmd: '{{script_file}}'
        tmp_dir: '{tmp_path}/tmp/job-'
        """) + textwrap.dedent(text).replace("TMP", str(tmp_path)))


def arubaito(tmp_path, *args):
    return run_arubaito(*args, env=None, cwd=tmp_path)


def tmp_dirs_left(tmp_path):
    return list((tmp_path / "tmp").iterdir()) if (tmp_path / "tmp").exists() else []


def test_variable_precedence(tmp_path):
    # Each variable is defined up to a different layer. Output paths are expanded
    # without the step override, log_file and the script with it.
    write_yaml(tmp_path, """\
        a: global
        b: global
        c: global
        d: global
        e: global
        f: global
        steps: [s]
        s_step:
          override:
            f: step
          output: [o]
          script: |
            echo '{a} {b} {c} {d} {e} {f}' > '{o}'
        o: 'TMP/out-{f}.txt'
        log_file: 'TMP/{f}.log'
        targets:
          outer:
            override:
              b: outer
              c: outer
              d: outer
              e: outer
              f: outer
            inner:
              override:
                c: inner
                d: inner
                e: inner
                f: inner
              targets:
                - d: job
                  e: job
                  f: job
        """)
    r = arubaito(tmp_path, "c", "inner", "e=cmdline", "f=cmdline")
    assert r.returncode == 0
    assert (tmp_path / "out-cmdline.txt").read_text() == "global outer inner job cmdline step\n"
    assert (tmp_path / "step.log").exists()


def test_steps_and_step_definitions_come_from_job_context(tmp_path):
    write_yaml(tmp_path, """\
        steps: [s]
        s_step:
          output: [o1]
          script: echo global > '{o1}'
        x_step:
          output: [o2]
          script: echo x > '{o2}'
        o1: TMP/o1.txt
        o2: TMP/o2.txt
        targets:
          t:
            override:
              steps: [s, x]
            targets:
              - s_step:
                  output: [o1]
                  script: echo job > '{o1}'
        """)
    r = arubaito(tmp_path, "c", "t")
    assert r.returncode == 0
    assert (tmp_path / "o1.txt").read_text() == "job\n"
    assert (tmp_path / "o2.txt").read_text() == "x\n"


@pytest.mark.parametrize("mode", ["in-place", "execute_copy_inputs=True", "execute_copy_outputs=True"])
def test_paths_scripts_see(tmp_path, mode):
    # Variables derived from inputs and outputs follow the paths the script uses,
    # the log header shows the real paths
    (tmp_path / "in.txt").write_text("in\n")
    write_yaml(tmp_path, """\
        steps: [s]
        i: TMP/in.txt
        o: TMP/out.txt
        i_alias: '{i}'
        o_idx: '{o}.idx'
        s_step:
          input: [i]
          output: [o]
          script: |
            echo '{i_alias}' > '{o}'
            echo '{o_idx}' >> '{o}'
            echo '{tmp_dir}' >> '{o}'
            test -d '{tmp_dir}'
        """)
    r = arubaito(tmp_path, "c", *([] if mode == "in-place" else [mode]))
    assert r.returncode == 0
    i_alias, o_idx, tmp_dir = (tmp_path / "out.txt").read_text().splitlines()
    assert tmp_dir.startswith(f"{tmp_path}/tmp/job-")
    if mode == "execute_copy_inputs=True":
        assert i_alias == f"{tmp_dir}/i/in.txt"
    else:
        assert i_alias == f"{tmp_path}/in.txt"
    if mode == "execute_copy_outputs=True":
        assert o_idx == f"{tmp_dir}/o/out.txt.idx"
    else:
        assert o_idx == f"{tmp_path}/.in-progress.out.txt.idx"
    assert f"         - {tmp_path}/in.txt\n" in r.stdout
    assert f"         - {tmp_path}/out.txt\n" in r.stdout
    assert tmp_dirs_left(tmp_path) == []


def test_copies_are_reused_by_later_steps(tmp_path):
    # a copies its output back (set by its own override), b reads it as input and
    # copies its inputs: b sees the copy a made, nothing is copied again
    write_yaml(tmp_path, """\
        steps: [a, b]
        m: TMP/mid.txt
        o: TMP/out.txt
        a_step:
          override:
            execute_copy_outputs: True
          output: [m]
          script: echo mid > '{m}'
        b_step:
          override:
            execute_copy_inputs: True
          input: [m]
          output: [o]
          script: |
            echo '{m}' > '{o}'
            echo '{tmp_dir}' >> '{o}'
        """)
    r = arubaito(tmp_path, "--verbose", "c")
    assert r.returncode == 0
    assert (tmp_path / "mid.txt").read_text() == "mid\n"
    m, tmp_dir = (tmp_path / "out.txt").read_text().splitlines()
    assert m == f"{tmp_dir}/m/mid.txt"
    assert f"    copying {tmp_path}/mid.txt\n" not in r.stdout
    assert tmp_dirs_left(tmp_path) == []


def test_tmp_dir_is_removed_after_failure(tmp_path):
    write_yaml(tmp_path, """\
        steps: [s]
        o: TMP/out.txt
        s_step:
          output: [o]
          script: |
            touch '{tmp_dir}/file'
            exit 1
        """)
    r = arubaito(tmp_path, "c")
    assert r.returncode == 1
    assert tmp_dirs_left(tmp_path) == []


@pytest.mark.parametrize("step, message", [
    ("s_step:\n  output: [o]\n", "ERROR: configuration file ./c.yaml: step 's' has no 'script'\n"),
    ("s_step:\n  output: [x]\n  script: echo\n", "ERROR: step 's' failed: variable 'x' is not defined\n"),
])
def test_which_errors_name_the_step(tmp_path, step, message):
    write_yaml(tmp_path, "steps: [s]\no: TMP/out.txt\n" + step)
    r = arubaito(tmp_path, "c")
    assert r.returncode == 1
    assert message in r.stdout


def test_keep_copies_back_outputs_of_failed_step(tmp_path):
    write_yaml(tmp_path, """\
        steps: [s]
        o: TMP/out.txt
        execute_copy_outputs: True
        s_step:
          output: [o]
          script: |
            echo partial > '{o}'
            exit 1
        """)
    r = arubaito(tmp_path, "--keep", "c")
    assert r.returncode == 1
    assert (tmp_path / "out.txt").read_text() == "partial\n"


def test_dry_run_runs_nothing(tmp_path):
    write_yaml(tmp_path, """\
        steps: [s]
        o: TMP/out.txt
        s_step:
          output: [o]
          script: touch TMP/marker '{o}'
        """)
    r = arubaito(tmp_path, "--dry", "c")
    assert r.returncode == 0
    assert "*** S\n" in r.stdout
    assert sorted(p.name for p in tmp_path.iterdir() if p.name != "tmp") == ["c.yaml"]
    assert tmp_dirs_left(tmp_path) == []


def test_step_with_existing_outputs_is_skipped(tmp_path):
    (tmp_path / "out.txt").write_text("old\n")
    write_yaml(tmp_path, """\
        steps: [s]
        o: TMP/out.txt
        s_step:
          output: [o]
          script: touch TMP/marker '{o}'
        """)
    r = arubaito(tmp_path, "c")
    assert r.returncode == 0
    assert "*** S\n" in r.stdout
    assert "all outputs already exists, skipping step..." in r.stdout
    assert not (tmp_path / "marker").exists()


def test_failed_job_does_not_stop_other_jobs(tmp_path):
    write_yaml(tmp_path, """\
        steps: [s]
        o: 'TMP/{sample}.txt'
        s_step:
          output: [o]
          script: test '{sample}' != A && touch '{o}'
        targets:
          t:
            - sample: A
            - sample: B
        """)
    r = arubaito(tmp_path, "c", "t")
    assert r.returncode == 1
    assert "JOB FAILED: step 's' failed: script exited with status 1\n" in r.stdout
    assert (tmp_path / "B.txt").exists()


def test_failure_without_targets(tmp_path):
    write_yaml(tmp_path, """\
        steps: [s]
        o: TMP/out.txt
        s_step:
          output: [o]
          script: exit 1
        """)
    r = arubaito(tmp_path, "c")
    assert r.returncode == 1
    assert "ERROR: step 's' failed: script exited with status 1\n" in r.stdout
    assert "JOB FAILED" not in r.stdout


@pytest.mark.parametrize("quiet", [True, False])
def test_log_contents(tmp_path, quiet):
    write_yaml(tmp_path, """\
        steps: [s]
        o: TMP/out.txt
        log_file: 'TMP/{step}.log'
        s_step:
          output: [o]
          script: |
            echo hello
            touch '{o}'
        """)
    r = arubaito(tmp_path, "--quiet" if quiet else "--no-quiet", "c")
    assert r.returncode == 0
    log = (tmp_path / "s.log").read_text()
    assert log.startswith("*** S\n")
    assert f"    log: {tmp_path}/s.log\n" in log
    assert "hello\n" in log
    assert ("hello\n" in r.stdout) == (not quiet)


# The variables arubaito interprets itself are checked before anything runs

VALID_STEP = "s_step:\n  output: [o]\n  script: touch '{o}'\n"

@pytest.mark.parametrize("config, args, message", [
    ("steps: s\n" + VALID_STEP, [],
     "configuration file ./c.yaml: 'steps' must be a list of strings, but is 's'"),
    ("steps: [s]\ns_step:\n  output: [o]\n  inptu: [o]\n  script: touch '{o}'\n", [],
     "configuration file ./c.yaml: step 's' has unknown key 'inptu'"),
    ("steps: [s]\n" + VALID_STEP, ["steps=s"],
     "command line: 'steps' must be a list of strings, but is 's'"),
    ("steps: [s]\n" + VALID_STEP + "targets:\n  t:\n    - s_step:\n        input: o\n        script: echo\n", ["t"],
     "target 't': step 's': 'input' must be a list of strings, but is 'o'"),
    ("steps: [s]\n" + VALID_STEP + "targets:\n  t:\n    - A\n", ["t"],
     "in target 't', jobs must be mappings, but found 'A'"),
])
def test_schema_errors(tmp_path, config, args, message):
    write_yaml(tmp_path, "o: TMP/out.txt\n" + config)
    r = arubaito(tmp_path, "c", *args)
    assert r.returncode == 1
    assert f"ERROR: {message}\n" in r.stdout
    assert not (tmp_path / "out.txt").exists()



# A file used by m, where c uses b uses m, is searched in c's directory first,
# then b's, then m's, so c can override it; the current directory is not searched

def test_use_searches_directories_of_using_files(tmp_path):
    top, sub, cwd = tmp_path / "top", tmp_path / "top" / "sub", tmp_path / "cwd"
    sub.mkdir(parents=True)
    cwd.mkdir()
    write_config(top, "echo '{x}' > '{o}'", "use: sub/b")
    (sub / "b.yaml").write_text("use: m\n")
    (sub / "m.yaml").write_text("use: d\n")
    (sub / "d.yaml").write_text("x: sub\n")
    (cwd / "m.yaml").write_text("x: cwd\n")
    r = run_arubaito("../top/c", env=None, cwd=cwd)
    assert r.returncode == 0
    assert (top / "out.txt.gz").read_text() == "sub\n"
    # A d next to c overrides the one next to m
    (top / "out.txt.gz").unlink()
    (top / "d.yaml").write_text("x: top\n")
    r = run_arubaito("../top/c", env=None, cwd=cwd)
    assert r.returncode == 0
    assert (top / "out.txt.gz").read_text() == "top\n"


# Files given with --use win over the configuration file, and later ones win over
# earlier ones; they are searched in the current directory, then like files the
# configuration file uses

@pytest.mark.parametrize("args, expected", [
    ([], "c c c"),
    (["--use", "a"], "a a c"),
    (["--use", "a,b"], "b a b"),
    (["--use", "a", "--use", "b"], "b a b"),
    (["--use", "b,a"], "a a b"),
    (["--use", "d"], "cwd c c"),
])
def test_cmdline_use(tmp_path, args, expected):
    top, cwd = tmp_path / "top", tmp_path / "cwd"
    top.mkdir()
    cwd.mkdir()
    write_config(top, "echo '{x} {y} {z}' > '{o}'", "x: c", "y: c", "z: c")
    (top / "a.yaml").write_text("x: a\ny: a\n")
    (top / "b.yaml").write_text("x: b\nz: b\n")
    (top / "d.yaml").write_text("x: top\n")
    (cwd / "d.yaml").write_text("x: cwd\n")
    r = run_arubaito(*args, "../top/c", env=None, cwd=cwd)
    assert r.returncode == 0, r.stdout
    assert (top / "out.txt.gz").read_text() == f"{expected}\n"
