"""Tests of the engine itself (arubaito.py), with small hand-written configurations
instead of the pipelines."""
import textwrap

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
