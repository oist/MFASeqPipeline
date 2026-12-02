# arubaito

`arubaito` is the small workflow engine that runs the MFASeqPipeline pipelines.
It is a single Python script, `arubaito.py`, configured by YAML files. Installing
MFASeqPipeline with pip (see the [README](../README.md#installation)) provides it
as the command `arubaito`. Without installing, run `arubaito.py` from a checkout
of the repository instead; everything described here works the same way.

arubaito executes **jobs**. A job is a sequence of **steps**: map the reads,
compute statistics, compute abundances, and so on. Each job has its own set of
**variables**, e.g. the sample it processes. Jobs are grouped into
**targets**, and you run a workflow by naming the targets to execute:

```bash
arubaito myproject stationary exponential
```

This loads `myproject.yaml`, then runs all jobs of target `stationary`, then all
jobs of target `exponential`.

## Steps

A step is a shell script with placeholders. Before the script runs, arubaito
substitutes the job's variables into it: `{sample}` becomes the sample name,
`{bam_file}` the path of the BAM file, and so on. Substitution is **recursive**:
if the value of a variable contains `{...}` placeholders itself, those are
substituted too, until none are left.

A step named `map` is defined by the key `map_step`:

```yaml
map_step:
  input:  [ read1_file, read2_file, genome_index_dir ]
  output: [ bam_file, bam_index_file ]
  override:
    step_memory_gb: 48
  script: |
    bwa mem -t {step_cores} "{genome_index_prefix}" "{read1_file}" "{read2_file}" \
      | samtools sort -o "{bam_file}" -
    samtools index "{bam_file}" "{bam_index_file}"
```

* `input` and `output` list **variable names**, not file names. Each of them names a
  variable holding a file path.
* `override` (optional) sets variables for this step only.
* `script` is the shell script (bash by default).

A step definition may contain only these four keys, and needs a `script`.
`input` and `output` must be lists, `override` a mapping. arubaito checks this,
and that `steps` is a list of step names, when it loads the configuration and
the targets, so a mistake is reported before anything runs. Other variables may
have any value; only those that arubaito uses as a string (file names, `shell`,
`execute_cmd`, `tmp_dir`, `log_file`) must be strings.

A step is **skipped if all its outputs already exist**. To redo a step, delete its
outputs. There is no check whether inputs are newer than outputs. Steps that have
no outputs at all are therefore always skipped. If a step finishes without
creating all its outputs, the job fails. An output variable whose value is empty
(`''`) is ignored, which is how optional outputs are switched off.

While a step runs, its outputs have a temporary name in the same directory:
`{bam_file}` in the script stands for `.../.in-progress.S.bam` instead of
`.../S.bam`. When the step succeeds, arubaito renames the outputs to their real
names. When it fails, it deletes them (with `--keep`, it leaves them under the
temporary name for inspection). So a failed step never leaves an output that
looks finished, and the next run runs it again. Scripts must therefore always
use the output variables, never build output paths themselves. Files a tool
writes next to an output (named after the temporary name) are not renamed.

The variable `steps` lists the steps a job runs, in that order. Like any other
variable, it can be set globally, per target or per job, or on the command line
with `--steps map,mapstats`. Steps run in exactly the listed order; arubaito does
not work out dependencies between steps.

## Variables

Variables are the top-level keys of the configuration (other than the step
definitions, `targets` and `use`). Most values are strings that may contain
placeholders:

```yaml
project_dir: '{base_dir}/{project}'
out_dir: '{project_dir}/results'
bam_file: '{out_dir}/{sample}.bam'
```

### Expansion rules

* `{name}` is replaced by the value of variable `name`, and the result is expanded
  again, until nothing changes. Above, `{bam_file}` becomes
  `/data/myproject/results/exp1.bam`.
* `{{` and `}}` stand for literal `{` and `}`. This is needed for shell syntax in
  scripts, e.g. `"${{files[@]}}"` or `awk '{{ print $2 }}'`. A single `{` or `}`,
  or `{}` as in `find -exec ... {} \;`, is an error, reported with the text it
  occurs in.
* Expansion happens **when a step runs**, using the variables of that job and step.
  So a global setting like `bam_file` may refer to `{sample}`, which only targets
  define.
* Referring to an undefined variable is an error, and so is a circular
  definition (`a: '{b}'`, `b: '{a}'`).
* arubaito only substitutes text. Shell syntax in values, like
  `$(awk ...)` or `$[1 + 2]`, is evaluated by bash when the script runs.
* Numbers and booleans are inserted as text (`True`, `4`). The variables named
  in a step's `input` and `output`, and `shell`, `execute_cmd`, `tmp_dir` and
  `log_file`, must themselves be strings.

### Where variables come from

When several places define the same variable, the first one in this list wins:

1. the step's `override`
2. `KEY=VALUE` settings on the command line, and `--steps`
3. the job's own variables
4. the `override` of the target groups enclosing the job, innermost first
5. the files given with `--use` on the command line
6. the configuration file and the files it `use`s

A step's `override` takes precedence even over the command line. For example,
the `mapstats` step always uses one core, whatever `cores` is set to.

There is one exception: **input and output paths** are expanded *without* the
step's `override`. Files are how steps pass data to each other, so the file one
step writes must have exactly the name the next step reads, whatever settings
either step overrides.

### Configuration files and `use`

A configuration can include other files with `use`:

```yaml
use:
  - refseq_pipeline
  - mfa_pipeline
```

* A used file is looked up in the directory of the file that uses it, then in
  the directory `pipelines/` next to `arubaito.py`, which contains all
  pipelines. When MFASeqPipeline is installed with pip, that is inside the
  installed package. The current directory is not searched.
* If `a.yaml` uses `b`, which uses `c`, then a file used by `c` is looked up in
  `a.yaml`'s directory first, then `b.yaml`'s, then `c.yaml`'s, and finally in
  `pipelines/`. So placing e.g. a modified copy of `refseq_pipeline.yaml` next
  to your project file replaces it for the pipelines your project uses.
* The configuration named on the command line is a path relative to the
  current directory (`.yaml` may be omitted), or else a file in `pipelines/`.
* The including file wins over the files it uses, and **earlier entries in the
  list win over later ones**. Above, `refseq_pipeline`'s `genome_file` replaces
  `mfa_pipeline`'s.
* Merging happens at the top level only: redefining `map_step` replaces the
  whole step, and redefining `targets` replaces all targets.
* A file may be used several times, e.g. by two files that are both used, but a
  file must not use itself, directly or indirectly. An empty file is an empty
  configuration.
* For each loaded file `<name>.yaml`, the variable `_<name>_dir` holds the directory
  that contains it, e.g. `_mfa_pipeline_dir`.

Files can also be used from the command line, with `--use a,b` or, equivalently,
`--use a --use b`. They are looked up in the current directory first, then as if
the configuration file used them. They **win over the configuration file** (and
over everything it uses), and later ones win over earlier ones: `b` wins over
`a`. This is how settings are switched without editing the project
file, e.g. `--use local` or `--use slurm` (see [The executor](#the-executor)).

## Targets

Targets are defined under the top-level key `targets`. In the simplest case a
target is a list of jobs, and each job is a set of variables:

```yaml
targets:
  stationary:
    - sample: stat1
    - sample: stat2
```

### Nesting and overrides

A target can also be a **group** (a dictionary) that contains:

* `override`: variables shared by all jobs in the group;
* `targets`: the group's own list of jobs;
* any other key: a named sub-target, which can again be a list or a group.

```yaml
targets:
  experiment:
    override:                       # applies to all jobs below
      steps: [ map, mapstats, mappability, abundance, velogp ]
      windowsize: 5k
    stationary:
      - sample: stat1
      - sample: stat2
    exponential:
      override:                     # applies to exp1 and exp2 only
        windowsize: 10k
      targets:
        - { sample: exp1, reference: stat1 }
        - { sample: exp2, reference: stat2, windowsize: 20k }
```

* Every named group, at any depth, is a target of its own containing all jobs
  below it. Here `experiment` has four jobs, `stationary` two and `exponential` two.
  Target names are global: a name used in two places refers to the jobs of both.
* Variables are looked up from the inside out: the job first, then the innermost
  group's `override`, then the next group out. So `exp2` uses `windowsize: 20k`,
  `exp1` uses `10k`, and `stat1` and `stat2` use `5k`.
* The entries of a plain list are always jobs. To nest groups, use a dictionary
  with named sub-targets, as above.

### Running targets

* Targets named on the command line run **one after another**, in the order given.
  Put targets that others depend on first, e.g. the reference samples before the
  samples that use them.
* If any of them is not defined, arubaito reports it and runs nothing.
* Jobs **within** a target are independent and can run in parallel:
  `--jobs 4` runs up to four at a time.
* `all` stands for all top-level targets.
* `KEY=VALUE` arguments after the targets override variables for this run:
  `arubaito myproject exponential windowsize=20k`.
* Options must come before the configuration name or at the very end of the
  command line. `--list-targets` shows all targets and their jobs. `--dry` shows
  what would run without running it.
* When a job fails, arubaito reports the step that failed and its log file, e.g.
  `JOB FAILED: step 'map' failed: script exited with status 1 (log: ...)`, and
  continues with the other jobs. The exit status of arubaito is then 1.
* Ctrl-C stops a run: arubaito starts no further jobs or steps, waits for the
  running steps to end, and exits with status 130. The running steps receive the
  Ctrl-C themselves. `srun` only cancels a job on a second Ctrl-C within one
  second; a single one just reports the state of its tasks.

## HPC clusters

### The executor

arubaito never runs a step's script directly. It writes the expanded script to a
file and runs the command in the variable **`execute_cmd`**, with `{script_file}`
replaced by that file's path. To run steps locally:

```yaml
execute_cmd: '{script_file}'
```

To submit each step to a Slurm cluster (the default in `mfa_pipeline`):

```yaml
execute_cmd: srun -p '{step_partition}' --job-name='{target_label}.{step}{log_label}' --mem={step_memory_gb}G --time={step_time} -c {step_cores} {script_file}
```

The files `local.yaml` and `slurm.yaml` in `pipelines/` contain these two
setups, together with the matching copy settings (see below). Select one with
`--use local` or `--use slurm`; it then wins over the settings in the project
file and the pipeline. `mfa_pipeline` uses `slurm`, so without `--use`, steps
are submitted to Slurm. To run locally by default, list `local` in the project
file's `use`, **before** the pipeline, since earlier entries win:

```yaml
use:
  - local
  - mfa_pipeline
```

* The command must **wait** until the step has finished and return its exit
  status, as `srun` does. arubaito then checks the outputs and starts the next
  step.
* `execute_cmd` is expanded like a script, so it can use per-step variables. In
  the pipelines, `step_partition`, `step_cores`, `step_memory_gb` and `step_time`
  exist for this purpose. Steps set them in their `override`; for example, `map`
  asks for more memory.
* Use `--jobs N` to have up to N cluster jobs running at once.
* The step's output (stdout and stderr) is written to the file in `log_file`, by
  default `{out_dir}/{target_label}.{step}{log_label}.log`. `log_label` is empty
  except for steps whose results depend on a setting, e.g. `abundance` sets it
  to `.w{windowsize}bp`.
* The software the steps need, e.g. the conda environment, must be available on
  the compute nodes. `srun` passes the current environment on by default.

### Resources

The resources requested with `srun` are set by these settings of `mfa_pipeline`,
which also apply to the pipelines used together with it:

| Setting | Default | Requests |
|---|---|---|
| `partition_default` | `compute` | the partition (`-p`) |
| `cores` | `32` | the cores per step (`-c`) |
| `memory_default_gb` | `16` | the memory per step in GB (`--mem`) |
| `time_default` | `1-0` (one day) | the time limit (`--time`) |
| `memory_map_gb`, `memory_sort_gb` | `32`, `16` | the memory for mapping with `bwa mem` and sorting with `samtools sort` |

Steps can override these defaults, e.g. if they are single-threaded anyway. All
steps use `partition_default` and `time_default`, and request these cores and
memory:

| Step | Cores | Memory (GB) |
|---|---|---|
| `map` | `cores` | `memory_map_gb` + `memory_sort_gb` |
| `mappability` | `cores` | `memory_map_gb` |
| `mapstats`, `abundance` | 1 | `memory_default_gb` |
| `velogp`, `velomix` | 4 | `memory_default_gb` |
| `sra`, `fastq` (sra pipelines) | 1 (`fastq` in `sra_pipeline2`: 2) | `memory_default_gb` |
| `genome_download*` (refseq_pipeline) | 1 | 1 |
| all other steps | `cores` | `memory_default_gb` |

To adapt them to a cluster, set these settings in the project file, for a target,
or on the command line, e.g. `cores: 8` or `partition_default: short`.

### Temporary storage and copying

Each job gets its own temporary directory, created with the value of `tmp_dir`
as a name prefix and deleted when the job ends (`/tmp/x-` creates
`/tmp/x-<random>`, and `x-` creates `x-<random>` in the current directory). The script files are placed
there, so **`tmp_dir` must be on storage that the compute nodes can access**.

On some clusters, the storage holding the input data or the results is not
available on the compute nodes, or only read-only. Two settings let steps work
on copies in `tmp_dir` instead:

* `execute_copy_outputs: True`: steps write their outputs into `tmp_dir`, and
  arubaito copies them to their final location after the step. Use this when
  results storage is read-only on compute nodes. It is the default in
  `mfa_pipeline`.
* `execute_copy_inputs: True`: arubaito copies each step's inputs into `tmp_dir`
  before running it. Use this when the input data is not visible on the compute
  nodes at all.

With copying enabled, a placeholder like `{bam_file}` in a script refers to the
copy in `tmp_dir`, not to the final location, and outputs are copied instead of
renamed. Scripts must therefore always use
the variables, never build file paths themselves. Later steps of the same job
reuse copies that already exist.

For local runs, set `execute_copy_outputs: False`, which saves the copying.
`local.yaml` does this (see [The executor](#the-executor)).

Besides `slurm`, which copies only outputs, `pipelines/` contains two variants
of it that differ only in what they copy:

| File | Copies | For clusters whose compute nodes |
|---|---|---|
| `slurm` | outputs | can read the input data but not write the results |
| `slurm_nocopy` | nothing | can read the input data and write the results |
| `slurm_copyio` | inputs and outputs | can access neither the input data nor the results |

Select one with e.g. `--use slurm_nocopy`.
