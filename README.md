# MFASeqPipeline

[![Tests](https://github.com/oist/MFASeqPipeline/actions/workflows/tests.yml/badge.svg)](https://github.com/oist/MFASeqPipeline/actions/workflows/tests.yml)

## Overview

`MFASeqPipeline` is a simple but flexible pipeline for analysing *marker
frequency analysis* (MFA-seq) data. Its first stage maps sequencing reads and
produces a table of position-wise DNA abundances, comparing replicating
(exponentially growing) samples with non-replicating (e.g. stationary)
references. From these abundances, it then infers replication dynamics, in
particular the speed of replication forks over time with
[VeloGP](https://github.com/oist/VeloGP). The main features are

  - Non-parametric, Gaussian-process based estimation of fork velocity
  - Automatic detection and exclusion of genomic regions that cannot be mapped
    reliably
  - Works for arbitrary organisms, as long as a reference genome is available
  - Runs locally or on an HPC cluster (Slurm by default)
  - Companion pipelines to download data from SRA and genomes from NCBI, and to
    count RNA-seq reads per gene

The pipelines are built on **arubaito**, a simple workflow engine contained in
the script `arubaito.py` and installed as the command `arubaito`. Pipelines are
YAML files that define processing steps as shell scripts, and a project is a
small YAML file that names the samples and the steps to run for each. See [docs/arubaito.md](docs/arubaito.md).

## Installation

MFASeqPipeline is installed with pip into a conda environment, which provides
the external tools the pipelines use (bwa, samtools, sra-tools, Subread,
PyTorch, …). First download the environment file and create and
activate the environment (to also run the optional `fastqc` and `abundance_plot`
steps, which need FastQC and gnuplot, or the outdated `velocity_oscillation`
step, which needs R, use `env-full.yaml` instead of `env.yaml`):

```bash
curl -O https://raw.githubusercontent.com/oist/MFASeqPipeline/latest-release/env.yaml
```

```bash
conda env create -f env.yaml
```

```bash
conda activate mfa_pipeline
```

The environment contains the CPU build of PyTorch that uses OpenBLAS, also on
machines with a GPU: VeloGP does not use the GPU, the CUDA build is several GB
larger, and the build that uses Intel MKL is about 140 MB larger. Installed
into another environment, MFASeqPipeline works with whichever PyTorch build
that environment has.

Then install MFASeqPipeline into it:

```bash
pip install git+https://github.com/oist/MFASeqPipeline.git@latest-release
```

This installs the command `arubaito` together with all pipelines. The tag
`latest-release` always points to the most recent release; to install the
development version instead, replace `latest-release` with `master` in this
command and in the URL of `env.yaml` above. The pipelines
are found inside the installed package, so project files can live in any
directory. Run `arubaito` from the directory that contains your project file.

The helper scripts the pipelines run can also be used on their own, as the
commands `mfaseq_mappability`, `mfaseq_mapstats` and `mfaseq_abundance`, and
the bundled VeloGP as `mfaseq_velogp` and `mfaseq_velomix`. Each command lists
its options with `--help`.

### Alternative: running from a clone without installing

Instead of installing with pip, you can also check out the repository, create
the environment from it, and run `arubaito.py` from the checkout directly. Clone
the repository together with its submodule VeloGP:

```bash
git clone --recurse-submodules --branch latest-release https://github.com/oist/MFASeqPipeline.git
```

Leave out `--branch latest-release` to get the development version.

```bash
conda env create -f MFASeqPipeline/env.yaml
```

```bash
conda activate mfa_pipeline
```

Then use `/path/to/MFASeqPipeline/arubaito.py` wherever this documentation uses
the `arubaito` command, for example:

```bash
/path/to/MFASeqPipeline/arubaito.py myproject genome stationary exponential
```

If you download an archive instead of cloning, use the asset
`MFASeqPipeline-<version>.tar.gz` of a
[release](https://github.com/oist/MFASeqPipeline/releases), which contains
VeloGP. The archives GitHub generates ("Download ZIP" and the "Source code"
links) do not; with those, download [VeloGP](https://github.com/oist/VeloGP)
as well and put it into `MFASeqPipeline/pipelines/steps/velogp`.

To get the `arubaito` command while still using the files in the checkout (e.g.
to modify the pipelines), install the checkout in editable mode:

```bash
pip install -e MFASeqPipeline
```

## Quick start

This example analyses two stationary-phase (non-replicating) samples, `stat1`
and `stat2`, and two exponentially growing samples, `exp1` and `exp2`. Each
growing sample is compared with one stationary sample. The reads are
paired-end, and everything runs on the local machine.

Arrange the input files like this:

```
/data/genome.fasta                       # reference genome (FASTA)
/data/genome.gff                         # genome annotation (GFF3)
/data/myproject/fastq/stat1_r1.fastq.gz  /data/myproject/fastq/stat1_r2.fastq.gz
/data/myproject/fastq/stat2_r1.fastq.gz  /data/myproject/fastq/stat2_r2.fastq.gz
/data/myproject/fastq/exp1_r1.fastq.gz   /data/myproject/fastq/exp1_r2.fastq.gz
/data/myproject/fastq/exp2_r1.fastq.gz   /data/myproject/fastq/exp2_r2.fastq.gz
```

Create the project file `myproject.yaml`:

```yaml
use:
  - local                       # run steps on this machine instead of with Slurm
  - mfa_pipeline
project: myproject
base_dir: /data                 # project directory is {base_dir}/{project}
cores: 4                        # cores per step
growthrates_file: ''            # no growth rate file, growthrate_perhour is set per target
targets:
  genome:
    - target_label: genome
      steps: [ genome_index ]
  stationary:
    override:
      steps: [ map, mapstats, mappability ]
    targets:
      - sample: stat1
      - sample: stat2
  exponential:
    override:
      steps: [ map, mapstats, mappability, abundance, velogp ]
    targets:
      - sample: exp1
        reference: stat1
        growthrate_perhour: 1.386   # exponential growth rate, in 1/hour
      - sample: exp2
        reference: stat2
        growthrate_perhour: 0.693
```

velogp needs each growing sample's growth rate, set here with
`growthrate_perhour`. With many samples, list them in a file instead, and drop
the `growthrates_file` line (see [docs/growthrates_format.md](docs/growthrates_format.md)).

velogp looks up the replication origins in `genome.gff`, by default all
features of type `origin_of_replication`. Set `origins` to select them by name
or feature type instead, e.g. `origins: oriC`. If the GFF file does not contain
the origins, list them in a BED file and set `origin_file` to it (see VeloGP's
[feature file format](https://github.com/oist/VeloGP/blob/master/docs/features_format.md)).

Run the three targets in order. The genome index comes first, and the stationary
samples come before the exponential samples that use them as references. `--jobs 2`
processes two samples at a time:

```bash
arubaito --jobs 2 myproject genome stationary exponential
```

Results are written to `/data/myproject/results/`. The main ones are:

| File | Content |
|---|---|
| `<sample>.bam` | Mapped reads |
| `<sample>.mappability.bed` | Regions that cannot be mapped reliably |
| `exp1.abd.w10kbp.gz` | Abundances in 10 kb windows, relative to `stat1` ([format](docs/abundance_format.md)) |
| `exp1.velogp.vt.gz`, `.vt.pdf` | Fork velocity over time, estimated by VeloGP |
| `<sample>.<step>.log` | Log of each step; `abundance` adds the window size, e.g. `exp1.abundance.w10kbp.log` |

Steps whose outputs already exist are skipped, so you can rerun the same command
after adding samples or fixing a failed step. To run on a Slurm cluster, remove
`local` from `use`, or keep it and run with `--use slurm`, which wins over the
project file (see [HPC clusters](docs/arubaito.md#hpc-clusters)).

## Documentation

* [docs/arubaito.md](docs/arubaito.md): how arubaito works: steps, variables,
  targets, and running on HPC clusters.
* [docs/summary.md](docs/summary.md): a compact technical reference of the engine.
* [Running on HPC clusters](docs/arubaito.md#hpc-clusters): submitting steps with
  Slurm, the resources they request (partition, cores, memory, time), and
  temporary storage.

### Pipelines

| Pipeline | Purpose |
|---|---|
| [mfa_pipeline](docs/mfa_pipeline.md) | MFA-seq analysis of paired-end data: mapping, mappability, abundances, VeloGP and VeloMix |
| [mfa_se_pipeline](docs/mfa_se_pipeline.md) | The same for single-end data |
| [sra_pipeline](docs/sra_pipeline.md), [sra_se_pipeline](docs/sra_se_pipeline.md) | Download paired-end / single-end runs from SRA (via `.sra` files), for use with `mfa_pipeline` / `mfa_se_pipeline` |
| [sra_pipeline2](docs/sra_pipeline2.md), [sra_se_pipeline2](docs/sra_se_pipeline2.md) | Download paired-end / single-end runs from SRA directly to FASTQ, several runs per sample |
| [refseq_pipeline](docs/refseq_pipeline.md) | Download a reference genome and annotation from NCBI |
| [rnaseq_pipeline](docs/rnaseq_pipeline.md) | Count RNA-seq fragments per gene, for use with `mfa_pipeline` |

The overlay `mfa_no_reference.yaml` adapts `mfa_pipeline` to samples without a
reference; see [abundance](docs/mfa_pipeline.md#abundance).

### File formats

* [Abundance file](docs/abundance_format.md): output of `abundance`
* [Mappability file](docs/mappability_format.md): output of `mappability`
* [Mapping statistics](docs/stats_format.md): output of `mapstats`
* [Growth rates](docs/growthrates_format.md): input for `velogp`
* [Velocity oscillation fit](docs/velocity_oscillation_format.md): output of the
  outdated `velocity_oscillation` step
