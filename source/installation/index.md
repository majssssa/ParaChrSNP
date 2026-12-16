# Installation

ParaChrSNP is distributed as a Snakemake workflow and is designed to run with
Singularity or Apptainer. The container is the recommended installation method
because it keeps GATK, minibwa, samblaster, SAMtools, PLINK, R, and the other
workflow dependencies in one reproducible environment.

## Requirements

Before installing ParaChrSNP, prepare:

- A 64-bit Linux system.
- Git for downloading the workflow source code.
- Singularity or Apptainer for running the container.
- Enough storage for FASTQ, BAM, GVCF, VCF, and temporary files.
- A reference genome in FASTA format.
- Paired-end short reads in compressed FASTQ format or sorted, deduplicated BAMs.

For [DeepVariant](../usage/deepvariant.md) keep the main ParaChrSNP image
(tag `0.1.2`), install GLnexus and download the separate DeepVariant CPU image.
GATK-only projects do not need the second image.

The required CPU count, memory, and storage depend on genome size, sequencing
depth, sample number, and the selected joint-calling method. Large cohorts
should use a fast temporary directory with sufficient free space.

## Download the workflow

Clone the source repository and enter its root directory.

```bash
git clone https://github.com/majssssa/ParaChrSNP.git
cd ParaChrSNP
```

- `git clone`: downloads the complete ParaChrSNP repository.
- `cd ParaChrSNP`: enters the workflow root containing `Snakefile` and
  `config.yaml`.

## Download the container

Choose either download source. Both commands save the image as
`ParaChrSNP.sif`, which is the filename used in the example configuration.

### Option 1: Project website

For users in mainland China, we recommend downloading the image directly from
the ParaChrSNP website with the command below.

```bash
apptainer pull ParaChrSNP.sif https://www.majunpeng.com/ParaChrSNP/ParaChrSNP.sif

# ParaChrSNP.sif: local output filename.
# HTTPS URL: direct link to the SIF on the project website.
```

### Option 2: GitHub Container Registry

Pull the public SIF from GHCR. No GitHub login is required.

```bash
apptainer pull ParaChrSNP.sif oras://ghcr.io/majssssa/parachrsnp:0.1.2

# ParaChrSNP.sif: local output filename.
# oras://: pulls the native SIF from the container registry.
# 0.1.2: the image tag.
```

With Singularity, use `singularity pull`. The GHCR option requires a version
that supports `oras://`.

## Configure the container path

Set the container image in `config.yaml`.

```yaml
container:
    image: "ParaChrSNP.sif"
```

An absolute path can be used when the image is stored outside the project.

```yaml
container:
    image: "/data/containers/ParaChrSNP.sif"
```

## Optional sandbox conversion

For workflows with many short jobs, converting the image to a sandbox can
reduce repeated image-mount overhead.

```bash
singularity build \
    --sandbox ParaChrSNP_sandbox \
    ParaChrSNP.sif
```

- `build`: creates a new container from an existing image.
- `--sandbox`: requests an extracted directory rather than another SIF file.
- `ParaChrSNP_sandbox`: output sandbox directory.
- `ParaChrSNP.sif`: source image.

After conversion, update the configuration.

```yaml
container:
    image: "ParaChrSNP_sandbox"
```

## Verify the installation

Check the main programs inside the image.

```bash
apptainer exec ParaChrSNP.sif minibwa version
apptainer exec ParaChrSNP.sif samblaster --help
apptainer exec ParaChrSNP.sif samtools --version
apptainer exec ParaChrSNP.sif gatk --version
```

The current optimized container is expected to provide minibwa `0.6-r416`,
samblaster `0.1.26`, and SAMtools `1.21`.

## Install GLnexus support

GLnexus is optional and is intentionally not bundled in the main container.
When `params.joint_calling.method` is set to `glnexus`, place an executable
named `glnexus_cli` at:

```text
scripts/glnexus_cli
```

Download the GLnexus v1.4.1 executable to that location.

```bash
wget -O scripts/glnexus_cli https://github.com/dnanexus-rnd/GLnexus/releases/download/v1.4.1/glnexus_cli

# wget: Download the executable from the GLnexus GitHub release.
# -O scripts/glnexus_cli: Save it at the path expected by the workflow.
# URL: The official GLnexus v1.4.1 release asset for glnexus_cli.
```

Grant execution permission and check that the downloaded program starts.

```bash
chmod +x scripts/glnexus_cli
scripts/glnexus_cli --help

# chmod +x: Make the downloaded file executable.
# scripts/glnexus_cli: The executable path configured for GLnexus joint calling.
# --help: Display the GLnexus command-line help to verify that it starts.
```

The executable is deliberately ignored by Git because the distributed binary
is too large for normal GitHub storage.

## Conda-based development environment

The container is recommended for routine analysis. Developers who need to
inspect or test individual rules can create the supplied Conda environment.

```bash
conda env create -f environment.yaml
conda activate parachrsnp
```

This environment does not replace the container path configured for Snakemake
unless the workflow is run without `--use-singularity`.
