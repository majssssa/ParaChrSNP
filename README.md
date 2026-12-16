# ParaChrSNP

Current release **v0.2.0** adds [DeepVariant + GLnexus](source/usage/deepvariant.md)
for paired FASTQ or deduplicated BAM input. [中文教程](source_zh/usage/deepvariant.md)

[![Documentation Status](https://readthedocs.org/projects/parachrsnp/badge/?version=latest)](https://parachrsnp.readthedocs.io/en/latest/)
[![Snakemake](https://img.shields.io/badge/workflow-Snakemake-039475)](https://snakemake.github.io/)
[![Container](https://img.shields.io/badge/container-Singularity%20%7C%20Apptainer-1f6b75)](https://apptainer.org/)

ParaChrSNP is a containerized Snakemake workflow for chromosome-wise SNP and
INDEL discovery from paired-end resequencing data. It connects read quality
control, alignment, duplicate removal, GATK or DeepVariant calling, cohort joint
calling, filtering, format conversion, annotation, and optional
population-genomic analyses in a reproducible workflow.

> Installation, container download, complete configuration, quick-start
> examples, command usage, Web interface instructions, output interpretation,
> changelog, and troubleshooting are maintained in the
> **[ParaChrSNP Read the Docs documentation](https://parachrsnp.readthedocs.io/en/latest/)**.
> A **[Chinese documentation site (中文文档)](https://parachrsnp.readthedocs.io/zh-cn/latest/)**
> is also available.

## Workflow overview

<p align="center">
  <img src="figures/Parachrsnp.png" alt="ParaChrSNP workflow" width="1000">
</p>

ParaChrSNP divides variant discovery into independent sample-by-chromosome
jobs. These jobs can run concurrently and are subsequently integrated into a
cohort VCF. This design reduces the wall-clock time of large resequencing
projects while retaining per-chromosome intermediate results for inspection
and rerunning.

The workflow supports three alignment backends (`minibwa`, `bwa-mem2`, and
legacy `bwa`) and three joint-calling modes (GATK GenomicsDB,
`CombineGVCFs`, and GLnexus). Mapping output passes through samblaster and
SAMtools to produce sorted, duplicate-removed BAM files without storing a
large intermediate SAM file.

## Choosing a caller

The default is GATK HaplotypeCaller. For DeepVariant, prepare the separate
DeepVariant CPU image and `scripts/glnexus_cli`, then set
`params.variant_caller` to `deepvariant` in `config.test.yaml`. Keep
`params.joint_calling.method` set to `glnexus`. The WGS and WES models select
their matching GLnexus presets. See the [step-by-step guide](source/usage/deepvariant.md)
for installation, input requirements and result checks.

## Main features

- Per-sample, per-chromosome parallel GATK HaplotypeCaller or DeepVariant execution.
- GenomicsDB, GLnexus, and legacy CombineGVCFs joint-calling modes.
- Containerized execution with Singularity or Apptainer.
- Configurable GATK hard filtering for SNPs and INDELs.
- Independent downstream analysis from an existing cohort VCF.
- Missingness assessment and PLINK/HapMap format conversion.
- Optional Beagle imputation and SnpEff functional annotation.
- Optional CNVnator read-depth CNV detection.
- Optional Pi, SNP-density, PCA, VCF2Dis, ADMIXTURE, and PopLDdecay analyses.
- Integrated precheck, summary tables, publication-oriented figures, and HTML
  reporting.
- Server-side Web interface for configuration, submission, monitoring, and
  report access.

## Performance

The following GATK workflow wall-clock times were recorded using 64 CPU cores and 512 GB
RAM. Runtime is reported in minutes.

| Species | Genome size | 10× | 30× | 50× | 100× |
| --- | ---: | ---: | ---: | ---: | ---: |
| Arabidopsis | 0.12 Gb | 2.72 | 8.56 | 13.98 | 25.75 |
| Watermelon | 0.37 Gb | 8.16 | 22.75 | 39.71 | 82.64 |
| Soybean | 0.98 Gb | 24.82 | 74.26 | 128.81 | 251.53 |
| Tea | 2.96 Gb | 71.64 | 201.31 | 394.05 | 746.34 |

Actual runtime depends on sample number, read length, storage performance,
selected joint-calling method, enabled optional modules, and available CPU and
memory resources.

## Changelog

### v0.2.0

- Added DeepVariant WGS and WES with chromosome-wise GLnexus joint calling.
- Added caller selection to the web interface and caller details to run reports.
- Added indexed output verification and English and Chinese tutorials.

### v0.1.2

- Fixed SnpEff annotation when the host's `JAVA_HOME` points to Java 11.

### v0.1.1

- Added an independent VCF-only downstream workflow and configuration.
- Improved input validation and preserved full sample names in distance trees.
- Added English and Chinese downstream analysis tutorials.

[Full changelog](https://parachrsnp.readthedocs.io/en/latest/changelog/index.html)

## Documentation

- [English documentation](https://parachrsnp.readthedocs.io/en/latest/)
- [中文文档](https://parachrsnp.readthedocs.io/zh-cn/latest/)
- [Installation and software download](https://parachrsnp.readthedocs.io/en/latest/installation/index.html)
- [Quick start](https://parachrsnp.readthedocs.io/en/latest/quick_start/index.html)
- [Usage and complete configuration](https://parachrsnp.readthedocs.io/en/latest/usage/index.html)
- [Optional analysis modules](https://parachrsnp.readthedocs.io/en/latest/usage/optional_modules.html)
- [Web interface](https://parachrsnp.readthedocs.io/en/latest/web_interface/index.html)
- [FAQ and troubleshooting](https://parachrsnp.readthedocs.io/en/latest/faq/index.html)
- [Changelog](https://parachrsnp.readthedocs.io/en/latest/changelog/index.html)

The source repository is hosted at
[github.com/majssssa/ParaChrSNP](https://github.com/majssssa/ParaChrSNP).
Please follow the installation documentation for the current source,
container, dependencies, and example dataset instead of relying on copied or
outdated commands.

## Contact

**Author:** Junpeng Ma<br>
**Email:** 1527552938@qq.com<br>
**WeChat:** mjp59876
