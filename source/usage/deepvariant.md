# DeepVariant and GLnexus

In v0.2.0, set `params.variant_caller` to `deepvariant` in a complete configuration. This is the **only configuration change** needed for the Arabidopsis example. Omitting the key keeps GATK HaplotypeCaller.

| Caller | Joint calling | Automatic GLnexus preset |
| --- | --- | --- |
| GATK HaplotypeCaller | GLnexus, GenomicsDB or CombineGVCFs | `gatk` |
| DeepVariant WGS | GLnexus | `DeepVariantWGS` |
| DeepVariant WES | GLnexus | `DeepVariantWES` |

Use WGS for short-read whole genomes or WES for exomes. Both models process the chromosomes listed in the configuration. Selecting WES does not apply a capture BED. [DeepVariant's model notes](https://github.com/google/deepvariant/tree/r1.10#deepvariant) describe the diploid assumption and the human training data. For other species, evaluate accuracy against an appropriate truth set or independent evidence. A successful Arabidopsis run verifies software integration only.

## 1. Prepare the images and input files

Follow [Installation](../installation/index.md) for Snakemake, Apptainer, the standard `ParaChrSNP.sif` and an executable `scripts/glnexus_cli` (tested with v1.4.1). Prepare the reference and example FASTQs as in [Quick start](../quick_start/index.md). Use separate project directories when comparing callers. They share the final paths in `result_vcfs/`, `logs/` and `reports/`.

Download the separate CPU image in the project root.

```bash
apptainer pull deepvariant_1.10.0.sif docker://google/deepvariant:1.10.0

# apptainer pull converts a container image to a local SIF.
# deepvariant_1.10.0.sif is the local filename used in the templates.
# docker://google/deepvariant:1.10.0 selects the official CPU image with bundled models.
```

Keep the main image for alignment, indexing, joint calling, selection and downstream tools. Only the version check and DeepVariant jobs use the second image. Ensure that external reference, BAM and GLnexus paths, including symlink targets, are visible inside the relevant containers. See [Usage](index.md) for bind arguments.

## 2. Configure the caller

Create a copy of the complete four-sample configuration with DeepVariant enabled.

```bash
sed 's/variant_caller: "gatk"/variant_caller: "deepvariant"/' config.test.yaml > config.dv.yaml

# sed changes the caller in the output from gatk to deepvariant.
# config.test.yaml is the complete Arabidopsis example.
# > config.dv.yaml saves the new configuration separately.
```

For your own data, edit these entries under the existing `params` key. Keep the rest of the configuration.

```yaml
params:
    variant_caller: "deepvariant"
    deepvariant:
        image: "deepvariant_1.10.0.sif"
        model_type: "WGS"
        threads: 4
    joint_calling:
        method: "glnexus"
        glnexus_executable: "scripts/glnexus_cli"
        glnexus_config: "auto"
        glnexus_threads: 16
```

- `image` selects the DeepVariant image. Each sample and chromosome requests `threads` cores. The rule sets `--num_shards` to the actual allocation. Lower the total core limit to run fewer jobs concurrently if memory is limited.
- Set `method` to `glnexus` or omit it for DeepVariant. The legacy `glnexus_config: gatk` also maps to the matching model preset in DeepVariant mode. An incompatible explicit DeepVariant preset stops the workflow. See the [official cohort example](https://github.com/google/deepvariant/blob/r1.10/docs/trio-merge-case-study.md).
- For BAM input, set top-level `Types: bam` and `bam_dir: input_bam`. Each `input_bam/{sample}.bam` must be deduplicated, coordinate-sorted and aligned to the same assembly. Read-group `SM` must match the sample key. The workflow creates links and indexes in `staged_bam/`.

## 3. Check inputs and run

Start the containers to check the DeepVariant version, GLnexus preset and inputs.

```bash
snakemake --snakefile Snakefile --configfile config.dv.yaml --cores 1 --use-singularity reports/precheck.done

# --snakefile Snakefile selects the main workflow.
# --configfile config.dv.yaml loads the complete configuration.
# --cores 1 allocates one core to the checks.
# --use-singularity activates the rule-specific images.
# reports/precheck.done requests only preflight checks and their dependencies.
```

Inspect `reports/deepvariant.version.txt`, `logs/precheck/precheck.log` and `reports/precheck.tsv`. If the version check fails, verify the image path and inspect `logs/deepvariant/version.log`. A dry-run with `-n` skips the actual container checks.

Run the full workflow after the checks pass.

```bash
snakemake --snakefile Snakefile --configfile config.dv.yaml --cores 32 --use-singularity --rerun-incomplete

# --snakefile Snakefile runs the main workflow with the selected caller.
# --configfile config.dv.yaml reuses the checked configuration.
# --cores 32 limits the total CPU cores scheduled by Snakemake.
# --use-singularity selects the appropriate container for each job.
# --rerun-incomplete retries jobs marked incomplete.
```

## 4. Verify results

| Path | Contents |
| --- | --- |
| `gvcf/deepvariant/{sample}.{chrom}.vcf.gz` | Individual calls with a companion Tabix index |
| `gvcf/deepvariant/{sample}.{chrom}.g.vcf.gz` | Indexed gVCF with reference blocks for GLnexus |
| `logs/deepvariant/{sample}.{chrom}.log` | Candidate generation, inference and postprocessing progress |
| `logs/glnexus/{chrom}.log` | Actual GLnexus preset and sample count |
| `result_vcfs/combined.vcf.gz` | Cohort calls in configured chromosome order |
| `result_vcfs/combined.snp.filtered.vcf.gz` and `combined.indel.filtered.vcf.gz` | SNPs and INDELs at the existing downstream paths |
| `reports/ParaChrSNP_summary.tsv` and `reports/ParaChrSNP_report.html` | Input type, caller, model, joint method and variant counts |

GLnexus applies its preset. GATK SelectVariants then separates SNPs and INDELs without further GATK hard filtering. Mixed records may fall outside both categories, so their counts need not sum to the cohort total.

Optionally verify the results using Python with PyYAML and pysam installed.

```bash
python3 tests/verify_deepvariant.py --config config.dv.yaml --workdir . --output verified.tsv

# tests/verify_deepvariant.py checks indexed records, samples, chromosome order, presets and report counts.
# --config config.dv.yaml points to the configuration used for the run.
# --workdir . contains gvcf, result_vcfs, reports and logs.
# --output verified.tsv saves per-file counts after verification.
```

## Arabidopsis example results

The v0.2.0 integration test used the four paired FASTQ samples and five nuclear chromosomes in `config.test.yaml`, minibwa 0.6-r416, DeepVariant 1.10.0 WGS and GLnexus 1.4.1. The 20 calling jobs produced 20 VCFs and 20 gVCFs. The cohort contained **1,576,906 records**, including **1,345,873 SNPs** and **220,219 INDELs**. The remaining 10,814 records contained mixed allele types or multi-base substitutions. These counts describe this dataset and software combination. Evaluating accuracy requires an independent truth set.
