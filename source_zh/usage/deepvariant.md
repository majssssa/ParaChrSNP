# DeepVariant 与 GLnexus

从 v0.2.0 起，在完整配置的 `params` 下将 `variant_caller` 改为 `deepvariant`，即可用 DeepVariant 代替 HaplotypeCaller。仓库的拟南芥示例已经选用 GLnexus，**只需改这一项**。旧配置省略该字段时仍运行 GATK。

| 变异检测 | 联合分型 | GLnexus 自动预设 |
| --- | --- | --- |
| GATK HaplotypeCaller | GLnexus、GenomicsDB 或 CombineGVCFs | `gatk` |
| DeepVariant WGS | GLnexus | `DeepVariantWGS` |
| DeepVariant WES | GLnexus | `DeepVariantWES` |

本版本支持二倍体短读长数据。全基因组重测序选 WGS，外显子组测序选 WES。两者均按配置中的整条染色体运行，WES 模型不会自动限定到捕获区间。[DeepVariant 的模型说明](https://github.com/google/deepvariant/tree/r1.10#deepvariant)指出，内置模型使用人类数据训练。拟南芥示例可验证流程能否运行，研究其他物种时仍需用可靠的真值集或独立证据评估准确性。多倍体基因型不能直接按此流程解释。

## 1. 准备镜像和数据

按[安装指南](../installation/index.md)准备宿主机 Snakemake、Apptainer、原有的 `ParaChrSNP.sif` 和可执行的 `scripts/glnexus_cli`（已测试 v1.4.1）。按[快速开始](../quick_start/index.md)放好参考和示例 FASTQ。比较不同调用器时请使用不同项目目录，因为最终的 `result_vcfs/`、`logs/` 和 `reports/` 会共用文件名。

在项目根目录下载独立的 DeepVariant CPU 镜像。

```bash
apptainer pull deepvariant_1.10.0.sif docker://google/deepvariant:1.10.0

# apptainer pull 将容器镜像下载并转换为本地 SIF。
# deepvariant_1.10.0.sif 是配置中默认的镜像路径。
# docker://google/deepvariant:1.10.0 指定官方 1.10.0 CPU 镜像，内含模型。
```

保留主镜像用于比对、索引、联合分型、拆分和下游分析。仅版本检查和变异检测规则切换到 DeepVariant 镜像。外部参考、BAM 和 GLnexus 的真实路径必须在对应容器内可见，必要时按[使用指南](index.md)添加挂载参数。

## 2. 修改完整配置

复制拟南芥配置并切换调用器，保留所有其他参数。

```bash
sed 's/variant_caller: "gatk"/variant_caller: "deepvariant"/' config.test.yaml > config.dv.yaml

# sed 在输出中将默认调用器从 gatk 改为 deepvariant。
# config.test.yaml 是仓库内完整的拟南芥四样本配置。
# > config.dv.yaml 把修改后的配置写入新文件，原文件不变。
```

其他项目请修改已有配置中的以下字段。合并到原有的 `params` 下，避免出现两个同名的 YAML 键。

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

- `image` 是 DeepVariant 的独立镜像路径。`threads` 为每个样本、每条染色体申请的线程数。规则按 Snakemake 实际分配的线程设置 `--num_shards`。内存不足时先减小总核心数，降低并行任务数。
- `method` 必须为 `glnexus`，省略时 DeepVariant 自动选用它。旧模板中的 `glnexus_config: gatk` 在 DeepVariant 模式下也会自动映射到上表预设。显式指定不匹配的 DeepVariant 预设会报错。详见[官方联合分型示例](https://github.com/google/deepvariant/blob/r1.10/docs/trio-merge-case-study.md)。
- 直接使用 BAM 时，在顶层设 `Types: bam`、`bam_dir: input_bam`。每个 `input_bam/{sample}.bam` 需已去重复、按坐标排序，读组的 `SM` 与样本键一致。参考序列必须与比对所用版本一致。流程会在 `staged_bam/` 建立链接和索引。

## 3. 预检与运行

先实际启动镜像，核对 GLnexus 预设与输入文件。

```bash
snakemake --snakefile Snakefile --configfile config.dv.yaml --cores 1 --use-singularity reports/precheck.done

# --snakefile Snakefile 指定主流程入口。
# --configfile config.dv.yaml 读取完整的 DeepVariant 配置。
# --cores 1 为预检分配一个核心。
# --use-singularity 启用各条规则指定的镜像。
# reports/precheck.done 只运行预检及其依赖。
```

查看 `reports/deepvariant.version.txt`、`logs/precheck/precheck.log` 和 `reports/precheck.tsv`。版本检查失败时先检查镜像路径和 `logs/deepvariant/version.log`。仅加 `-n` 检查任务图不会启动容器。

预检通过后启动全流程。

```bash
snakemake --snakefile Snakefile --configfile config.dv.yaml --cores 32 --use-singularity --rerun-incomplete

# --snakefile Snakefile 使用支持两种调用器的入口。
# --configfile config.dv.yaml 沿用上一步的配置。
# --cores 32 限制 Snakemake 合计分配的核心数，可按机器资源调整。
# --use-singularity 由 Snakemake 分别启动两个镜像。
# --rerun-incomplete 重新执行被标记为未完成的任务。
```

## 4. 核验输出

| 路径 | 用途 |
| --- | --- |
| `gvcf/deepvariant/{sample}.{chrom}.vcf.gz` | 单样本变异和配套的 `.tbi` 索引 |
| `gvcf/deepvariant/{sample}.{chrom}.g.vcf.gz` | 含参考区块的 gVCF 和索引，供 GLnexus 读取 |
| `logs/deepvariant/{sample}.{chrom}.log` | 查看候选生成、模型推断与后处理进度 |
| `logs/glnexus/{chrom}.log` | 核对实际加载的预设和样本数 |
| `result_vcfs/combined.vcf.gz` | 按配置顺序拼接的群体 VCF |
| `result_vcfs/combined.snp.filtered.vcf.gz`、`combined.indel.filtered.vcf.gz` | 沿用已有下游接口的 SNP 和 INDEL |
| `reports/ParaChrSNP_summary.tsv`、`reports/ParaChrSNP_report.html` | 输入方式、调用器、模型、联合分型与变异统计 |

GLnexus 已执行预设中的过滤逻辑。随后由 GATK SelectVariants 拆分类型，不再执行 GATK 硬过滤。混合类型等记录可能不属于任一拆分文件，因此 SNP 与 INDEL 的数量之和可能小于联合记录数。

如需复核整个结果目录，可在安装了 PyYAML 和 pysam 的 Python 环境中执行随库检查工具。

```bash
python3 tests/verify_deepvariant.py --config config.dv.yaml --workdir . --output verified.tsv

# tests/verify_deepvariant.py 按索引读取记录，核对样本、染色体、排序、预设及报告计数。
# --config config.dv.yaml 指向本次运行的完整配置。
# --workdir . 指向生成 gvcf、result_vcfs、reports 和 logs 的项目目录。
# --output verified.tsv 指定核验通过后写出的逐文件计数表。
```

## 拟南芥示例实测

v0.2.0 使用 `config.test.yaml` 的 4 个双端 FASTQ 样本和 5 条核染色体，配合 minibwa 0.6-r416、DeepVariant 1.10.0 WGS 和 GLnexus 1.4.1 运行。20 个调用任务生成 20 份 VCF 和 20 份 gVCF。群体 VCF 共 **1,576,906 条记录**，拆分出 **1,345,873 条 SNP** 和 **220,219 条 INDEL**。剩余 10,814 条为混合类型或多碱基替换。这些数字仅用于复核这套示例与软件组合的运行结果，不能据此推断检测准确率。
