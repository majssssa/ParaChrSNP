# 安装

ParaChrSNP 面向 64 位 Linux，推荐使用 Singularity/Apptainer 容器运行。开始前需准备 Git、宿主机上的 Snakemake、Singularity 或 Apptainer，以及容纳 FASTQ、BAM、GVCF、VCF 和临时文件的磁盘空间。实际 CPU、内存需求取决于基因组大小、深度和样本数。

[DeepVariant 模式](../usage/deepvariant.md)沿用 ParaChrSNP 主镜像（标签 `0.1.2`），还需下载 GLnexus 和单独的 DeepVariant CPU 镜像。仅运行 GATK 时无需下载 DeepVariant。

## 获取流程代码

下载仓库并进入根目录；后续命令均在此目录运行。

```bash
git clone https://github.com/majssssa/ParaChrSNP.git
cd ParaChrSNP

# git clone: 从 GitHub 获取流程源代码。
# 仓库地址: ParaChrSNP 官方代码仓库。
# cd ParaChrSNP: 进入含 Snakefile 和配置文件的工作目录。
```

## 获取容器

以下两种方式任选其一。下载后的文件名均为 `ParaChrSNP.sif`，与示例配置一致。

### 方式一：从项目官网下载

中国大陆地区的用户推荐使用以下命令，通过官网 HTTPS 链接下载镜像。

```bash
apptainer pull ParaChrSNP.sif https://www.majunpeng.com/ParaChrSNP/ParaChrSNP.sif

# ParaChrSNP.sif: 保存到本地的镜像文件名。
# HTTPS 地址: 项目官网的 SIF 下载直链。
```

### 方式二：从 GitHub Container Registry 下载

从 GHCR 拉取公开镜像，无需登录 GitHub。

```bash
apptainer pull ParaChrSNP.sif oras://ghcr.io/majssssa/parachrsnp:0.1.2

# ParaChrSNP.sif: 保存到本地的镜像文件名。
# oras://: 从镜像仓库拉取原生 SIF。
# 0.1.2: 指定镜像版本标签。
```

使用 Singularity 时可将命令改为 `singularity pull`。从 GHCR 下载需要支持
`oras://` 的版本。

如果本机已有同名旧镜像，不能只凭文件名判断是否为新版。下载后检查关键程序；预期新版 minibwa 为 `0.6-r416`，并包含 samblaster。

```bash
singularity exec ParaChrSNP.sif minibwa version
singularity exec ParaChrSNP.sif samblaster --help
singularity exec ParaChrSNP.sif samtools --version

# singularity exec: 在镜像内执行后面的程序。
# ParaChrSNP.sif: 要检查的镜像路径。
# minibwa version: 显示比对软件版本，应为 0.6-r416。
# samblaster --help: 验证去重复程序是否存在并可启动。
# samtools --version: 查看 SAMtools 版本。
```

镜像不在 Git 仓库中。如果镜像放在其他目录，修改配置中的 `container.image` 为容器内外都可见的路径。

## 安装 GLnexus

选择 `params.joint_calling.method: glnexus` 时，需另行下载 `glnexus_cli`；它不包含在主镜像和 Git 仓库中。

将官方 v1.4.1 可执行文件保存到流程默认位置。

```bash
wget -O scripts/glnexus_cli https://github.com/dnanexus-rnd/GLnexus/releases/download/v1.4.1/glnexus_cli

# wget: 从指定网址下载文件。
# -O scripts/glnexus_cli: 将文件写到配置中 glnexus_executable 指定的位置。
# URL: GLnexus v1.4.1 的发布文件地址。
```

添加执行权限并检查程序是否可启动。

```bash
chmod +x scripts/glnexus_cli
scripts/glnexus_cli --help

# chmod +x: 给文件增加可执行权限。
# scripts/glnexus_cli: 刚下载的程序；--help 用于显示帮助信息。
```

若改用 `genomicsdb` 或 `combine_gvcfs`，可以不安装 GLnexus。

## 可选：Conda 开发环境

需要单独检查规则或脚本时，可安装仓库中的 Conda 环境；正常分析仍推荐容器。

```bash
conda env create -f environment.yaml
conda activate parachrsnp

# conda env create: 创建 Conda 环境。
# -f environment.yaml: 从仓库提供的依赖文件读取软件清单。
# conda activate parachrsnp: 激活新建环境。
```

如果数据目录在项目根目录之外，运行 Snakemake 时还需通过 `--singularity-args` 将外部路径挂载进容器，详见[使用指南](../usage/index.md)。
