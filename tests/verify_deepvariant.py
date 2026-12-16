#!/usr/bin/env python3
"""Verify a completed ParaChrSNP DeepVariant run.

Author: Junpeng Ma 1527552938@qq.com
"""
import argparse
import csv
from pathlib import Path

import pysam
import yaml


def check_vcf(path, samples, chromosomes):
    # 用真实的 Tabix 索引查询，既检查可读性，也避免只检查文件大小而漏掉错误分片。
    with pysam.TabixFile(str(path)) as vcf:
        names = vcf.header[-1].split("\t")[9:]
        if sorted(names) != sorted(samples):
            raise ValueError(f"{path}: unexpected samples {names}")
        # 无变异的染色体可不出现在索引中，已出现的染色体必须按配置顺序排列。
        if vcf.contigs != [c for c in chromosomes if c in vcf.contigs]:
            raise ValueError(f"{path}: unexpected chromosome order {vcf.contigs}")
        count = 0
        for chrom in vcf.contigs:
            previous = 0
            for line in vcf.fetch(chrom):
                contig, pos, _ = line.split("\t", 2)
                if contig != chrom or int(pos) < previous:
                    raise ValueError(f"{path}: invalid record order at {contig}:{pos}")
                previous = int(pos)
                count += 1
        return count


def main():
    parser = argparse.ArgumentParser(
        description="Check indexed DeepVariant VCFs, GLnexus presets and cohort report counts.",
        epilog="Requires PyYAML and pysam. Author: Junpeng Ma 1527552938@qq.com",
    )
    parser.add_argument("--config", required=True, type=Path, help="YAML configuration used for the completed run.")
    parser.add_argument("--workdir", default=Path("."), type=Path, help="Directory containing gvcf, result_vcfs, logs and reports (default: current directory).")
    parser.add_argument("--output", required=True, type=Path, help="Write a TSV of verified VCF paths and record counts here.")
    args = parser.parse_args()
    cfg = yaml.safe_load(args.config.read_text())
    root = args.workdir
    model = cfg["params"].get("deepvariant", {}).get("model_type", "WGS").upper()
    if cfg["params"].get("variant_caller", "").lower() != "deepvariant":
        parser.error("Expected params.variant_caller: deepvariant")
    samples, chroms = cfg["samples"], cfg["chromosomes"]
    counts = {}
    # 逐个核对样本与染色体，确保没有误用 GATK 结果或其他染色体的文件。
    for chrom in chroms:
        log = root / f"logs/glnexus/{chrom}.log"
        if f"Loading config preset DeepVariant{model}" not in log.read_text():
            raise ValueError(f"{log}: missing DeepVariant{model} preset")
        for sample in samples:
            for suffix in ("g.vcf.gz", "vcf.gz"):
                path = f"gvcf/deepvariant/{sample}.{chrom}.{suffix}"
                counts[path] = check_vcf(root / path, [sample], [chrom])
        path = f"result_vcfs/by_chrom/{chrom}.glnexus.vcf.gz"
        counts[path] = check_vcf(root / path, samples, [chrom])

    # 拆分时 MIXED 等类型可能被跳过，因此分别与报告对照，不要求 SNP + INDEL 等于总数。
    with (root / "reports/ParaChrSNP_summary.tsv").open() as handle:
        report = {(r["section"], r["metric"]): r["value"] for r in csv.DictReader(handle, delimiter="\t")}
    if report["workflow", "variant_caller"] != "deepvariant" or report["workflow", "deepvariant_model"] != model:
        raise ValueError("Caller or model mismatch in report")
    for stem, metric in [("combined", "Raw cohort"), ("combined.snp.filtered", "Filtered SNP"),
                         ("combined.indel.filtered", "Filtered INDEL")]:
        path = f"result_vcfs/{stem}.vcf.gz"
        counts[path] = check_vcf(root / path, samples, chroms)
        if counts[path] != int(report["variant", metric + " VCF"]):
            raise ValueError(f"{path}: record count differs from report")
    if counts["result_vcfs/combined.vcf.gz"] != sum(counts[f"result_vcfs/by_chrom/{c}.glnexus.vcf.gz"] for c in chroms):
        raise ValueError("Cohort count differs from sum of chromosome counts")
    with args.output.open("w") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["file", "records"])
        writer.writerows(counts.items())
    print(f"Verified {len(counts)} indexed VCFs (samples={len(samples)}, chromosomes={len(chroms)}).")


if __name__ == "__main__":
    main()
