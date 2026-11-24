#!/usr/bin/env bash
set -euo pipefail

REF="${REF:-ref/chr20.fa}"
GATK_IN="${GATK_IN:-data/gatk_pass.vcf.gz}"
BCF_IN="${BCF_IN:-data/bcftools_pass.vcf.gz}"

OUT_DIR="results/isec_gatk_vs_bcftools"
SUMMARY_TSV="results/caller_overlap_summary.tsv"

mkdir -p "$OUT_DIR"

echo "[1/3] Splitting multiallelic sites and left-normalizing both PASS callsets..."
bcftools norm -m -any -f "$REF" "$GATK_IN" -Oz -o "${OUT_DIR}/gatk.norm.vcf.gz"
bcftools norm -m -any -f "$REF" "$BCF_IN"  -Oz -o "${OUT_DIR}/bcftools.norm.vcf.gz"
bcftools index -f -t "${OUT_DIR}/gatk.norm.vcf.gz"
bcftools index -f -t "${OUT_DIR}/bcftools.norm.vcf.gz"

echo "[2/3] Partitioning Shared (0002), GATK-Unique (0000), and BCFtools-Unique (0001) variants..."
bcftools isec \
    "${OUT_DIR}/gatk.norm.vcf.gz" \
    "${OUT_DIR}/bcftools.norm.vcf.gz" \
    -p "$OUT_DIR" \
    -Oz

echo "[3/3] Computing SNP, Indel, and Ts/Tv summary table..."
echo -e "Partition\tTotal_Records\tSNPs\tIndels\tOthers\tTransitions\tTransversions\tTs_Tv_Ratio" > "$SUMMARY_TSV"

for item in \
    "Shared:${OUT_DIR}/0002.vcf.gz" \
    "GATK_Unique:${OUT_DIR}/0000.vcf.gz" \
    "BCFtools_Unique:${OUT_DIR}/0001.vcf.gz" \
    "GATK_Total:${OUT_DIR}/gatk.norm.vcf.gz" \
    "BCFtools_Total:${OUT_DIR}/bcftools.norm.vcf.gz"; do
    label="${item%%:*}"
    vcf="${item#*:}"

    stats_out=$(bcftools stats "$vcf")
    total=$(echo "$stats_out" | awk '$1=="SN" && $3=="number of records:" {print $4}')
    snps=$(echo "$stats_out"  | awk '$1=="SN" && $3=="number of SNPs:" {print $4}')
    indels=$(echo "$stats_out"| awk '$1=="SN" && $3=="number of indels:" {print $4}')
    others=$(echo "$stats_out"| awk '$1=="SN" && $3=="number of others:" {print $4}')
    ts=$(echo "$stats_out"    | awk '$1=="TSTV" {print $3}')
    tv=$(echo "$stats_out"    | awk '$1=="TSTV" {print $4}')
    tstv=$(echo "$stats_out"  | awk '$1=="TSTV" {print $5}')

    echo -e "${label}\t${total}\t${snps}\t${indels}\t${others}\t${ts}\t${tv}\t${tstv}" >> "$SUMMARY_TSV"
done

column -t -s $'\t' "$SUMMARY_TSV"
echo "Step 1 complete! Summary saved to: $SUMMARY_TSV"