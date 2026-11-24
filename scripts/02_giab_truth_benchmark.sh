#!/usr/bin/env bash
set -euo pipefail

REF="${REF:-ref/chr20.fa}"
TRUTH_IN="${TRUTH_IN:-data/giab_truth_chr20.vcf.gz}"
BED_IN="${BED_IN:-data/giab_chr20_highconf.bed}"

GATK_NORM="results/isec_gatk_vs_bcftools/gatk.norm.vcf.gz"
BCF_NORM="results/isec_gatk_vs_bcftools/bcftools.norm.vcf.gz"
EVAL_DIR="results/giab_eval"
METRICS_TSV="results/giab_benchmark_metrics.tsv"

mkdir -p "$EVAL_DIR"

echo "[1/3] Normalizing GIAB truth VCF and restricting all callsets to high-confidence BED..."
bcftools norm -m -any -f "$REF" "$TRUTH_IN" -Oz -o "${EVAL_DIR}/truth.norm.vcf.gz"
bcftools index -f -t "${EVAL_DIR}/truth.norm.vcf.gz"

bcftools view -R "$BED_IN" "${EVAL_DIR}/truth.norm.vcf.gz" -Oz -o "${EVAL_DIR}/truth.hc.vcf.gz"
bcftools view -R "$BED_IN" "$GATK_NORM" -Oz -o "${EVAL_DIR}/gatk.hc.vcf.gz"
bcftools view -R "$BED_IN" "$BCF_NORM"  -Oz -o "${EVAL_DIR}/bcftools.hc.vcf.gz"

bcftools index -f -t "${EVAL_DIR}/truth.hc.vcf.gz"
bcftools index -f -t "${EVAL_DIR}/gatk.hc.vcf.gz"
bcftools index -f -t "${EVAL_DIR}/bcftools.hc.vcf.gz"

echo "[2/3] Intersecting GATK4 and BCFtools high-confidence callsets against GIAB truth..."
echo -e "Caller\tVariant_Class\tTP\tFP\tFN\tPrecision_Pct\tRecall_Pct\tF1_Score" > "$METRICS_TSV"

for caller in gatk bcftools; do
    bcftools isec \
        "${EVAL_DIR}/${caller}.hc.vcf.gz" \
        "${EVAL_DIR}/truth.hc.vcf.gz" \
        -p "${EVAL_DIR}/isec_${caller}" \
        -Oz

    for vtype in "All:." "SNPs:snps" "Indels:indels"; do
        label="${vtype%%:*}"
        flag="${vtype#*:}"

        if [ "$flag" = "." ]; then
            tp=$(bcftools view -H "${EVAL_DIR}/isec_${caller}/0002.vcf.gz" | wc -l)
            fp=$(bcftools view -H "${EVAL_DIR}/isec_${caller}/0000.vcf.gz" | wc -l)
            fn=$(bcftools view -H "${EVAL_DIR}/isec_${caller}/0001.vcf.gz" | wc -l)
        else
            tp=$(bcftools view -v "$flag" -H "${EVAL_DIR}/isec_${caller}/0002.vcf.gz" | wc -l)
            fp=$(bcftools view -v "$flag" -H "${EVAL_DIR}/isec_${caller}/0000.vcf.gz" | wc -l)
            fn=$(bcftools view -v "$flag" -H "${EVAL_DIR}/isec_${caller}/0001.vcf.gz" | wc -l)
        fi

        awk -v c="${caller^^}" -v t="$label" -v tp="$tp" -v fp="$fp" -v fn="$fn" 'BEGIN {
            prec = (tp+fp>0) ? (tp/(tp+fp))*100 : 0;
            rec  = (tp+fn>0) ? (tp/(tp+fn))*100 : 0;
            f1   = (prec+rec>0) ? (2*prec*rec)/(prec+rec) : 0;
            printf "%s\t%s\t%d\t%d\t%d\t%.2f\t%.2f\t%.4f\n", c, t, tp, fp, fn, prec, rec, f1/100;
        }' >> "$METRICS_TSV"
    done
done

echo "[3/3] GIAB High-Confidence Benchmark Results:"
column -t -s $'\t' "$METRICS_TSV"
echo "Step 2 complete! Metrics saved to: $METRICS_TSV"