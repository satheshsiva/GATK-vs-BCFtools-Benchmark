#!/usr/bin/env bash
set -euo pipefail

CLINVAR="${CLINVAR:-ref/clinvar.vcf.gz}"
SNPEFF_DB="${SNPEFF_DB:-GRCh37.75}"

GATK_NORM="results/isec_gatk_vs_bcftools/gatk.norm.vcf.gz"
BCF_NORM="results/isec_gatk_vs_bcftools/bcftools.norm.vcf.gz"
CLIN_DIR="results/clinical_compare"
FINAL_COMPARE_TSV="results/clinical_candidates_comparison.tsv"

mkdir -p "$CLIN_DIR"

annotate_and_extract() {
    local name="$1"
    local in_vcf="$2"
    local cv_vcf="${CLIN_DIR}/${name}.clinvar.vcf.gz"
    local ann_vcf="${CLIN_DIR}/${name}.clinvar.snpeff.vcf.gz"
    local out_tsv="${CLIN_DIR}/${name}_clinical_candidates.tsv"

    echo "  -> Annotating ${name} with local ClinVar + SnpEff (${SNPEFF_DB})..."
    bcftools annotate \
        -a "$CLINVAR" \
        -c INFO/CLNSIG,INFO/CLNREVSTAT,INFO/CLNDN,INFO/GENEINFO,INFO/RS,ID \
        "$in_vcf" -Oz -o "$cv_vcf"
    bcftools index -f -t "$cv_vcf"

    snpEff -Xmx4g -v "$SNPEFF_DB" "$cv_vcf" | bgzip > "$ann_vcf"
    bcftools index -f -t "$ann_vcf"

    echo -e "CHROM\tPOS\tID\tREF\tALT\tGENE\tCONSEQUENCE\tIMPACT\tHGVSp\tClinVar_CLNSIG\tClinVar_CLNDN" > "$out_tsv"
    bcftools query \
        -i 'INFO/ANN ~ "HIGH" || INFO/CLNSIG ~ "Pathogenic" || INFO/CLNSIG ~ "Likely_pathogenic"' \
        -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\t%INFO/CLNSIG\t%INFO/CLNDN\t%INFO/ANN\n' \
        "$ann_vcf" \
    | awk -F'\t' 'BEGIN {OFS="\t"} {
        n = split($8, anns, ",");
        for (i = 1; i <= n; i++) {
            split(anns[i], f, "|");
            if (f[3] == "HIGH" || $6 ~ /Pathogenic|Likely_pathogenic/) {
                hgvsp = (f[11] != "" ? f[11] : ".");
                clnsig = ($6 != "" ? $6 : ".");
                clndn = ($7 != "" ? $7 : ".");
                print $1, $2, $3, $4, $5, f[4], f[2], f[3], hgvsp, clnsig, clndn;
            }
        }
    }' | sort -u >> "$out_tsv"
}

echo "[1/3] Running standardized ClinVar + SnpEff annotation across both callers..."
annotate_and_extract "gatk" "$GATK_NORM"
annotate_and_extract "bcftools" "$BCF_NORM"

echo "[2/3] Merging GATK4 and BCFtools clinical candidate tables by variant & transcript..."
awk -F'\t' 'BEGIN {OFS="\t"}
FNR == 1 { next }
NR == FNR {
    # Composite key: CHROM, POS, REF, ALT, GENE, CONSEQUENCE, HGVSp
    key = $1 FS $2 FS $4 FS $5 FS $6 FS $7 FS $9;
    gatk[key] = $0;
    all[key] = $0;
    next;
}
{
    key = $1 FS $2 FS $4 FS $5 FS $6 FS $7 FS $9;
    bcf[key] = $0;
    if (!(key in all)) all[key] = $0;
}
END {
    print "CALLER_STATUS\tCHROM\tPOS\tID\tREF\tALT\tGENE\tCONSEQUENCE\tIMPACT\tHGVSp\tClinVar_CLNSIG\tClinVar_CLNDN";
    for (k in all) {
        status = (k in gatk && k in bcf) ? "BOTH" : ((k in gatk) ? "GATK_ONLY" : "BCFTOOLS_ONLY");
        print status, all[k];
    }
}' "${CLIN_DIR}/gatk_clinical_candidates.tsv" \
   "${CLIN_DIR}/bcftools_clinical_candidates.tsv" \
| (read -r header; echo "$header"; sort -k1,1 -k3,3n) \
> "$FINAL_COMPARE_TSV"

echo "[3/3] Summary of Clinical & High-Impact Candidate Overlap:"
cut -f1 "$FINAL_COMPARE_TSV" | tail -n +2 | sort | uniq -c
echo "Step 3 complete! Merged comparison table saved to: $FINAL_COMPARE_TSV"