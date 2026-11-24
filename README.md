# GATK4 HaplotypeCaller vs. BCFtools Germline Variant Calling Benchmark (NA12878 Chr20)

A reproducible, quantitative and qualitative head-to-head benchmark comparing **GATK4 (`HaplotypeCaller` + `GenotypeGVCFs` + Hard Filtering)** against **BCFtools (`mpileup` + `call`)** on **NA12878 (HG001) Chromosome 20 (`GRCh37 / b37`)**, validated against the **NIST Genome in a Bottle (GIAB) v4.2.1** high-confidence benchmark set.

---

## Executive Summary & Key Findings

Evaluating overall performance alone (`All Variants` F1: `0.9740` vs. `0.9751`) masks an inverse architectural trade-off between **SNPs** and **Indels**:

* **BCFtools (`mpileup` + `call`) wins on SNPs (`F1 = 0.9768` vs. `0.9730`):** Position-by-position Bayesian pileup calling recovers **449 more true SNPs** (`98.97%` recall vs. `98.32%`) with higher precision (`96.43%` vs. `96.30%`), without discarding borderline calls during hard filtering.
* **GATK4 (`HaplotypeCaller`) dominates on Indels (`F1 = 0.9809` vs. `0.9636`):** Windowed local *de novo* assembly (De Bruijn graph + Pair-HMM) cuts missed indels by **nearly 5×** (`121` FN vs. `597` FN; `98.85%` recall vs. `94.34%`), recovering **476 additional true indels**—including medium-to-large insertions up to `168 bp` and phased adjacent indels.
* **High-Confidence Concordant Core (`86.2%` of Union):** Variants called by both tools (`97,628` records) achieve a **Ts/Tv ratio of `2.15`**, whereas caller-unique SNPs drop to `Ts/Tv = 1.37` (GATK-unique) and `1.48` (BCFtools-unique), confirming that discordance concentrates in low-complexity repeats and structurally complex loci.

---

## Quantitative Benchmark Tables (NA12878 Contig 20, GRCh37)

### 1. Callset Overlap (`bcftools isec` on Normalized Biallelic `PASS` Variants)

| Partition | Total Records | SNPs | Indels | Symbolic / Complex | Ts/Tv Ratio | Share of Union (`113,244`) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **Shared (`GATK ∩ BCFtools`)** | **97,628** | **82,356** | **15,272** | 0 | **2.15** | **86.2%** |
| **GATK-Unique (`0000.vcf.gz`)** | **9,318** | 4,173 | **4,807** | 338 | 1.37 | 8.2% |
| **BCFtools-Unique (`0001.vcf.gz`)** | **6,298** | **5,267** | 1,031 | 0 | 1.48 | 5.6% |
| **GATK Total (`Shared + GATK_Unique`)** | **106,946** | 86,529 | **20,079** | 338 | 2.10 | — |
| **BCFtools Total (`Shared + BCFtools_Unique`)** | **103,926** | **87,623** | 16,303 | 0 | 2.10 | — |

---

### 2. GIAB v4.2.1 High-Confidence Truth-Set Evaluation (`79,547` Truth Variants)

| Variant Class | Caller | TP | FP | FN | Precision | Recall | F1-Score |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **All Variants** (`79,547`) | **GATK4 HaplotypeCaller** | 78,266 | 2,896 | 1,281 | 96.43% | **98.39%** | 0.9740 |
| | **BCFtools mpileup/call** | 78,239 | **2,683** | 1,308 | **96.68%** | 98.36% | **0.9751** |
| **SNPs Only** (`69,003`) | **GATK4 HaplotypeCaller** | 67,843 | 2,604 | 1,160 | 96.30% | 98.32% | 0.9730 |
| | **BCFtools mpileup/call** | **68,292** | **2,529** | **711** | **96.43%** | **98.97%** | **0.9768** |
| **Indels Only** (`10,544`) | **GATK4 HaplotypeCaller** | **10,423** | 284 | **121** | 97.35% | **98.85%** | **0.9809** |
| | **BCFtools mpileup/call** | 9,947 | **154** | 597 | **98.48%** | 94.34% | 0.9636 |

*(Note: Evaluation uses strict allele-exact matching after `bcftools norm -m -any` inside GIAB v4.2.1 high-confidence regions. Complex haplotypes split into adjacent phased calls may register as simultaneous site-level FP+FN compared to haplotype-aware engines such as `hap.py`.)*

---

## Repository Structure

```text
GATK-vs-BCFtools-Benchmark/
├── README.md
├── .gitignore
├── scripts/
│   ├── 01_normalize_and_intersect.sh      # Left-normalizes callsets & computes GATK vs. BCFtools overlap
│   ├── 02_giab_truth_benchmark.sh         # Evaluates All/SNP/Indel TP, FP, FN, Precision, Recall & F1
│   └── 03_compare_clinical_candidates.sh  # Compares HIGH-impact & ClinVar candidate calls across callers
├── docs/
│   ├── 1_Algorithmic_Architecture.md      # Pileup Bayesian model vs. Local De Novo Assembly
│   ├── 2_Concordance_and_GIAB_Metrics.md  # Full statistical breakdown & SNP vs. Indel trade-offs
│   └── 3_Discordant_Loci_and_Clinical_QC.md # Case studies (SIRPA phased indels, 168bp insertion, ABHD12)
└── results/
    ├── caller_overlap_summary.tsv
    └── giab_benchmark_metrics.tsv
```

## Quick Start
1. Stage input reference, callsets, and GIAB truth files in ref/ and data/ (ignored by Git via .gitignore):
    ref/chr20.fa and ref/chr20.fa.fai (GRCh37 contig 20)
    ref/clinvar.vcf.gz and ref/clinvar.vcf.gz.tbi (GRCh37 ClinVar release)
    data/gatk_pass.vcf.gz (GATK4 hard-filtered PASS VCF)
    data/bcftools_pass.vcf.gz (BCFtools filtered PASS VCF)
    data/giab_truth_chr20.vcf.gz & data/giab_chr20_highconf.bed (NIST GIAB v4.2.1 HG001)

## Run the benchmark suite sequentially:
```Bash
bash scripts/01_normalize_and_intersect.sh
bash scripts/02_giab_truth_benchmark.sh
bash scripts/03_compare_clinical_candidates.sh
```
