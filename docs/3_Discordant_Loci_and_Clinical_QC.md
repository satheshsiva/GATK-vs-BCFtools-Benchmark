# 3. Discordant Loci Case Studies & Clinical Annotation QC

To evaluate how algorithmic differences affect clinical variant prioritization, both normalized `PASS` callsets (`results/isec_gatk_vs_bcftools/gatk.norm.vcf.gz` and `bcftools.norm.vcf.gz`) are annotated identically using **local ClinVar (`GRCh37`) + `SnpEff` (`GRCh37.75`)** via `scripts/03_compare_clinical_candidates.sh`.

---

## 1. Methodology & Clinical Candidate Overlap (`51` Total Transcript Rows)

### How Candidates Are Matched Across Callers
1. **Standardized Extraction:** Variants carrying `Annotation_Impact="HIGH"` (`frameshift_variant`, `stop_gained`, `splice_donor_variant`, `splice_acceptor_variant`) or ClinVar `Pathogenic` / `Likely_pathogenic` tags are extracted per transcript isoform (`INFO/ANN`) for each caller.
2. **Composite Key Join (`awk`):** Both tables are joined on the 7-field composite key `(CHROM, POS, REF, ALT, GENE, CONSEQUENCE, HGVSp)` into `results/clinical_candidates_comparison.tsv`, classifying every transcript row as `BOTH`, `GATK_ONLY`, or `BCFTOOLS_ONLY`.

### Concordance Summary (`NA12878`, Contig `20`)

| Caller Status | Candidate Transcript Rows | Unique Genomic Loci | Notable Genes & Biological / Technical Drivers |
| :--- | :---: | :---: | :--- |
| **`BOTH` (Concordant)** | **36** (`70.6%`) | **29** | `ABHD12` (`Benign` PHARC alleles), `DEFB126` (`Benign` LoF), `CSRP2BP`, `DZANK1`, `CRNKL1`, `ZNF343` |
| **`GATK_ONLY`** | **14** (`27.5%`) | **7** | `MROH8` (**29-bp coding insertion**, ClinVar `1115482` `Likely_benign`), `SIRPA` (phased `1\|1` `+2/-2 bp` complex indel), `FRG1B` (pericentromeric), `SLCO4A1` |
| **`BCFTOOLS_ONLY`** | **1** (`2.0%`) | **1** | `FRG1B` (`20:29612103 T>C` splice donor in pericentromeric segmental duplication) |

* **Zero Pathogenic Calls:** Neither pipeline reports any ClinVar `Pathogenic` or `Likely_pathogenic` variant across Chromosome 20, matching `NA12878`'s status as a healthy reference donor.

---

## 2. Case Study 1: ClinVar-Curated `29 bp` Coding Insertion (`MROH8`, `GATK_ONLY`)

| Caller Status | Locus | ID | Allele Change | Gene | Consequence (`HGVSp`) | ClinVar Status |
| :--- | :--- | :---: | :--- | :--- | :--- | :--- |
| **`GATK_ONLY`** | `20:35807790` | `1115482` | `G -> GCTTATAGACAGGGCCCCGCGGCCGGCACT` (`+29 bp`) | `MROH8` | `frameshift_variant` / `stop_gained` (`p.His32fs`, `p.Ser17fs`, `p.Ser57fs`, `p.Ser61fs`, `p.Ser67fs`) | `Likely_benign` (`Congenital_disorder_of_glycosylation`) |

### Algorithmic & Biological Takeaway
* `GATK4 HaplotypeCaller` recovered a **29-bp coding insertion** across 5 overlapping isoforms of `MROH8` that matches an active ClinVar submission (`ID 1115482`), whereas `bcftools mpileup` missed the locus entirely.
* In short-read alignments (`100–150 bp`), a 29-bp insertion near exon/intron junctions induces read-end soft-clipping (`S` in CIGAR). Column-wise pileup callers ignore soft-clipped overhangs, while local De Bruijn graph assembly reconstructs the full inserted haplotype.

---

## 3. Case Study 2: Phased Adjacent Indels Rescuing Reading Frame (`SIRPA`, `GATK_ONLY`)

| Caller Status | Locus | Allele Change | GATK Genotype (`AD`) | SnpEff Prediction (`HGVSp`) |
| :--- | :--- | :--- | :---: | :--- |
| **`GATK_ONLY`** | `20:1895949` | `A -> AGT` (`+2 bp`) | **`1\|1`** (`0,27`) | `frameshift_variant` (`p.Asp95fs`) |
| **`GATK_ONLY`** | `20:1895950` | `CCT -> C` (`-2 bp`) | **`1\|1`** (`0,27`) | `frameshift_variant` (`p.Leu96fs`) |

### Algorithmic & Biological Takeaway
* `HaplotypeCaller` locally phased (`1|1`) all 27 spanning reads onto a single haplotype carrying both the `+2 bp` insertion (`+GT`) and the adjacent `-2 bp` deletion (`-CT`).
* Inspecting either VCF record independently falsely suggests a severe frameshift truncation in `SIRPA`. Evaluated together on the phased haplotype, `+2 bp - 2 bp = 0 bp` yields a **frame-preserving complex substitution** (`MNP`) that preserves downstream protein translation.
* **Visual Verification Command:**
```bash
  samtools tview -p 20:1895930 data/na12878_chr20.recal.bam ref/chr20.fa
```

## 4. Case Study 3: Pericentromeric Segmental Duplication Noise (FRG1B)
| Caller Status | Locus       | Variant | Gene  | Consequence (HGVSp)                 | Region Context                                   |
|---------------|-------------|---------|-------|-------------------------------------|--------------------------------------------------|
| BCFTOOLS_ONLY | 20:29612103 | T>C     | FRG1B | splice_donor_variant&intron_variant | Pericentromeric segmental duplication (20q11.21) |
| GATK_ONLY     | 20:29625965 | G>A     | FRG1B | stop_gained (p.Trp70*, p.Trp75*)    | Pericentromeric segmental duplication (20q11.21) |
| GATK_ONLY     | 20:29625985 | G>A     | FRG1B | splice_donor_variant&intron_variant | Pericentromeric segmental duplication (20q11.21) |
| GATK_ONLY     | 20:29632674 | T>TA    | FRG1B | frameshift_variant (p.Ala166fs)     | Pericentromeric segmental duplication (20q11.21) |

***Algorithmic & Biological Takeaway***
FRG1B resides adjacent to the Chromosome 20 centromere inside a high-homology segmental duplication family (FRG1 pseudogenes).

Multi-mapping reads and low mapping quality (MQ) generate divergent high-impact predictions across both callers (BCFTOOLS_ONLY splice site vs. GATK_ONLY stop-gained/frameshift calls)—a classic example of why pericentromeric paralogous genes require strict segmental-duplication masking during clinical interpretation.

## 5. Case Study 4: Medium-to-Large Indel Recovery (23 bp to 168 bp)
Beyond coding regions, inspecting results/isec_gatk_vs_bcftools/0000.vcf.gz highlights medium-to-large indels (>10 bp) recovered exclusively by local assembly:  
| Locus     | Variant Type                   | Length Delta | GATK QUAL | Sequence Context                                                                   |
|-----------|--------------------------------|--------------|-----------|------------------------------------------------------------------------------------|
| 20:286912 | Insertion (A -> ACCAGGCTGG...) | +168 bp      | 1816.03   | Poly-T / Alu-like retrotransposon insertion reconstructed from soft-clipped mates. |
| 20:129736 | Insertion (G -> GGCAATTTTA...) | +69 bp       | 355.00    | Intergenic insertion recovered via De Bruijn graph path traversal.                 |
| 20:259622 | Deletion (AGGGACGGAG... -> A)  | -62 bp       | 35.44     | GC-rich tandem repeat deletion (84% GC content).                                   |
| 20:239408 | Insertion (A -> ACTGTGAAGA...) | +23 bp       | 659.60    | 23-bp insertion missed in CIGAR pileup due to read-end soft-clipping.              |
| 20:287050 | Deletion (CTTTCTTTTTTTTT -> C) | -13 bp       | 274.60    | Poly-T homopolymer tract deletion downstream of 20:286912.                         |

## 6. Case Study 5: Concordant HIGH-Impact Variants Classified Benign (BOTH)
Both pipelines agree on homozygous and heterozygous loss-of-function alleles that demonstrate why computational HIGH impact must be cross-checked against ClinVar and zygosity:  
| Locus       | Gene                           | Variant (HGVSp)     | GATK GT (AD) | ClinVar Status                                                        |
|-------------|--------------------------------|---------------------|--------------|-----------------------------------------------------------------------|
| 20:25281333 | ABHD12                         | G>A (splice donor)  | 1/1 (0,26)   | Benign (PHARC syndrome)                                               |
| 20:25283938 | ABHD12                         | A>AG (p.Ile194fs)   | 1/1 (0,24)   | Benign (PHARC syndrome)                                               |
| 20:126155   | DEFB126                        | GCAAA>G (p.Gln55fs) | 0/1 (22,7)   | Benign                                                                |
