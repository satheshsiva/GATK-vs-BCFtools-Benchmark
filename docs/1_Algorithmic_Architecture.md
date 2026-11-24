# 1. Algorithmic Architecture: Pileup Likelihood vs. Local *De Novo* Assembly

Understanding why **BCFtools (`mpileup` + `call`)** and **GATK4 (`HaplotypeCaller` + `GenotypeGVCFs`)** agree on 86.2% of total variants yet diverge sharply on indels and complex loci requires contrasting their underlying statistical and alignment models.

---

## 1. Side-by-Side Architectural Comparison

| Dimension | BCFtools (`mpileup` + `call -m`) | GATK4 (`HaplotypeCaller` + `GenotypeGVCFs`) |
| :--- | :--- | :--- |
| **Core Paradigm** | Position-by-position **Bayesian pileup** | Windowed **local *de novo* haplotype assembly** |
| **Read Alignment Reliance** | Trusts initial aligner (`BWA-MEM`) CIGAR strings directly at each coordinate | Discards original local alignments inside active regions and reassembles reads |
| **Candidate Generation** | Evaluates observed bases and CIGAR indels column-by-column | Constructs a **De Bruijn-like k-mer graph**, prunes low-support paths, and realigns haplotypes via **Smith-Waterman** |
| **Likelihood Engine** | Base-quality-weighted genotype likelihoods (`PL`) + Watterson prior ($\theta \approx 0.001$) | **Pair-HMM** (Pair Hidden Markov Model) aligning every read against every assembled candidate haplotype |
| **Phasing Capability** | Unphased single-site genotypes (`0/1`, `1/1`) | Physical read-backed phasing (`0|1`, `1|1`) across variants co-occurring on assembled haplotypes |
| **Preprocessing Overhead** | Minimal (coordinate-sorted, indexed BAM) | Heavy (`MarkDuplicates`, `BaseRecalibrator`, `ApplyBQSR`, `-ERC GVCF` reference compression) |
| **Compute & Runtime (Chr20)** | Seconds to ~2 minutes; low memory footprint | ~15–25 minutes on a standard 4-core laptop; higher JVM memory overhead |

---

## 2. How BCFtools Works: Column-Wise Bayesian Pileup

1. **Likelihood Generation (`bcftools mpileup`):**
   * Traverses the reference genome linearly one base coordinate at a time.
   * Collects all overlapping reads (up to `--max-depth`, default `250` per file) and computes Phred-scaled genotype likelihoods (`PL`) from base qualities (`BQ`) and mapping qualities (`MQ`).
   * For indels, `mpileup` relies on gap-opening/extension penalties applied directly to CIGAR strings produced by the read mapper (`BWA-MEM`).
2. **Multiallelic Calling (`bcftools call -mv`):**
   * Evaluates candidate allele sets $S$ using a population-genetic prior derived from Watterson's estimator ($P(S) = (W_N \theta)^r$, with default scaled mutation rate $\theta = 1.1 \times 10^{-3}$).
   * **Strength:** Because every genomic position with read coverage is evaluated directly without active-region gating, isolated single-nucleotide variants (SNPs) with clean base calls are recovered with exceptional sensitivity (`98.97%` recall on Chr20).
   * **Limitation:** When a longer insertion or deletion approaches read ends, aligners frequently **soft-clip** (`S` in CIGAR) overhang bases instead of opening a gap. Because `mpileup` does not reassemble soft-clipped overhangs, longer or clustered indels suffer degraded read support or drop below calling thresholds.

---

## 3. How GATK4 Works: Local *De Novo* Assembly & Pair-HMM

`HaplotypeCaller` executes a four-stage local assembly pipeline across active windows:

1. **Active Region Detection:**
   * Scans contig `20` in sliding windows to measure the probability of mismatch or indel variation above background base-error rates. Regions with zero variation evidence are skipped (or emitted as compressed `END=...` reference blocks in `-ERC GVCF` mode).
2. **De Bruijn Graph Assembly & Smith-Waterman Realignment:**
   * Extracts all reads overlapping an active region (including soft-clipped tails) and builds a local **De Bruijn graph** of k-mers (`k = 10`, `25`, etc.).
   * Traverses graph paths from source to sink to reconstruct candidate haplotypes, then aligns each candidate haplotype back against the reference sequence using **Smith-Waterman** to identify exact variant alleles.
3. **Pair-HMM Likelihood Scoring:**
   * Aligns every individual read in the active window against every candidate haplotype using a **Pair Hidden Markov Model (Pair-HMM)** that models base substitution, insertion, and deletion probabilities simultaneously.
   * Marginalizes read-haplotype likelihoods into per-allele genotype likelihoods (`PL`).
4. **Joint Genotyping (`GenotypeGVCFs`) & Hard Filtering:**
   * Resolves final genotypes (`QUAL >= 10`) and applies annotation-based hard filters (`QD`, `FS`, `SOR`, `MQ`, `MQRankSum`, `ReadPosRankSum`) separately to SNPs and Indels.

---

## 4. Practical Decision Matrix

| Use Case | Recommended Caller | Rationale |
| :--- | :--- | :--- |
| **Population-scale SNP genotyping / GWAS** | **BCFtools** | Higher SNP recall (`98.97%`), faster execution, and minimal storage footprint. |
| **Clinical germline diagnostics / Mendelian panels** | **GATK4** | Superior indel recall (`98.85%` vs. `94.34%`), recovery of 20–170 bp indels, and read-backed phasing (`1|1`, `0|1`) that prevents false frameshift calls. |
| **Multi-sample cohorts (`N > 10`)** | **GATK4 (`-ERC GVCF`)** | Scalable `GenomicsDBImport` + `GenotypeGVCFs` joint calling without re-reading raw BAM files. |
| **Constrained compute / rapid QC** | **BCFtools** | Streams directly from BAM to BCF via Unix pipes without BQSR or GVCF intermediates. |