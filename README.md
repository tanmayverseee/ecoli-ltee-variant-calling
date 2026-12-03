# E. coli LTEE NGS Variant Calling & Annotation Pipeline

An end-to-end Next-Generation Sequencing (NGS) variant calling and functional annotation pipeline built on **Linux (Ubuntu)** to track bacterial genome evolution across 50,000 generations of Lenski's *Escherichia coli* Long-Term Evolution Experiment (LTEE).

## Dataset & Reference
* **Reference Genome:** *Escherichia coli* B str. REL606 (`GCA_000017985.1`, Chromosome `CP000819.1`, ~4.63 Mb)
* **Samples (NCBI SRA / ENA Paired-End Illumina):**
  * `SRR2589044` — Generation 5,000
  * `SRR2584863` — Generation 15,000
  * `SRR2584866` — Generation 50,000 (Hypermutator clone)

## 12-Step Pipeline Architecture
| Phase | Steps | Tools Used |
| :--- | :--- | :--- |
| **1. Preprocessing** | Raw FASTQ inspection, QC, adapter/quality trimming, reference indexing | `FastQC`, `fastp`, `BWA`, `SAMtools` |
| **2. Alignment** | Read mapping, SAM-to-BAM conversion, coordinate sorting & indexing | `BWA-MEM`, `SAMtools` |
| **3. Variant Calling** | Haploid variant calling (`--ploidy 1`), VCF stats, filtering (`QUAL >= 30`, `DP >= 10`) | `BCFtools` |
| **4. Annotation** | Custom local REL606 database build, functional effect prediction, impact filtering | `SnpEff`, `SnpSift` |

## Results Summary
| Sample | Generation | Raw Variants | Filtered Variants | SNPs | INDELs | High/Moderate Impact |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| **SRR2589044** | 5,000 | 15 | 9 | 6 | 3 | 8 |
| **SRR2584863** | 15,000 | 30 | 26 | 20 | 6 | 20 |
| **SRR2584866** | 50,000 | 806 | 789 | 683 | 106 | 445 |

### Key Biological Finding
* **Gradual early evolution:** Mutations accumulated steadily between Generation 5,000 (9 filtered variants) and Generation 15,000 (26 filtered variants).
* **Hypermutator surge:** By Generation 50,000, filtered variants surged ~30x to **789** (683 SNPs and 106 INDELs), with **445 high- and moderate-impact** protein-altering variants—driven by a mismatch-repair defect in the **`mutL`** gene.

## Repository Structure
```text
.
├── README.md
├── scripts/
│   └── run_ltee_pipeline.sh         # Complete reproducible 12-step Bash workflow
└── reports/
    ├── ltee_summary.tsv             # Cross-sample variant & impact counts
    ├── SRR2589044_impact_variants.tsv
    ├── SRR2584863_impact_variants.tsv
    └── SRR2584866_impact_variants.tsv
```

## How to Run (Ubuntu / WSL2)
```bash
# 1. Install bioinformatics dependencies via apt
sudo apt update
sudo apt install -y fastqc fastp bwa samtools bcftools tabix curl unzip openjdk-21-jre

# 2. Download SnpEff & SnpSift standalone JAR bundle
mkdir -p ~/tools && cd ~/tools
curl -4 -fL -o snpEff_latest_core.zip \
  https://snpeff-public.s3.amazonaws.com/versions/snpEff_latest_core.zip
unzip -o snpEff_latest_core.zip

# 3. Clone this repository and execute the pipeline
git clone https://github.com/<YOUR_USERNAME>/ecoli-ltee-variant-calling.git
cd ecoli-ltee-variant-calling
bash scripts/run_ltee_pipeline.sh
```
