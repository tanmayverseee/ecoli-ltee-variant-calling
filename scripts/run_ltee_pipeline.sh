#!/usr/bin/env bash
set -euo pipefail

# ==============================================================================
# E. coli LTEE (50,000 Generations) NGS Variant Calling & Annotation Pipeline
# Samples: SRR2589044 (Gen 5k), SRR2584863 (Gen 15k), SRR2584866 (Gen 50k)
# Reference: E. coli B str. REL606 (GCA_000017985.1 / CP000819.1)
# ==============================================================================

THREADS=4
SAMPLES=("SRR2589044" "SRR2584863" "SRR2584866")
REF="ref/ecoli_rel606.fasta"
GFF="ref/ecoli_rel606.gff"
SNPEFF="java -Xmx2g -jar $HOME/tools/snpEff/snpEff.jar"
SNPSIFT="java -Xmx2g -jar $HOME/tools/snpEff/SnpSift.jar"

mkdir -p raw_data qc_reports trimmed ref aligned variants reports

# --- Step 4 (Prep): Download & Index Reference Genome + GFF3 ---
if [ ! -s "$REF" ] \vert{}\vert{} [ ! -s "$GFF" ]; then
  curl -4 -fL -o rel606_dataset.zip \
    "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/GCA_000017985.1/download?include_annotation_type=GENOME_FASTA,GENOME_GFF"
  unzip -o rel606_dataset.zip
  mv ncbi_dataset/data/GCA_000017985.1/*.fna "$REF"
  mv ncbi_dataset/data/GCA_000017985.1/*.gff "$GFF"
  rm -rf ncbi_dataset README.md md5sum.txt rel606_dataset.zip
fi

bwa index "$REF"
samtools faidx "$REF"

# --- Step 1 (Prep): Download Paired-End FASTQ Reads from ENA ---
declare -A ENA_URLS=(
  ["SRR2589044"]="https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR258/004/SRR2589044"
  ["SRR2584863"]="https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR258/003/SRR2584863"
  ["SRR2584866"]="https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR258/006/SRR2584866"
)

for S in "${SAMPLES[@]}"; do
  for READ in 1 2; do
    if [ ! -s "raw_data/${S}_${READ}.fastq.gz" ]; then
      curl -4 -fL -o "raw_data/${S}_${READ}.fastq.gz" \
        "${ENA_URLS[$S]}/${S}_${READ}.fastq.gz"
    fi
  done
done

# --- Step 11 (Prep): Build Local SnpEff Database for REL606 ---
rm -rf snpeff_db
mkdir -p snpeff_db/data/REL606
cp "$REF" snpeff_db/data/REL606/sequences.fa
cp "$GFF" snpeff_db/data/REL606/genes.gff
cp "$HOME/tools/snpEff/snpEff.config" snpeff_db/snpEff.config

cat << 'CONFIG' >> snpeff_db/snpEff.config

# Custom E. coli B str. REL606 genome
REL606.genome : Escherichia_coli_B_REL606
REL606.codonTable : Bacterial_and_Plant_Plastid
CONFIG

$SNPEFF build -gff3 -noCheckCds -noCheckProtein \
  -c snpeff_db/snpEff.config \
  -dataDir "$PWD/snpeff_db/data" \
  -v REL606

# --- Main Loop: Steps 2, 3, 5-12 Across All Samples ---
echo -e "Sample\tRaw\tFiltered\tSNPs\tINDELs\tHigh_Mod_Impact" > reports/ltee_summary.tsv

for S in "${SAMPLES[@]}"; do
  # Step 2: Quality Control
  fastqc "raw_data/${S}_1.fastq.gz" "raw_data/${S}_2.fastq.gz" -o qc_reports/ -t "$THREADS"

  # Step 3: Adapter & Quality Trimming
  fastp \
    -i "raw_data/${S}_1.fastq.gz" -I "raw_data/${S}_2.fastq.gz" \
    -o "trimmed/${S}_1.trimmed.fastq.gz" -O "trimmed/${S}_2.trimmed.fastq.gz" \
    -q 20 -l 36 --detect_adapter_for_pe \
    -h "qc_reports/${S}_fastp.html" -j "qc_reports/${S}_fastp.json" \
    -w "$THREADS"

  # Steps 5-7: BWA-MEM Alignment, SAM->BAM, Coordinate Sorting & Indexing
  bwa mem -t "$THREADS" \
    -R "@RG\tID:${S}\tSM:${S}\tPL:ILLUMINA" \
    "$REF" \
    "trimmed/${S}_1.trimmed.fastq.gz" "trimmed/${S}_2.trimmed.fastq.gz" \
    | samtools view -@ "$THREADS" -b - \
    | samtools sort -@ "$THREADS" -o "aligned/${S}.sorted.bam" -
  samtools index "aligned/${S}.sorted.bam"
  samtools flagstat "aligned/${S}.sorted.bam" > "qc_reports/${S}_flagstat.txt"

  # Steps 8-9: Haploid Variant Calling & Stats
  bcftools mpileup -Ou -f "$REF" "aligned/${S}.sorted.bam" \
    | bcftools call --ploidy 1 -mv -Oz -o "variants/${S}.raw.vcf.gz"
  bcftools index -f "variants/${S}.raw.vcf.gz"
  bcftools stats "variants/${S}.raw.vcf.gz" > "qc_reports/${S}_raw_vcf_stats.txt"

  # Step 10: Variant Filtering (QUAL >= 30, DP >= 10)
  bcftools filter -i 'QUAL>=30 && INFO/DP>=10' \
    -Oz -o "variants/${S}.filtered.vcf.gz" "variants/${S}.raw.vcf.gz"
  bcftools index -f "variants/${S}.filtered.vcf.gz"

  # Step 11: Functional Annotation with SnpEff
  $SNPEFF ann \
    -c snpeff_db/snpEff.config \
    -dataDir "$PWD/snpeff_db/data" \
    -stats "qc_reports/${S}_snpeff.html" \
    REL606 "variants/${S}.filtered.vcf.gz" \
    > "variants/${S}.annotated.vcf"
  bgzip -f "variants/${S}.annotated.vcf"
  bcftools index -f "variants/${S}.annotated.vcf.gz"

  # Step 12: Impact Prioritization & Tabular Export
  zcat "variants/${S}.annotated.vcf.gz" \
    | grep -E '^#|\|HIGH\||\|MODERATE\|' \
    > "variants/${S}.prioritized.vcf"

  $SNPSIFT extractFields "variants/${S}.prioritized.vcf" \
    CHROM POS REF ALT QUAL DP "ANN[0].GENE" "ANN[0].EFFECT" "ANN[0].IMPACT" "ANN[0].HGVS_P" \
    > "reports/${S}_impact_variants.tsv"

  RAW=$(bcftools view -H "variants/${S}.raw.vcf.gz" | wc -l)
  FILT=$(bcftools view -H "variants/${S}.filtered.vcf.gz" | wc -l)
  SNPS=$(bcftools view -H -v snps "variants/${S}.filtered.vcf.gz" | wc -l)
  INDELS=$(bcftools view -H -v indels "variants/${S}.filtered.vcf.gz" | wc -l)
  IMP=$(awk '!/^#/' "variants/${S}.prioritized.vcf" | wc -l)

  echo -e "${S}\t${RAW}\t${FILT}\t${SNPS}\t${INDELS}\t${IMP}" >> reports/ltee_summary.tsv
done

column -t -s $'\t' reports/ltee_summary.tsv
