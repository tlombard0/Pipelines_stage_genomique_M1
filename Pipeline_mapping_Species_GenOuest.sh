#!/bin/bash
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=10


# This pipeline is used for mapping whole genome short read sequences on a reference genome of the corresponding species.
# It is the fifth script of a pipeline serie made of 6 different pipelines used for genomic analyses from checking the quality of genomic sequences to trimming, mapping, and finally variant calling.
# The last pipeline is named : 6 - "VariantCalling_Species_GenOuest.sh" (for variant calling)

# If this pipeline is launched for the first time, the reference script will have to be indexed at the beginning of the mapping (see for the #lines).

# Reference for bwa-mem, GATK and Samtools : 
# Li, Heng. « Aligning sequence reads, clone sequences and assembly contigs with BWA-MEM ». Version 2, arXiv, 2013. DOI.org (Datacite), https://doi.org/10.48550/ARXIV.1303.3997. 
# McKenna, Aaron, et al. « The Genome Analysis Toolkit: A MapReduce Framework for Analyzing next-Generation DNA Sequencing Data ». Genome Research, vol. 20, no 9, septembre 2010, p. 1297‑303. DOI.org (Crossref), https://doi.org/10.1101/gr.107524.110. 
# Danecek, Petr, et al. « Twelve Years of SAMtools and BCFtools ». GigaScience, vol. 10, no 2, janvier 2021, p. giab008. DOI.org (Crossref), https://doi.org/10.1093/gigascience/giab008. 


# ===================== #
# ==== Mapping BWA ==== #
# ===================== # 

echo "Mapping is beginning..."

# Load the required programs and packages

. /local/env/envconda.sh
conda activate ~/conda_env/gatk_samtools_bwa

# === New paths definition ===

# To store the species in a variable. $1 has to be defined when launching the pipeline with the species name
SPECIES=$1

InputFolderPath_Mapping="/projects/phenolep/${SPECIES}/Trimming"
OutputFolderPath_Mapping="/projects/phenolep/${SPECIES}/Mapping"
ref=$(ls /projects/phenolep/${SPECIES}/Genome_ref/*.fa \
          /projects/phenolep/${SPECIES}/Genome_ref/*.fna 2>/dev/null | head -n 1)

# or .fna depending of your reference genome

mkdir -p "$OutputFolderPath_Mapping"

if [ ! -d "$InputFolderPath_Mapping" ] || \
   [ ! -d "$OutputFolderPath_Mapping" ] || \
   ! compgen -G "$ref" > /dev/null; then
    echo "❌ Paths not found (InputFolderPath_Mapping, OutputFolderPath_Mapping, ref) --> Script interruption"
    exit 1
else
    echo "✅ Paths were correctly established."
fi

# Reference genome indexing. It is necesary to index it for when launching the pipeline for the first time

# if zipped : gunzip $ref
# bwa index $ref
# samtools faidx $ref

# === Samples list ===

SAMPLES=($(find "$InputFolderPath_Mapping"/*.fastq* -type f | awk -F "/" '{print $NF}' | sed -E 's/_R[12].*trim.*\.fastq.gz//g' | sort | uniq))
SAMPLE="${SAMPLES[$SLURM_ARRAY_TASK_ID]}"

# === Input reads ===

R1=$(ls "$InputFolderPath_Mapping/${SAMPLE}"*R1*.fastq* )
R2=$(ls "$InputFolderPath_Mapping/${SAMPLE}"*R2*.fastq* )

# Check reads existence
if [ ! -f "$R1" ] || [ ! -f "$R2" ]; then
    echo "❌ [$SAMPLE] Input reads not found (R1 or R2) --> Script interruption"
    exit 1
else
    echo "✅ [$SAMPLE] Input reads found"
fi

# === BWA Mapping ===

bwa mem -t 10 -M -R "@RG\tID:${SAMPLE}\tSM:${SAMPLE}" -a $ref $R1 $R2 | samtools view -b - | samtools sort -@ 10 -o $OutputFolderPath_Mapping/${SAMPLE}_mapped_sorted.bam; 

# Check BAM creation
if [ ! -f "$OutputFolderPath_Mapping/${SAMPLE}_mapped_sorted.bam" ]; then
    echo "❌ [$SAMPLE] BAM file not created --> Script interruption"
    exit 1
fi

samtools index -@ 10 $OutputFolderPath_Mapping/${SAMPLE}_mapped_sorted.bam;

# Check index
if [ ! -f "$OutputFolderPath_Mapping/${SAMPLE}_mapped_sorted.bam.bai" ]; then
    echo "❌ [$SAMPLE] BAM index not created --> Script interruption"
    exit 1
else
    echo "✅ [$SAMPLE] Mapping and indexing achieved"
fi

# Mark duplicates with picard tools

echo "Duplicates marking with picard tools"

OutputFolderPath_NoDuplicate="/projects/phenolep/${SPECIES}/Mapping/RM_PCR_Duplicate"
mkdir -p $OutputFolderPath_NoDuplicate

if [ ! -d "$OutputFolderPath_NoDuplicate" ]; then
    echo "❌ Output path for marked duplicates not found (OutputFolderPath_NoDuplicate) --> Script interruption"
    exit 1
else echo "✅ Output folder for marked duplicates found"
fi

gatk MarkDuplicates -I $OutputFolderPath_Mapping/${SAMPLE}_mapped_sorted.bam -O $OutputFolderPath_NoDuplicate/${SAMPLE}_mapped_dedup.bam -M $OutputFolderPath_NoDuplicate/${SAMPLE}_metric.txt --REMOVE_DUPLICATES false

# Check MarkDuplicates output
if [ ! -f "$OutputFolderPath_NoDuplicate/${SAMPLE}_mapped_dedup.bam" ] || \
   [ ! -f "$OutputFolderPath_NoDuplicate/${SAMPLE}_metric.txt" ]; then

    echo "❌ [$SAMPLE] MarkDuplicates failed --> Script interruption"
    exit 1
fi

# sort bam with samtools
samtools sort -O BAM -@ 10 -o $OutputFolderPath_NoDuplicate/${SAMPLE}_mapped_dedup_sorted.bam $OutputFolderPath_NoDuplicate/${SAMPLE}_mapped_dedup.bam
if [ ! -f "$OutputFolderPath_NoDuplicate/${SAMPLE}_mapped_dedup_sorted.bam" ]; then
    echo "❌ [$SAMPLE] BAM sorting failed --> Script interruption"
    exit 1
fi
# index bam with samtools
samtools index -@ 10 $OutputFolderPath_NoDuplicate/${SAMPLE}_mapped_dedup_sorted.bam
if [ ! -f "$OutputFolderPath_NoDuplicate/${SAMPLE}_mapped_dedup_sorted.bam.bai" ]; then
    echo "❌ [$SAMPLE] BAM indexing failed --> Script interruption"
    exit 1
else
    echo "✅ [$SAMPLE] Duplicate marking, sorting and indexing achieved"
fi

rm $OutputFolderPath_NoDuplicate/${SAMPLE}_mapped_dedup.bam

# Calculation of mapping statistics before PCR duplicates suppression (with duplicates) :

# === CONFIGURATION ===

echo "Calculation of mapping statistics before PCR duplicates suppression..."

SAMPLE_PATH_DUPLICATE="$OutputFolderPath_Mapping/${SAMPLE}_mapped_sorted.bam"

if [ ! -f "$SAMPLE_PATH_DUPLICATE" ]; then
    echo "❌ Duplicated .bam file  not found for the sample $SAMPLE"
    exit 1
fi

InputFolderPath_Mapping_with_duplicate=$OutputFolderPath_Mapping
OutputFolderPath_Mapping_with_duplicate="${InputFolderPath_Mapping_with_duplicate}/Stats_mapping"
mkdir -p "$OutputFolderPath_Mapping_with_duplicate" 

if [ ! -d "$InputFolderPath_Mapping_with_duplicate" ] || \
   [ ! -d "$OutputFolderPath_Mapping_with_duplicate" ]; then

    echo "❌ Paths not found (OutputFolderPath_NoDuplicate) --> Script interruption"
    exit 1
else echo "✅ Paths found"
fi


csv_output_duplicate="${OutputFolderPath_Mapping_with_duplicate}/mapping_stats_mapped_${SPECIES}_duplicate_all.csv"
lockfile_duplicate="${OutputFolderPath_Mapping_with_duplicate}/mapping_stats_mapped_${SPECIES}_duplicate_all.lock"


# name = basename without suffix
name="${SAMPLE}"


echo "➡ File processing : $name (Calculation of statistics before duplicates suppression)"
echo "➡ File : $SAMPLE"
echo "➡ SLURM task : $SLURM_ARRAY_TASK_ID"

# === CSV INITIALISATION (only once) ===

(
    flock -n 200 || exit 1
    if [ ! -f "$csv_output_duplicate" ]; then
        echo "Sample,Total_Reads_Mapped,Paired_Reads_Mapped,%duplicates" > "$csv_output_duplicate"
    fi
) 200>"$lockfile_duplicate"

if [[ ! -f "$csv_output_duplicate" || ! -f "$lockfile_duplicate" ]]; then
    echo "❌ Required files missing:"
    [[ ! -f "$csv_output_duplicate" ]] && echo "   - CSV missing"
    [[ ! -f "$lockfile_duplicate" ]] && echo "   - LOCK missing"
    exit 1
else
    echo "✅ .csv and .lock found"
fi


# === 1️⃣ GLOBAL STATISTICS ===
statsfile_duplicate="${OutputFolderPath_NoDuplicate}/${name}_samtools_stats.txt"
echo "➡ Calculation of global statistics for $name ..."
samtools stats -@ 10 "$SAMPLE_PATH_DUPLICATE" > "$statsfile_duplicate"

# Check stats file creation
if [ ! -s "$statsfile_duplicate" ]; then
    echo "❌ [$name] samtools stats failed --> Script interruption"
    exit 1
fi

# Robust parsing: flagstat pour properly paired / duplicates / total mapped / paired in sequencing
flagstat_out_duplicate=$(samtools flagstat "$SAMPLE_PATH_DUPLICATE")

# Check flagstat output
if [[ -z "$flagstat_out_duplicate" ]]; then
    echo "❌ [$name] samtools flagstat returned empty output --> Script interruption"
    exit 1
fi

# Total reads mapped (ex: "28528122 + 0 mapped (xx.xx% : N/A)")
allreadsmapped_duplicate=$(echo "$flagstat_out_duplicate" | awk '/mapped \(/{ if (!/in total/) { gsub(/\+.*/,"",$1); print $1 } }' | head -n1)

# Paired in sequencing (paired reads number)
pairedreadsmapped_duplicate=$(echo "$flagstat_out_duplicate" | awk -F' ' '/paired in sequencing/ { gsub(/\+.*/,"",$1); print $1 }' | head -n1)

# % duplicates (robust)
duplicates_pct_duplicate=$(echo "$flagstat_out_duplicate" | awk '
  /duplicates/ {
    if (match($0, /\(([0-9]+(\.[0-9]+)?)%/, a)) { print a[1]; next }
    if (match($0, /([0-9]+(\.[0-9]+)?)%/, b)) { print b[1]; next }
    print 0
  }' | head -n1)

# fallback if empty
allreadsmapped_duplicate=${allreadsmapped_duplicate:-0}
pairedreadsmapped_duplicate=${pairedreadsmapped_duplicate:-0}
duplicates_pct_duplicate=${duplicates_pct_duplicate:-0}

# Final check

if [[ "$allreadsmapped_duplicate" -eq 0 && "$pairedreadsmapped_duplicate" -eq 0 ]]; then
    echo "❌ [$name] Parsing of samtools statistics failed --> Script interruption"
    exit 1
else
    echo "✅ [$name] Statistics successfully computed"
fi

# Cleaning (you can keep the file if you want)
rm -f "$statsfile_duplicate"


# === 4️⃣ ADDING TO CSV ===
(
    flock -n 200 || exit 1
    echo "${name},${allreadsmapped_duplicate},${pairedreadsmapped_duplicate},${duplicates_pct_duplicate}" >> "$csv_output_duplicate"
) 200>"$lockfile_duplicate"

# Check that writing worked
if [ $? -ne 0 ]; then
    echo "❌ Writing to CSV failed --> Script interruption"
    exit 1
else
    echo "✅ Statistics successfully added to CSV for $name"
fi

echo "✅ Terminé : $name"


rm $OutputFolderPath_Mapping/${SAMPLE}_mapped_sorted.bam*


echo "➡ File processing : $name (calcul des statistiques après suppression des duplicats)"
echo "➡ File : $SAMPLE"
echo "➡ SLURM task : $SLURM_ARRAY_TASK_ID"

# Calculation of mapping statistics after PCR duplicates suppression (dedup) :

# === CONFIGURATION ===

samtools view -b -F 1024 \
  $OutputFolderPath_NoDuplicate/${SAMPLE}_mapped_dedup_sorted.bam \
  > $OutputFolderPath_NoDuplicate/${SAMPLE}_mapped_dedup.bam

samtools sort -@ 10 \
  -o $OutputFolderPath_NoDuplicate/${SAMPLE}_mapped_dedup_sorted.bam \
  $OutputFolderPath_NoDuplicate/${SAMPLE}_mapped_dedup.bam

samtools index \
  $OutputFolderPath_NoDuplicate/${SAMPLE}_mapped_dedup_sorted.bam


SAMPLE_PATH_DEDUP="$OutputFolderPath_NoDuplicate/${SAMPLE}_mapped_dedup_sorted.bam"

if [ ! -f "$SAMPLE_PATH_DEDUP" ]; then
    echo "❌ Fichier BAM dédupliqué introuvable pour l'échantillon $SAMPLE"
    exit 1
fi

InputFolderPath_Mapping_dedup="/projects/phenolep/${SPECIES}/Mapping/RM_PCR_Duplicate"
OutputFolderPath_Mapping_dedup="${InputFolderPath_Mapping_dedup}/Stats_mapping"
mkdir -p "$OutputFolderPath_Mapping_dedup" 

csv_output_dedup="${OutputFolderPath_Mapping_dedup}/mapping_stats_mapped_${SPECIES}_dedup_all.csv"
lockfile_dedup="${OutputFolderPath_Mapping_dedup}/mapping_stats_mapped_${SPECIES}_dedup_all.lock"


# name = basename without suffix
name="${SAMPLE}"
echo "➡ Traitement du fichier : $name"
echo "➡ Fichier : $SAMPLE"
echo "➡ Tâche SLURM : $SLURM_ARRAY_TASK_ID"

# === CSV INITIALISATION (only once) ===
(
    flock -n 200 || exit 1
    if [ ! -f "$csv_output_dedup" ]; then
        echo "Sample,Genome_Coverage(%),Mean_Cov_Obs_Pos,Mean_Cov_All_Pos,Breadth_Coverage(%),Total_Reads_Mapped,Paired_Reads_Mapped,%properly_paired,%duplicates,MAPQ>=0,MAPQ>0,MAPQ>9,MAPQ>19,MAPQ>=25,MAPQ>29" > "$csv_output_dedup"
    fi
) 200>"$lockfile_dedup"

if [[ ! -f "$csv_output_dedup" || ! -f "$lockfile_dedup" ]]; then
    echo "❌ Required files missing:"
    [[ ! -f "$csv_output_dedup" ]] && echo "   - CSV missing"
    [[ ! -f "$lockfile_dedup" ]] && echo "   - LOCK missing"
    exit 1
else
    echo "✅ .csv and .lock found"
fi

# === 1️⃣ GLOBAL STATISTICS ===
statsfile="${OutputFolderPath_Mapping_dedup}/${name}_samtools_stats.txt"
echo "➡ Calculation of global statistics for $name ..."
samtools stats -@ 10 "$SAMPLE_PATH_DEDUP" > "$statsfile"

# Check stats file creation
if [ ! -s "$statsfile" ]; then
    echo "❌ [$name] samtools stats failed --> Script interruption"
    exit 1
fi

# Genome coverage
genome_coverage=$(samtools coverage "$SAMPLE_PATH_DEDUP" | awk 'NR==2 {print $6}')

if [[ -z "$genome_coverage" ]]; then
    echo "❌ [$name] genome coverage calculation failed"
    exit 1
fi

# Robust parsing: flagstat pour properly paired / duplicates / total mapped / paired in sequencing
flagstat_out=$(samtools flagstat "$SAMPLE_PATH_DEDUP")

if [[ -z "$flagstat_out" ]]; then
    echo "❌ [$name] samtools flagstat returned empty output --> Script interruption"
    exit 1
fi

# Total reads mapped (ex: "28528122 + 0 mapped (xx.xx% : N/A)")
allreadsmapped=$(echo "$flagstat_out" | awk '/mapped \(/{ if (!/in total/) { gsub(/\+.*/,"",$1); print $1 } }' | head -n1)

# Paired in sequencing (paired reads number)
pairedreadsmapped=$(echo "$flagstat_out" | awk -F' ' '/paired in sequencing/ { gsub(/\+.*/,"",$1); print $1 }' | head -n1)

# % properly paired (robust)
properly_paired_pct=$(echo "$flagstat_out" | awk '
  /properly paired/ {
    if (match($0, /\(([0-9]+(\.[0-9]+)?)%/, a)) { print a[1]; next }
    if (match($0, /([0-9]+(\.[0-9]+)?)%/, b)) { print b[1]; next }
    print 0
  }' | head -n1)

# % duplicates (robust)
duplicates_pct=$(echo "$flagstat_out" | awk '
  /duplicates/ {
    if (match($0, /\(([0-9]+(\.[0-9]+)?)%/, a)) { print a[1]; next }
    if (match($0, /([0-9]+(\.[0-9]+)?)%/, b)) { print b[1]; next }
    print 0
  }' | head -n1)

# fallback if empty
allreadsmapped=${allreadsmapped:-0}
pairedreadsmapped=${pairedreadsmapped:-0}
properly_paired_pct=${properly_paired_pct:-0}
duplicates_pct=${duplicates_pct:-0}

if [[ "$allreadsmapped" -eq 0 && "$pairedreadsmapped" -eq 0 ]]; then
    echo "❌ [$name] Statistics parsing failed --> Script interruption"
    exit 1
else
    echo "✅ [$name] Statistics successfully computed"
fi

# Cleaning (you can keep the file if you want)
rm -f "$statsfile"


# === 2️⃣ COVERAGE ===
meandepthfile="${OutputFolderPath_Mapping_dedup}/${name}_depth.txt"
echo "➡ Calculation of depth for $name ..."
samtools depth -a -@ 10 "$SAMPLE_PATH_DEDUP" > "$meandepthfile"

# Check depth file creation
if [ ! -s "$meandepthfile" ]; then
    echo "❌ [$name] samtools depth failed or produced empty file --> Script interruption"
    exit 1
fi

mean_cov_all=$(awk '{c++; s+=$3} END { if (c>0) printf "%.6f", s/c; else print 0 }' "$meandepthfile")
# mean_cov_obs = mean on observed positions (no zero)
mean_cov_obs=$(awk '{ if($3>0){c++; s+=$3}} END { if (c>0) printf "%.6f", s/c; else print 0 }' "$meandepthfile")

breadthcov=$(awk '{total++; if($3>0) seen++} END { if(total>0) printf "%.6f", (seen/total)*100; else print 0 }' "$meandepthfile")

# Final check
if [[ "$mean_cov_all" == 0 && "$breadthcov" == 0 ]]; then
    echo "❌ [$name] Coverage parsing failed --> Script interruption"
    exit 1
else
    echo "✅ [$name] Coverage successfully computed"
fi

rm -f "$meandepthfile"


# === 3️⃣ MAPQ QUALITY ===
echo "➡ MAPQ analysis $name ..."
read mapq0 mapq1 mapq9 mapq19 mapq25 mapq29 <<< $(samtools view -@ 10 "$SAMPLE_PATH_DEDUP" | awk '
{
    mapq=$5
    if (mapq>=0) c0++
    if (mapq>0) c1++
    if (mapq>9) c9++
    if (mapq>19) c19++
    if (mapq>=25) c25++
    if (mapq>29) c29++
}
END {
    print (c0+0), (c1+0), (c9+0), (c19+0), (c25+0), (c29+0)
}')

echo "➡ MAPQ analysis achieved for $name."

# === 4️⃣ ADDING TO CSV ===

echo "Adding $name to the .csv file"

(
    flock -n 200 || exit 1
    echo "${name},${genome_coverage},${mean_cov_obs},${mean_cov_all},${breadthcov},${allreadsmapped},${pairedreadsmapped},${properly_paired_pct},${duplicates_pct},${mapq0},${mapq1},${mapq9},${mapq19},${mapq25},${mapq29}" >> "$csv_output_dedup"
) 200>"$lockfile_dedup"

if [ $? -ne 0 ]; then
    echo "❌ Writing MAPQ stats to CSV failed for $name --> Script interruption"
    exit 1
fi

echo "✅ Done : $name"

# Now, it is possible to run the third and last pipeline called "VariantCalling_Species_GenOuest.sh" in order to do the variant calling.
