#!/bin/bash
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=10




# This pipeline is used for trimming whole genome short read sequences
# It is the third script of a pipeline serie made of 6 different pipelines used for genomic analyses from checking the quality of genomic sequences to trimming, mapping, and finally variant calling.
# The other pipelines are named : 4 - "MultiQC_trim_Species_GenOuest.sh" (for check the quality of redas after trimming)
#                                 5 - "Pipeline_mapping_Species_GenOuest.sh" (for mapping of reads along the reference genome)
#                                 6 - "VariantCalling_Species_GenOuest.sh" (for variant calling)


# Before launching this pipeline, fastq files quality must have been verified by launching the first of the three pipelines.

# Reference for Fastp : 
# Chen, Shifu, et al. « Fastp: An Ultra-Fast All-in-One FASTQ Preprocessor ». Bioinformatics, vol. 34, no 17, septembre 2018, p. i884‑90. DOI.org (Crossref), https://doi.org/10.1093/bioinformatics/bty560. 


# To store the species in a variable. $1 has to be defined when launching the pipeline with the species name
SPECIES=$1

# In order to launch this pipeline only: 
# sbatch Pipeline_trimming_Species_GenOuest.sh SPECIES --job-name=pipeline_trimming_SPECIES
# ($1 = SPECIES)
# Replace "SPECIES" by the name of your species folder

# To verify that an argument has be associated with $1 = species

if [ -z "$SPECIES" ]; then
    echo "Usage: sbatch pipeline_species.sh [$SPECIES]"
    exit 1
fi

echo "Running pipeline for species : [$SPECIES]"



# ====================== #
# === Trimming FASTP === #
# ====================== # 


# === Loading of the environments ===

# Load the required programs and packages for GenOuest :

. /local/env/envconda.sh
conda activate ~/conda_env/fastp_fastqc_env


# === Paths definition ===

InputFolderPath_Trimming="/projects/phenolep/${SPECIES}/Fastq"
OutputFolderPath_Trimming="/projects/phenolep/${SPECIES}/Trimming"
FastpJsonFolder="$OutputFolderPath_Trimming/Fastp_json"
FastpHtmlFolder="$OutputFolderPath_Trimming/Fastp_html"
FastqcFolder="$OutputFolderPath_Trimming/Fastqc_trim"


# === Folders creation if necessary ===


mkdir -p "$OutputFolderPath_Trimming" "$FastpJsonFolder" "$FastpHtmlFolder" "$FastqcFolder"

if [ ! -d "$OutputFolderPath_Trimming" ] || \
   [ ! -d "$FastpJsonFolder" ] || \
   [ ! -d "$FastpHtmlFolder" ] || \
   [ ! -d "$FastqcFolder" ]; then

    echo "❌ Paths not found (OutputFolderPath_Trimming, FastpJsonFolder, FastpHtmlFolder, FastqcFolder) --> Script interruption"
    exit 1

else
    echo "✅ Paths were correctly established"
fi


# === Samples list ===


SAMPLES=($(find "$InputFolderPath_Trimming"/*.fastq* -type f | awk -F "/" '{print $NF}' | sed -e 's/_R[12]_001.fastq.gz//g' | sort | uniq))
SAMPLE="${SAMPLES[$SLURM_ARRAY_TASK_ID]}"


# === FASTP ===


echo "[$SAMPLE] Launching of fastp..."

fastp \
  -i "$InputFolderPath_Trimming/${SAMPLE}_R1_001.fastq.gz" \
  -I "$InputFolderPath_Trimming/${SAMPLE}_R2_001.fastq.gz" \
  -o "$OutputFolderPath_Trimming/${SAMPLE}_R1_001_trim.fastq.gz" \
  -O "$OutputFolderPath_Trimming/${SAMPLE}_R2_001_trim.fastq.gz" \
  --detect_adapter_for_pe -f 18 -F 18 --cut_right 25 --cut_window_size 5 --trim_poly_g -l 50 --dont_overwrite \
  --json "$FastpJsonFolder/${SAMPLE}.fastp.json" \
  --html "$FastpHtmlFolder/${SAMPLE}.fastp.html"

if [ ! -f "$OutputFolderPath_Trimming/${SAMPLE}_R1_001_trim.fastq.gz" ] || \
   [ ! -f "$OutputFolderPath_Trimming/${SAMPLE}_R2_001_trim.fastq.gz" ] || \
   [ ! -f "$FastpJsonFolder/${SAMPLE}.fastp.json" ] || \
   [ ! -f "$FastpHtmlFolder/${SAMPLE}.fastp.html" ]; then
    echo "❌ [$SAMPLE] fastp did not work correctly --> Script interruption"
else
    echo "✅ [$SAMPLE] fastp achieved."
fi

# === FASTQC ===

# A second run of fastqc et multiqc on trimming reads

echo "[$SAMPLE] Launching fastqc on trimming reads."

fastqc -o "$FastqcFolder" "$OutputFolderPath_Trimming/${SAMPLE}_R1_001_trim.fastq.gz"
fastqc -o "$FastqcFolder" "$OutputFolderPath_Trimming/${SAMPLE}_R2_001_trim.fastq.gz"

# === Check FASTQC output ===

if [ ! -f "$FastqcFolder/${SAMPLE}_R1_001_trim_fastqc.html" ] || \
   [ ! -f "$FastqcFolder/${SAMPLE}_R2_001_trim_fastqc.html" ] || \
   [ ! -f "$FastqcFolder/${SAMPLE}_R1_001_trim_fastqc.zip" ] || \
   [ ! -f "$FastqcFolder/${SAMPLE}_R2_001_trim_fastqc.zip" ]; then
    echo "❌ [$SAMPLE] fastqc did not work correctly --> Script interruption"

else
    echo "✅ [$SAMPLE] fastqc achieved."
fi

conda deactivate


