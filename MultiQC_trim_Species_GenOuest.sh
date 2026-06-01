#!/bin/bash
#SBATCH --ntasks=1

# for more details about the fastqc, see the script "Initail_FASTQC_Species_GenOuest.sh"


# This pipeline is used to make a report from the fastqc files after trimming with Multiqc
# for more details about the fastqc, see the script "Initail_FASTQC_Species_GenOuest.sh"
# It is the fourth script of a pipeline serie made of 6 different pipelines used for genomic analyses from checking the quality of genomic sequences to trimming, mapping, and finally variant calling.
# The other pipelines are named : 5 - "Pipeline_mapping_Species_GenOuest.sh" (for mapping of reads along the reference genome)
#                                 6 - "VariantCalling_Species_GenOuest.sh" (for variant calling)


# Reference for Multiqc : 
# Ewels, Philip, et al. « MultiQC: Summarize Analysis Results for Multiple Tools and Samples in a Single Report ». Bioinformatics, vol. 32, no 19, octobre 2016, p. 3047‑48. DOI.org (Crossref), https://doi.org/10.1093/bioinformatics/btw354. 


# To run the multiqc, run the lines below :


# === Environments loading ===

# == Load the required programs and packages for GenOuest : 

. /softs/local/env/envmultiqc-1.8.sh

# === Paths definition ===

SPECIES=$1 
InputFolderPath="/projects/phenolep/${SPECIES}/Trimming/Fastqc_trim"
OutputFolderPath="/projects/phenolep/${SPECIES}/Trimming/Fastqc_trim/MultiQC_report"

mkdir -p "$OutputFolderPath"

if [ ! -d "$InputFolderPath" ] || \
   [ ! -d "$OutputFolderPath" ]; then
    echo "❌ Paths not found --> Script interruption"
else
    echo "✅ Paths were correctly found"
fi

# === MULTIQC ===

echo "Lancement de MultiQC sur les résultats FastQC..."

multiqc "$InputFolderPath" -o "$OutputFolderPath" --filename "report_fastq_trim_after_fastp_${SPECIES}"

if [ ! -f "$InputFolderPath/report_fastq_trim__after_fastp_${SPECIES}" ]; then
    echo "❌ Multiqc did not work correctly --> Script interruption"
else
    echo "✅ MultiQC completed. The report is available in $OutputFolderPath/report_fastq_trim_after_fastp_${SPECIES}.html"
fi

conda deactivate

