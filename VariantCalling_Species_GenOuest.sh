#!/bin/bash
#SBATCH --ntasks=1
#SBATCH --mem 500GB
#SBATCH --cpus-per-task=50


# This pipeline is used for the variant calling of whole genome short read sequences in comparison to the reference genome of the the corresponding species.
# It is the last script of a pipeline serie made of 6 different pipelines used for genomic analyses from checking the quality of genomic sequences to trimming, mapping, and finally variant calling.

# Reference for Bcftools : 
# Danecek, Petr, et al. « Twelve Years of SAMtools and BCFtools ». GigaScience, vol. 10, no 2, janvier 2021, p. giab008. DOI.org (Crossref), https://doi.org/10.1093/gigascience/giab008. 


# To store the species in a variable. $1 has to be defined when launching the pipeline with the species name.
SPECIES=$1

# In order to launch the pipeline :
# sbatch VariantCalling_Species_GenOuest.sh Phoebe --job-name=pipeline_bioinfo_Phoebe -A phenolep ($1 = Phoebe)

# To verify that an argument has be associated with $1 = species
if [ -z "$SPECIES" ]; then
    echo "Usage: sbatch pipeline_species.sh [$SPECIES]"
    exit 1
fi

echo "Running pipeline for species : [$SPECIES]"


# ========================= #
# ==== Variant calling ==== #
# ========================= # 


# 1) Tools loading

echo "[`date`] Step 1 : Tools loading"

# Load the required programs and packages for GenOuest : 

source /local/env/envconda.sh
conda activate /home/genouest/cnrs_umr5175/abourgois/conda_env/bcftools_samtools


echo "[`date`] Step 1 : done"


# 2) Paths definition

echo "[`date`] Step 2 : Paths definition"

InputFolderPath_VarCall="/projects/phenolep/${SPECIES}/Mapping/RM_PCR_Duplicate"
OutputFolderPath_VarCall="/projects/phenolep/${SPECIES}/Mapping/RM_PCR_Duplicate/variant_calling"
REF=$(ls /projects/phenolep/${SPECIES}/Genome_ref/*.fa \
          /projects/phenolep/${SPECIES}/Genome_ref/*.fna 2>/dev/null | head -n 1)

# === Folder creation if necessary ===
mkdir -p $OutputFolderPath_VarCall

# Checking if the paths were found
if [ ! -d "$InputFolderPath_VarCall" ] || \
   [ ! -d "$OutputFolderPath_VarCall" ] || \
   ! compgen -G "$REF" > /dev/null; then
    echo "❌ Paths not found --> Script interruption"
    exit 1
else
    echo "✅ Paths were correctly established"
fi


# 2b) TMPDIR
export TMPDIR=/projects/phenolep/tmp
mkdir -p $TMPDIR

echo "[`date`] Étape 2 : done"


# 3) BAM list

echo "[`date`] Étape 3 : BAM list"

ls ${InputFolderPath_VarCall}/*.bam > ${OutputFolderPath_VarCall}/List_Sample.txt

# To check if the BAM list was correctly created
if [ ! -s "${OutputFolderPath_VarCall}/List_Sample.txt" ]; then
    echo "❌ BAM list was not created --> Script interruption"
else
    echo "✅ BAM list has been created successfully"
fi

echo "[`date`] Étape 3 : done"

# 4) Variant calling (mpileup + call)

echo "[`date`] Étape 4 : Variant calling - SNPs - bcftools mpileup"

bcftools mpileup \
  --threads 20 \
  -a FORMAT/AD,FORMAT/DP,FORMAT/ADF,FORMAT/ADR,INFO/AD \
  -q 30 --min-BQ 20 \
  -b ${OutputFolderPath_VarCall}/List_Sample.txt \
  -f ${REF} -Ou \
| bcftools call --threads 20 -m -A -a FORMAT/GQ,FORMAT/GP -Ob \
  -o $OutputFolderPath_VarCall/variant_calling_all.bcf

# To check if the variant calling has been correctly done
if [ ! -f "$OutputFolderPath_VarCall/variant_calling_all.bcf" ]; then
    echo "❌ Variant calling was not done successfully --> Script interruption"
else
    echo "✅ Variant calling has been done successfully"
fi 

echo "[`date`] Étape 4 : done"

# 5) Sorting and normalisation

echo "[`date`] Étape 5 : Sorting and normalisation"

# Sort
bcftools sort -T $TMPDIR -Ob \
  -o $OutputFolderPath_VarCall/variant_calling_all.sorted.bcf \
  $OutputFolderPath_VarCall/variant_calling_all.bcf

# Norm

# A) split multiallelics -> intermediate output
bcftools norm -m -both -f ${REF} -Ob \
  -o ${OutputFolderPath_VarCall}/variant_calling_all.split.bcf \
  ${OutputFolderPath_VarCall}/variant_calling_all.sorted.bcf

# B) delete duplicates -> final normalized bcf
bcftools norm -d both -f ${REF} -Ob \
  -o ${OutputFolderPath_VarCall}/variant_calling_all.norm.bcf \
  ${OutputFolderPath_VarCall}/variant_calling_all.split.bcf
  
# Index
bcftools index $OutputFolderPath_VarCall/variant_calling_all.norm.bcf

# Saving
NormFolderPath_VarCall="${OutputFolderPath_VarCall}/vcf_call_normalized"
mkdir -p $NormFolderPath_VarCall
cp $OutputFolderPath_VarCall/variant_calling_all.norm.bcf* $NormFolderPath_VarCall/


if [ ! -f "$OutputFolderPath_VarCall/variant_calling_all.norm.bcf" ] || \
   [ ! -f "$OutputFolderPath_VarCall/variant_calling_all.split.bcf" ] || \
   [ ! -f "$OutputFolderPath_VarCall/variant_calling_all.norm.bcf" ]; then
    echo "❌ Sorting and normalisation failed --> Script interruption"
    exit 1
else
    echo "✅ Sorting and normalisation have been done successfully."
fi

echo "[`date`] Étape 5 : done"


# 6) Filtering

echo "[`date`] Étape 6 : Filtering"

# 6a) SNP invariant and variant position

mkdir -p $OutputFolderPath_VarCall/filtered_for_ARG

echo "[`date`] Étape 6a : Filtering for ARG"

bcftools filter -Ou -g 5:indel,other \
  -i 'FORMAT/DP>=3 && GQ>=10 && MQ>=30 && F_MISSING<=0.1' \
  $OutputFolderPath_VarCall/variant_calling_all.norm.bcf \
| bcftools view --threads 20 -M 2 -V indels,other,mnps -Ob \
  -o $OutputFolderPath_VarCall/filtered_for_ARG/variant_calling_filtered_for_ARG.bcf

bcftools index $OutputFolderPath_VarCall/filtered_for_ARG/variant_calling_filtered_for_ARG.bcf

# To check if the ARG filter has worked
if [ ! -s "$OutputFolderPath_VarCall/filtered_for_ARG/variant_calling_filtered_for_ARG.bcf" ]; then
    echo "❌ ARG filtered BCF was not created --> Script interruption"
    exit 1
else
    echo "✅ ARG filtered BCF was successfully created"
fi

# 6b) SNP + INDEL permissive

echo "[`date`] Étape 6b : Filtering all"

bcftools view \
  --threads 20 -M 2 \
  -i 'QUAL>=30 && MQ>=40 && FORMAT/DP>=4 && N_ALT=1 && F_MISSING<=0.1 && AC>0 && AC<AN' \
  -Ob -o $OutputFolderPath_VarCall/variant_calling_all.filtered.bcf \
  $OutputFolderPath_VarCall/variant_calling_all.norm.bcf

bcftools index $OutputFolderPath_VarCall/variant_calling_all.filtered.bcf

# To check if the SNP + INDEL filter has worked
if [ ! -s "$OutputFolderPath_VarCall/variant_calling_all.filtered.bcf" ]; then
    echo "❌ SNP + INDEL filtered BCF was not created --> Script interruption"
    exit 1
else
    echo "✅ SNP + INDEL filtered BCF was successfully created"
fi

# 6c) SNP only, intermediate genetic filtering

echo "[`date`] Étape 6c : Filtering SNP only"

bcftools view --threads 20 -v snps -M 2 \
  -i 'AC>0 && AC<AN && N_ALT=1 && QUAL>=30 && MQ>=40 && FORMAT/DP>=4 && FORMAT/AD[0:0]+FORMAT/AD[0:1]>=4 && FORMAT/AD[0:1]/(FORMAT/AD[0:0]+FORMAT/AD[0:1])>=0.15 && F_MISSING<=0.1' \
  -Ob -o $OutputFolderPath_VarCall/variant_calling_snp_only.filtered.bcf \
  $OutputFolderPath_VarCall/variant_calling_all.norm.bcf

bcftools index $OutputFolderPath_VarCall/variant_calling_snp_only.filtered.bcf

# To check if the SNP-only filter has worked
if [ ! -s "$OutputFolderPath_VarCall/variant_calling_snp_only.filtered.bcf" ]; then
    echo "❌ SNP-only filtered BCF was not created --> Script interruption"
    exit 1
else
    echo "✅ SNP-only filtered BCF was successfully created"
fi

echo "[`date`] Étape 6 : done"


# 7) Statistics and reports

echo "[`date`] Étape 7 : Statistics"

mkdir -p $OutputFolderPath_VarCall/Report_for_ARGs
mkdir -p $OutputFolderPath_VarCall/Report_all
mkdir -p $OutputFolderPath_VarCall/Report_snp_only

#### ARGS ####
bcftools stats --threads 20 -s "-" --fasta-ref ${REF} \
  $OutputFolderPath_VarCall/filtered_for_ARG/variant_calling_filtered_for_ARG.bcf \
  > $OutputFolderPath_VarCall/filtered_for_ARG/variant_calling_filtered_for_ARG.stats.txt


#### ALL ####
bcftools stats --threads 20 -s "-" --fasta-ref ${REF} \
  $OutputFolderPath_VarCall/variant_calling_all.filtered.bcf \
  > $OutputFolderPath_VarCall/variant_calling_all.filtered.stats.txt


#### SNP-only ####
bcftools stats --threads 20 -s "-" --fasta-ref ${REF} \
  $OutputFolderPath_VarCall/variant_calling_snp_only.filtered.bcf \
  > $OutputFolderPath_VarCall/variant_calling_snp_only.filtered.stats.txt


# To check if statistics were correctly generated
if [ ! -f "$OutputFolderPath_VarCall/filtered_for_ARG/variant_calling_filtered_for_ARG.stats.txt" ] || \
   [ ! -f "$OutputFolderPath_VarCall/variant_calling_all.filtered.stats.txt" ] || \
   [ ! -f "$OutputFolderPath_VarCall/variant_calling_snp_only.filtered.stats.txt" ]; then
    echo "❌ Stats were not generated --> Script interruption"
    exit 1
else
    echo "✅ Stats successfully generated."
fi

echo "[`date`] Étape 7 : done"


# All of the scritps of this pipeline have been runned.
