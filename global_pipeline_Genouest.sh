#!/bin/bash  

SPECIES=$1

N=$(($(ls /shared/ifbstor1/projects/phenolep/${SPECIES}/Fastq/*R1_001.fastq.gz | wc -l) - 1))
# give the number of individuals, "-1" because --array start from 0
# remplace to the path to your SPECIES folder, with a Fastq repertory where your Fastq are stored

SCRIPT_DIR="/shared/ifbstor1/projects/phenolep/${SPECIES}/script_genomic"  # remplace by the folder where you download all the individual scripts (Fastqc, Raw_MultiQC, Trimming, Trim_MultiQC, Mapping and VariantCalling)

job1=$(sbatch --job-name=fastqc_${SPECIES} --array=0-${N}%3 ${SCRIPT_DIR}/Initial_FASTQC_Species_IFB.sh ${SPECIES} | awk '{print $4}')
echo "Job1 Initial FASTQC: $job1"

job2=$(sbatch --dependency=afterok:$job1 --job-name=MultiQC_raw_${SPECIES} ${SCRIPT_DIR}/MultiQC_raw_Species_IFB.sh ${SPECIES} | awk '{print $4}')
echo "Job2 Raw MultiQC: $job2"

job3=$(sbatch --dependency=afterok:$job2 --job-name=trimming_${SPECIES} --array=0-${N}%3 ${SCRIPT_DIR}/Pipeline_trimming_Species_IFB.sh ${SPECIES} | awk '{print $4}')
echo "Job3 Trimming: $job3"

job4=$(sbatch --dependency=afterok:$job3 --job-name=MultiQC_trim_${SPECIES} ${SCRIPT_DIR}/MultiQC_trim_Species_IFB.sh ${SPECIES} | awk '{print $4}')
echo "Job4 Trim MultiQC: $job4"

job5=$(sbatch --dependency=afterok:$job4 --job-name=mapping_${SPECIES} --array=0-${N}%3 ${SCRIPT_DIR}/Pipeline_mapping_Species_IFB.sh ${SPECIES} | awk '{print $4}')
echo "Job5 Mapping: $job5"

job6=$(sbatch --dependency=afterok:$job5 --job-name=variantcalling_${SPECIES} ${SCRIPT_DIR}/VariantCalling_Species_IFB.sh ${SPECIES} | awk '{print $4}')
echo "Job6 Variant Calling: $job6"


