#!/bin/bash
#SBATCH --job-name=diffind_PLINK2
#SBATCH --ntasks=1
#SBATCH --mem=16G
#SBATCH --cpus-per-task=4
#SBATCH --output=slurm-%j.out
#SBATCH --error=slurm-%j.err

### Avertissement : ce script a été écrit avec de l'IA et a été ajusté à la main.

# =============================================================================
# Usage : sbatch PLINK2_calcul_indices_structuration_genetique.sh <SPECIES>
# =============================================================================

set -eo pipefail
set -x

# =============================================================================
# Vérification de l'argument SPECIES
# =============================================================================
if [ -z "$1" ]; then
    echo "ERROR: Aucun nom d'espèce fourni."
    echo "Usage : sbatch PLINK2_calcul_indices_structuration_genetique.sh <SPECIES>"
    exit 1
fi

SPECIES=$1

# =============================================================================
# Paths
# =============================================================================
INPUT_DIR="/projects/phenolep/analyses_thibault/${SPECIES}"
OUTPUT_DIR="${INPUT_DIR}/Diff_index"
mkdir -p "$OUTPUT_DIR"

BCF_FILE="${INPUT_DIR}/${SPECIES}_variant_calling_snp_only.filtered.bcf"
CSI_FILE="${INPUT_DIR}/${SPECIES}_variant_calling_snp_only.filtered.bcf.csi"
POPFILE="${INPUT_DIR}/ind_ind_pop_${SPECIES}.txt"
PREFIX="${OUTPUT_DIR}/${SPECIES}_diff"

VCF_TMP="${OUTPUT_DIR}/${SPECIES}_tmp.vcf.gz"
CHR_RENAME="${OUTPUT_DIR}/chr_rename.txt"
PHENOFILE="${OUTPUT_DIR}/${SPECIES}_pop_pheno.txt"

# =============================================================================
# Chargement de l'environnement
# =============================================================================
# set -e désactivé temporairement : conda activate retourne parfois
# un exit code non-nul même en cas de succès
set +e
. /local/env/envconda.sh
conda activate plink_env
set -e

if ! command -v plink2 &>/dev/null; then
    echo "ERROR: plink2 introuvable — conda activate plink_env a échoué."
    exit 1
fi

# =============================================================================
# Vérification des fichiers d'entrée
# =============================================================================
echo "[$(date '+%H:%M:%S')] Vérification des fichiers d'entrée..."

for f in "$BCF_FILE" "$CSI_FILE" "$POPFILE"; do
    if [ ! -f "$f" ]; then
        echo "ERROR: Fichier introuvable : $f"
        exit 1
    fi
done

echo "  OK : BCF, index CSI, populations.txt et plink2 trouvés."

# =============================================================================
# Étape 1a — Génération du fichier de renommage des chromosomes
#
# Préfixe 'scaf_' : évite toute collision avec les noms réservés de PLINK 2
# (chrX, chrY, chrMT) qui déclencheraient des vérifications de sexe/mitochon.
# Les chromosomes sexuels des lépidoptères (Z/W) sont ainsi traités comme
# des scaffolds ordinaires et inclus dans les calculs autosomaux.
# =============================================================================
echo ""
echo "[$(date '+%H:%M:%S')] Étape 1a : Génération du fichier de renommage des chromosomes..."

bcftools view -h "$BCF_FILE" | \
    grep "^##contig" | \
    grep -oP 'ID=\K[^,>]+' | \
    awk '{print $1"\tscaf_"$1}' > "$CHR_RENAME" || true

if [ ! -s "$CHR_RENAME" ]; then
    echo "ERROR: Aucun contig trouvé dans l'en-tête du BCF — fichier de renommage vide."
    exit 1
fi

N_CONTIGS=$(wc -l < "$CHR_RENAME")
echo "  ${N_CONTIGS} contig(s) trouvé(s) — tous renommés avec préfixe 'scaf_'."

# =============================================================================
# Étape 1b — Conversion BCF → VCF.GZ temporaire avec renommage des chromosomes
# =============================================================================
echo ""
echo "[$(date '+%H:%M:%S')] Étape 1b : Conversion BCF → VCF.GZ (avec renommage des chromosomes)..."

bcftools annotate \
    --rename-chrs "$CHR_RENAME" \
    --output-type z \
    --output "$VCF_TMP" \
    "$BCF_FILE"

bcftools index --tbi "$VCF_TMP"

echo "  VCF.GZ temporaire généré : $VCF_TMP"

# =============================================================================
# Étape 1c — Conversion VCF → PLINK2 binary (.pgen/.psam/.pvar)
# =============================================================================
echo ""
echo "[$(date '+%H:%M:%S')] Étape 1c : Conversion VCF → PLINK2 binary..."

plink2 \
    --vcf "$VCF_TMP" \
    --make-pgen \
    --double-id \
    --allow-extra-chr \
    --set-all-var-ids '@:#' \
    --new-id-max-allele-len 10 missing \
    --out "$PREFIX"

if [ ! -f "${PREFIX}.pgen" ]; then
    echo "ERROR: La conversion PLINK2 a échoué — ${PREFIX}.pgen absent."
    echo "       Consulte le log : ${PREFIX}.log"
    rm -f "$VCF_TMP" "${VCF_TMP}.tbi"
    exit 1
fi

rm -f "$VCF_TMP" "${VCF_TMP}.tbi"
echo "  Conversion terminée. Fichiers PLINK2 : ${PREFIX}.pgen/.psam/.pvar"

# =============================================================================
# Étape 1d — Génération du fichier phénotype population pour --loop-cats
# =============================================================================
echo ""
echo "[$(date '+%H:%M:%S')] Étape 1d : Génération du fichier phénotype population..."

echo -e "#FID\tIID\tPOPULATION" > "$PHENOFILE"
awk '{print $1"\t"$2"\t"$3}' "$POPFILE" >> "$PHENOFILE"

echo "  Fichier phénotype généré : $PHENOFILE"

# =============================================================================
# Étape 2 — Fréquences alléliques par population
# =============================================================================
echo ""
echo "[$(date '+%H:%M:%S')] Étape 2 : Fréquences alléliques par population..."

plink2 \
    --pfile "$PREFIX" \
    --pheno "$PHENOFILE" \
    --pheno-name POPULATION \
    --loop-cats POPULATION \
    --freq \
    --allow-extra-chr \
    --out "${PREFIX}_freq_pop"

STRAT_FILE="${PREFIX}_freq_pop.afreq.strat"
echo -e "#CHROM\tID\tREF\tALT\tGROUP\tALT_FREQS\tOBS_CT" > "$STRAT_FILE"

PREFIX_BASENAME=$(basename "${PREFIX}_freq_pop")
PREFIX_DIR=$(dirname "${PREFIX}_freq_pop")

mapfile -t AFREQ_FILES < <(
    find "$PREFIX_DIR" -maxdepth 1 -name "${PREFIX_BASENAME}.*.afreq" -type f | sort
)

if [ "${#AFREQ_FILES[@]}" -eq 0 ]; then
    echo "ERROR: Étape 2 échouée — aucun fichier .afreq par population trouvé."
    exit 1
fi

for f in "${AFREQ_FILES[@]}"; do
    FNAME=$(basename "$f" .afreq)
    POP="${FNAME#${PREFIX_BASENAME}.}"
    awk -v pop="$POP" 'NR>1 {print $1"\t"$2"\t"$3"\t"$4"\t"pop"\t"$5"\t"$6}' "$f" >> "$STRAT_FILE"
done

N_POPS=$(tail -n +2 "$STRAT_FILE" | awk '{print $5}' | sort -u | wc -l)

if [ "$N_POPS" -eq 0 ]; then
    echo "ERROR: Étape 2 échouée — fichier stratifié vide (0 population détectée)."
    exit 1
fi

echo "  Fichier stratifié généré : $STRAT_FILE (${N_POPS} populations)"

# =============================================================================
# Étape 3 — Fréquences alléliques globales
# =============================================================================
echo ""
echo "[$(date '+%H:%M:%S')] Étape 3 : Fréquences alléliques globales..."

plink2 \
    --pfile "$PREFIX" \
    --freq \
    --allow-extra-chr \
    --out "${PREFIX}_freq_global"

if [ ! -f "${PREFIX}_freq_global.afreq" ]; then
    echo "ERROR: Étape 3 échouée — ${PREFIX}_freq_global.afreq absent."
    echo "       Consulte : ${PREFIX}_freq_global.log"
    exit 1
fi

# =============================================================================
# Étape 4 — Hétérozygotie par individu (pour Ho, He, FIS dans R)
#
# Note : --het sur données non prunées en LD peut produire des estimations
# biaisées de F. Si tes données n'ont pas été prunées en amont, envisage
# d'ajouter une étape --indep-pairwise avant ce calcul.
# Agrégation par population via jointure avec POPFILE dans R.
# =============================================================================
echo ""
echo "[$(date '+%H:%M:%S')] Étape 4 : Hétérozygotie par individu..."

plink2 \
    --pfile "$PREFIX" \
    --het \
    --allow-extra-chr \
    --out "${PREFIX}_het"

if [ ! -f "${PREFIX}_het.het" ]; then
    echo "ERROR: Étape 4 échouée — ${PREFIX}_het.het absent."
    echo "       Consulte : ${PREFIX}_het.log"
    exit 1
fi

echo "  Note : Ho, He et FIS par population à calculer dans R via jointure avec POPFILE."

# =============================================================================
# Étape 5 — FST Weir & Cockerham par paire de populations
# =============================================================================
echo ""
echo "[$(date '+%H:%M:%S')] Étape 5 : FST Weir & Cockerham..."

plink2 \
    --pfile "$PREFIX" \
    --pheno "$PHENOFILE" \
    --pheno-name POPULATION \
    --fst POPULATION \
    --allow-extra-chr \
    --out "${PREFIX}_fst"

if [ ! -f "${PREFIX}_fst.fst.summary" ]; then
    echo "ERROR: Étape 5 échouée — ${PREFIX}_fst.fst.summary absent."
    echo "       Consulte : ${PREFIX}_fst.log"
    exit 1
fi

# =============================================================================
# Vérification finale des outputs
# =============================================================================
echo ""
echo "[$(date '+%H:%M:%S')] Vérification finale des fichiers de sortie..."

MISSING=0
for f in \
    "${PREFIX}.pgen" \
    "${PREFIX}.psam" \
    "${PREFIX}.pvar" \
    "${PREFIX}_freq_pop.afreq.strat" \
    "${PREFIX}_freq_global.afreq" \
    "${PREFIX}_het.het" \
    "${PREFIX}_fst.fst.summary" ; do
    if [ ! -f "$f" ]; then
        echo "  MANQUANT : $f"
        MISSING=1
    else
        echo "  OK : $(basename "$f")"
    fi
done

if [ "$MISSING" -eq 1 ]; then
    echo ""
    echo "ERROR: Un ou plusieurs fichiers de sortie sont manquants."
    exit 1
fi

# =============================================================================
# Résumé
# =============================================================================
echo ""
echo "============================================================"
echo " Pipeline terminé avec succès."
echo " Outputs dans : $OUTPUT_DIR"
echo ""
echo " Différences de format vs PLINK 1.9 à adapter dans R :"
echo "   - Fréquences    : .frq/.frq.strat → .afreq / .afreq.strat"
echo "   - Colonnes fréq : CHR/SNP/MAF     → #CHROM/ID/ALT_FREQS"
echo "   - Hétérozygotie : O(HOM)/E(HOM)   → OBS_CT/HOM_CT/HET_CT"
echo "   - FST            : .fst            → .fst.summary + .fst.var"
echo ""
echo " Étape suivante :"
echo "   sbatch runR_calcul_indices_structuration_genetique.sh ${SPECIES}"
echo "============================================================"