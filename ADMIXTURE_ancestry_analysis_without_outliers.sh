#!/bin/bash
#SBATCH --job-name=admix_CV
#SBATCH --ntasks=1
#SBATCH --mem=4G
#SBATCH --cpus-per-task=1
#SBATCH --output=slurm-admix_CV_%A_%a.out
#SBATCH --error=slurm-admix_CV_%A_%a.err

### Avertissement : ce script a été écrit avec de l'IA et a été ajusté à la main.

# =============================================================================
# admixture_CV_TL.sh
# Analyse de structure génétique avec ADMIXTURE — cross-validation multi-K
#
# Prérequis : avoir tourné differentiation_index_species_TL.sh au préalable
# (produit les fichiers .pgen/.psam/.pvar utilisés comme entrée).
#
# Étapes :
#   1. Conversion PLINK2 → PLINK1.9 .bed/.bim/.fam (ADMIXTURE ne lit que .bed)
#   2. (Optionnel) Exclusion des individus outliers
#   3. Sous-échantillonnage stratifié par contig (N_SNPS_TARGET SNPs)
#      avec renumérotation des contigs en entiers (requis par ADMIXTURE)
#   4. Run ADMIXTURE pour le K et le réplicat correspondant à ce job
#
# Les étapes 1-3 sont exécutées une seule fois par le job TASK_ID=1.
# Les autres jobs attendent via un fichier sentinel (.prep_done).
#
# ---- Retrait des individus outliers ----------------------------------------
# Renseigner la variable OUTLIERS ci-dessous avec les IDs des individus à
# exclure (FID et IID identiques dans ce pipeline).
# Laisser OUTLIERS vide pour ne retirer personne.
#
# Exemple :
#   OUTLIERS="IND001 IND002 IND003"
#
# Le fichier ind_ind_pop_<SPECIES>.txt est automatiquement filtré pour rester
# cohérent avec le .bed — le script R n'a pas besoin d'être modifié.
# -----------------------------------------------------------------------------
#
# Calcul du nombre de jobs à soumettre :
#   TOTAL_JOBS = K_MAX × N_REP
#   K_MAX est en général égal au nombre de populations (ou N_pop + 2)
#   Exemple : 8 populations, N_REP=10 → K_MAX=10, TOTAL_JOBS=100
#   sbatch --array=1-100 ADMIXTURE_ancestry_analysis_without_outliers.sh <SPECIES>
#
# Usage :
#   sbatch --array=1-<TOTAL_JOBS> admixture_CV_TL.sh <SPECIES>
#
# NOTE : utilise le binaire admixture32 (version 32-bit) car le binaire 64-bit
# d'ADMIXTURE 1.3.0 produit une erreur de segmentation sur kernel >= 6.x.
# Créer le lien symbolique si nécessaire :
#   ln -s ~/dist/admixture_linux-1.3.0/admixture32 \
#       ~/conda_env/admixture_env/bin/admixture32
# =============================================================================

set -euo pipefail
set -x

# =============================================================================
# Vérification argument SPECIES
# =============================================================================
if [ -z "${1:-}" ]; then
    echo "ERROR: Aucun nom d'espèce fourni."
    echo "Usage: sbatch --array=1-<N_JOBS> admixture_CV_TL.sh <SPECIES>"
    exit 1
fi

SPECIES=$1

# =============================================================================
# Paramètres
# =============================================================================
N_REP=10               # Nombre de réplicats par K
N_SNPS_TARGET=100000   # SNPs cibles après sous-échantillonnage

# ---- Individus outliers à exclure (séparés par des espaces) ----------------
# Laisser vide pour ne retirer personne : OUTLIERS=""
OUTLIERS=""
# Exemple : OUTLIERS="MJ22-1505 MJ22-1506"
# -----------------------------------------------------------------------------

# =============================================================================
# Chemins
# =============================================================================
BASE_DIR="/projects/phenolep/analyses_thibault/${SPECIES}"
DIFF_DIR="${BASE_DIR}/Diff_index"
OUTPUT_DIR="${BASE_DIR}/ADMIXTURE/without_outliers"
mkdir -p "$OUTPUT_DIR"

PFILE="${DIFF_DIR}/${SPECIES}_diff"
POPFILE="${BASE_DIR}/ind_ind_pop_${SPECIES}.txt"
BFILE_ADMIX="${OUTPUT_DIR}/${SPECIES}_admix"
SENTINEL="${OUTPUT_DIR}/.prep_done"

# =============================================================================
# Chargement de l'environnement
# =============================================================================
set +e
. /local/env/envconda.sh
conda activate /home/genouest/cnrs_umr5175/tlombard/conda_env/admixture_env
set -e

if ! command -v admixture32 &>/dev/null; then
    echo "ERROR: admixture32 introuvable — vérifier le lien symbolique dans le conda env."
    echo "       ln -s ~/dist/admixture_linux-1.3.0/admixture32 ~/conda_env/admixture_env/bin/admixture32"
    exit 1
fi
if ! command -v plink2 &>/dev/null; then
    echo "ERROR: plink2 introuvable — conda activate a échoué."
    exit 1
fi

# =============================================================================
# Vérification des fichiers d'entrée
# =============================================================================
for f in "${PFILE}.pgen" "${PFILE}.psam" "${PFILE}.pvar" "$POPFILE"; do
    if [ ! -f "$f" ]; then
        echo "ERROR: Fichier introuvable : $f"
        exit 1
    fi
done

# =============================================================================
# Détection du nombre de populations et calcul de K et REP pour ce job
# =============================================================================
if [ -z "${SLURM_ARRAY_TASK_ID:-}" ]; then
    echo "ERROR: SLURM_ARRAY_TASK_ID n'est pas défini."
    echo "Le script doit être lancé avec sbatch --array."
    exit 1
fi

TASK_ID=${SLURM_ARRAY_TASK_ID}

# Le nombre de populations est lu depuis le POPFILE original (avant filtrage)
# pour que K_MAX soit stable quel que soit le job qui lit en premier
N_POP=$(awk '{print $3}' "$POPFILE" | sort -u | wc -l)
K_MAX=$((N_POP + 2))

K=$(( (TASK_ID - 1) / N_REP + 1 ))
REP=$(( (TASK_ID - 1) % N_REP + 1 ))

echo "[$(date '+%H:%M:%S')] Task ${TASK_ID} → K=${K}, réplicat=${REP}"
echo "  Espèce      : $SPECIES"
echo "  Populations : $N_POP → K_MAX=$K_MAX"

if [ "$K" -gt "$K_MAX" ]; then
    echo "ERROR: K=$K dépasse K_MAX=$K_MAX (N_POP=$N_POP)."
    echo "       Relance avec --array=1-$((K_MAX * N_REP))"
    exit 1
fi

# =============================================================================
# Étapes 1-3 : préparation des fichiers — exécutée par le job TASK_ID=1
# =============================================================================
if [ "$TASK_ID" -eq 1 ]; then

    # Supprimer le sentinel d'un éventuel run précédent
    rm -f "$SENTINEL"

    # -------------------------------------------------------------------------
    # Étape 1 : Conversion PLINK2 → PLINK1.9 .bed/.bim/.fam
    # -------------------------------------------------------------------------
    echo ""
    echo "[$(date '+%H:%M:%S')] Étape 1 : Conversion PLINK2 → PLINK1.9 .bed/.bim/.fam..."

    plink2 \
        --pfile "$PFILE" \
        --make-bed \
        --allow-extra-chr \
        --out "${BFILE_ADMIX}_full"

    if [ ! -f "${BFILE_ADMIX}_full.bed" ]; then
        echo "ERROR: Conversion PLINK2 → bed échouée."
        exit 1
    fi
    echo "  OK : ${BFILE_ADMIX}_full.bed/.bim/.fam"

    # -------------------------------------------------------------------------
    # Étape 2 : Exclusion des individus outliers (si OUTLIERS non vide)
    # -------------------------------------------------------------------------
    # Travaille sur _full ; produit _filtered (ou symlink si rien à exclure)
    # Met également à jour le POPFILE en retirant les outliers → copie filtrée
    # dans OUTPUT_DIR utilisée par le script R.

    POPFILE_FILTERED="${OUTPUT_DIR}/ind_ind_pop_${SPECIES}_filtered.txt"

    if [ -n "$OUTLIERS" ]; then
        echo ""
        echo "[$(date '+%H:%M:%S')] Étape 2 : Exclusion des individus outliers..."

        # Fichier d'exclusion au format PLINK (FID IID)
        EXCL_FILE="${OUTPUT_DIR}/${SPECIES}_outliers_to_remove.txt"
        rm -f "$EXCL_FILE"
        # Par — lit FID depuis le POPFILE pour ne pas supposer FID=IID :
        for IND in $OUTLIERS; do
        awk -v ind="$IND" '$2 == ind {print $1"\t"$2}' "$POPFILE" >> "$EXCL_FILE"
        done

        echo "  Individus à exclure :"
        cat "$EXCL_FILE"

        plink2 \
            --bfile "${BFILE_ADMIX}_full" \
            --remove "$EXCL_FILE" \
            --make-bed \
            --allow-extra-chr \
            --out "${BFILE_ADMIX}_filtered"

        if [ ! -f "${BFILE_ADMIX}_filtered.bed" ]; then
            echo "ERROR: Exclusion des outliers échouée."
            exit 1
        fi

        N_BEFORE=$(wc -l < "${BFILE_ADMIX}_full.fam")
        N_AFTER=$(wc -l  < "${BFILE_ADMIX}_filtered.fam")
        echo "  Individus avant : ${N_BEFORE} → après : ${N_AFTER}"

        # POPFILE filtré : retirer les outliers
        awk -v ids="$OUTLIERS" '
        BEGIN { n=split(ids,a," "); for(i=1;i<=n;i++) excl[a[i]]=1 }
            !($2 in excl)
            ' "$POPFILE" > "$POPFILE_FILTERED"
        echo "  POPFILE filtré sauvegardé : ${POPFILE_FILTERED}"

        BFILE_INPUT="${BFILE_ADMIX}_filtered"

    else
        echo ""
        echo "[$(date '+%H:%M:%S')] Étape 2 : Aucun outlier à exclure."

        # Pas d'exclusion : copier simplement le POPFILE original
        cp "$POPFILE" "$POPFILE_FILTERED"

        BFILE_INPUT="${BFILE_ADMIX}_full"
    fi

    N_SNPS_TOTAL=$(wc -l < "${BFILE_INPUT}.bim")
    N_IND_FINAL=$(wc -l  < "${BFILE_INPUT}.fam")
    echo "  SNPs total : ${N_SNPS_TOTAL} | Individus : ${N_IND_FINAL}"

    # -------------------------------------------------------------------------
    # Étape 3a : Sous-échantillonnage stratifié par contig
    # -------------------------------------------------------------------------
    echo ""
    echo "[$(date '+%H:%M:%S')] Étape 3a : Sous-échantillonnage stratifié (${N_SNPS_TARGET} SNPs cibles)..."

    SNPS_TO_KEEP="${OUTPUT_DIR}/snps_to_keep.txt"
    rm -f "$SNPS_TO_KEEP"

    awk '{print $1}' "${BFILE_INPUT}.bim" | sort -u | while read -r CHR; do
        N_CHR_SNPS=$(awk -v c="$CHR" '$1 == c' "${BFILE_INPUT}.bim" | wc -l)
        N_DRAW=$(awk -v target="$N_SNPS_TARGET" \
                     -v total="$N_SNPS_TOTAL" \
                     -v n="$N_CHR_SNPS" \
                     'BEGIN {
                         d = int(target * n / total + 0.5)
                         if (d < 1) d = 1
                         if (d > n) d = n
                         print d
                     }')
        awk -v c="$CHR" '$1 == c {print $2}' "${BFILE_INPUT}.bim" | \
            shuf -n "$N_DRAW" >> "$SNPS_TO_KEEP"
    done

    N_KEPT=$(wc -l < "$SNPS_TO_KEEP")
    echo "  SNPs conservés : ${N_KEPT}"

    # -------------------------------------------------------------------------
    # Étape 3b : Extraction des SNPs sous-échantillonnés
    # -------------------------------------------------------------------------
    echo ""
    echo "[$(date '+%H:%M:%S')] Étape 3b : Extraction des SNPs sous-échantillonnés..."

    plink2 \
        --bfile "$BFILE_INPUT" \
        --extract "$SNPS_TO_KEEP" \
        --make-bed \
        --allow-extra-chr \
        --out "${BFILE_ADMIX}_thin"

    if [ ! -f "${BFILE_ADMIX}_thin.bed" ]; then
        echo "ERROR: Extraction des SNPs échouée."
        exit 1
    fi

    # -------------------------------------------------------------------------
    # Étape 3c : Renumérotation des contigs dans le .bim
    # -------------------------------------------------------------------------
    echo ""
    echo "[$(date '+%H:%M:%S')] Étape 3c : Renumérotation des contigs dans le .bim..."

    awk 'BEGIN{OFS="\t"}
    {
        if (!($1 in chrmap)) { chrmap[$1] = ++n }
        $1 = chrmap[$1]
        print
    }' "${BFILE_ADMIX}_thin.bim" > "${BFILE_ADMIX}.bim"

    cp "${BFILE_ADMIX}_thin.bed" "${BFILE_ADMIX}.bed"
    cp "${BFILE_ADMIX}_thin.fam" "${BFILE_ADMIX}.fam"

    N_SNPS_FINAL=$(wc -l < "${BFILE_ADMIX}.bim")
    N_CHR_FINAL=$(awk '{print $1}' "${BFILE_ADMIX}.bim" | sort -un | wc -l)
    echo "  SNPs finaux : ${N_SNPS_FINAL}"
    echo "  Contigs renumérotés : ${N_CHR_FINAL}"

    # Nettoyage des fichiers intermédiaires
    rm -f "${BFILE_ADMIX}_full".{bed,bim,fam,log} \
          "${BFILE_ADMIX}_filtered".{bed,bim,fam,log} \
          "${BFILE_ADMIX}_thin".{bed,bim,fam,log} \
          "$SNPS_TO_KEEP"

    echo "  Fichiers ADMIXTURE prêts : ${BFILE_ADMIX}.bed/.bim/.fam"
    touch "$SENTINEL"

else
    # -------------------------------------------------------------------------
    # Autres jobs : attente du sentinel
    # -------------------------------------------------------------------------
    echo "[$(date '+%H:%M:%S')] Attente de la fin de préparation (job TASK_ID=1)..."
    WAIT=0
    until [ -f "$SENTINEL" ]; do
        sleep 15
        WAIT=$((WAIT + 15))
        if [ "$WAIT" -gt 1800 ]; then
            echo "ERROR: Timeout — sentinel absent après 30 min."
            exit 1
        fi
    done
    echo "  Fichiers prêts après ${WAIT}s d'attente."
fi

# Vérification finale
for f in "${BFILE_ADMIX}.bed" "${BFILE_ADMIX}.bim" "${BFILE_ADMIX}.fam"; do
    if [ ! -f "$f" ] || [ ! -s "$f" ]; then
        echo "ERROR: Fichier manquant ou vide : $f"
        exit 1
    fi
done

# =============================================================================
# Étape 4 : run ADMIXTURE
# =============================================================================
RUN_DIR="${OUTPUT_DIR}/K${K}_rep${REP}"
mkdir -p "$RUN_DIR"

SEED=$((K * 1000 + REP))
LOG_FILE="${RUN_DIR}/${SPECIES}_K${K}_rep${REP}.log"

echo ""
echo "[$(date '+%H:%M:%S')] Lancement ADMIXTURE K=${K} rep=${REP} seed=${SEED}..."

cd "$RUN_DIR"

admixture32 \
    --cv \
    -j1 \
    -s "$SEED" \
    "${BFILE_ADMIX}.bed" \
    "$K" \
    > "$LOG_FILE" 2>&1

BED_PREFIX=$(basename "${BFILE_ADMIX}")

if [ ! -f "${BED_PREFIX}.${K}.Q" ]; then
    echo "ERROR: Fichier .Q absent — ADMIXTURE a échoué pour K=${K} rep=${REP}."
    echo "       Consulte : ${LOG_FILE}"
    exit 1
fi

mv "${BED_PREFIX}.${K}.Q" "${SPECIES}_K${K}_rep${REP}.Q"
mv "${BED_PREFIX}.${K}.P" "${SPECIES}_K${K}_rep${REP}.P"

# =============================================================================
# Extraction et enregistrement du CV error
# =============================================================================
CV=$(grep "CV error" "$LOG_FILE" | awk '{print $NF}')

if [ -z "$CV" ]; then
    echo "WARNING: CV error introuvable dans le log."
    echo "         Consulte : ${LOG_FILE}"
else
    echo "[$(date '+%H:%M:%S')] Run terminé. CV error = ${CV}"
fi

CV_FILE="${OUTPUT_DIR}/CV_results.tsv"
(
    flock 9
    if [ ! -f "$CV_FILE" ]; then
        echo -e "SPECIES\tK\tREP\tCV_ERROR" > "$CV_FILE"
    fi
    echo -e "${SPECIES}\t${K}\t${REP}\t${CV}" >> "$CV_FILE"
) 9>"${CV_FILE}.lock"

echo ""
echo "============================================================"
echo " Run K=${K} rep=${REP} terminé avec succès."
echo " Outputs : ${RUN_DIR}/"
echo " CV error : ${CV}"
echo "============================================================"
BASHSCRIPT
echo "Done"