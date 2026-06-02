### Avertissement : ce script a été écrit avec de l'IA et a été ajusté à la main.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 0) {
  stop("Usage: Rscript differentiation_indices.R <SPECIES>")
}
SPECIES <- args[1]

library(dplyr)
library(tidyr)
library(readr)

# =============================================================================
# Paths
# =============================================================================
base_dir <- file.path("/projects/phenolep/analyses_thibault", SPECIES, "Diff_index")

freq_pop_file    <- file.path(base_dir, paste0(SPECIES, "_diff_freq_pop.afreq.strat"))
freq_global_file <- file.path(base_dir, paste0(SPECIES, "_diff_freq_global.afreq"))
het_file         <- file.path(base_dir, paste0(SPECIES, "_diff_het.het"))
fst_summary_file <- file.path(base_dir, paste0(SPECIES, "_diff_fst.fst.summary"))
fst_var_file     <- file.path(base_dir, paste0(SPECIES, "_diff_fst.fst.var"))
popfile          <- file.path("/projects/phenolep/analyses_thibault", SPECIES,
                              paste0("ind_ind_pop_", SPECIES, ".txt"))
out_file         <- file.path(base_dir, paste0(SPECIES, "_differentiation_indices.tsv"))
out_pairwise     <- file.path(base_dir, paste0(SPECIES, "_differentiation_pairwise.tsv"))
out_summary      <- file.path(base_dir, paste0(SPECIES, "_differentiation_summary.txt"))

# fst.var est optionnel (peut être volumineux ou absent selon options)
for (f in c(freq_pop_file, freq_global_file, het_file, fst_summary_file, popfile)) {
  if (!file.exists(f)) stop(paste("Missing input file:", f))
}

cat("=== Computing differentiation indices for", SPECIES, "===\n\n")

# =============================================================================
# 1. Chargement des fréquences alléliques
# =============================================================================
# Fréquences par population (fichier stratifié construit par le script bash)
# Colonnes : #CHROM ID REF ALT GROUP ALT_FREQS OBS_CT
freq_pop <- read.table(freq_pop_file, header = TRUE, stringsAsFactors = FALSE,
                       comment.char = "")
colnames(freq_pop)[1] <- "CHROM"  # retire le '#' de l'en-tête

# Fréquences globales
# Colonnes : #CHROM ID REF ALT ALT_FREQS OBS_CT
freq_global <- read.table(freq_global_file, header = TRUE, stringsAsFactors = FALSE,
                           comment.char = "")
colnames(freq_global)[1] <- "CHROM"

populations <- unique(freq_pop$GROUP)
n_pops      <- length(populations)
cat("Populations found:", paste(populations, collapse = ", "), "\n")
cat("Number of populations:", n_pops, "\n")

# =============================================================================
# 2. Calcul de p, q, He par locus et par population
#    ALT_FREQS = fréquence de l'allèle ALT
#    p = fréquence REF = 1 - ALT_FREQS
#    q = fréquence ALT = ALT_FREQS
#    He = 2 * p * q  (hétérozygotie attendue à ce locus dans cette pop)
# =============================================================================
freq_pop <- freq_pop %>%
  mutate(
    q      = ALT_FREQS,
    p      = 1 - ALT_FREQS,
    He_pop = 2 * p * q,
    n_ind  = OBS_CT / 2        # taille d'échantillon diploïde
  )

# =============================================================================
# 3. Hs (hétérozygotie intra-population moyenne)
#    Hs = moyenne sur les populations de He_pop, moyennée sur les loci
# =============================================================================
Hs_per_locus <- freq_pop %>%
  group_by(ID) %>%
  summarise(Hs = mean(He_pop, na.rm = TRUE), .groups = "drop")

Hs_global <- mean(Hs_per_locus$Hs, na.rm = TRUE)
cat(sprintf("\nHs (mean within-pop expected heterozygosity): %.6f\n", Hs_global))

# =============================================================================
# 4. Ht (hétérozygotie totale)
#    p_mean = moyenne des fréquences alléliques sur les populations
#    Ht = 2 * p_mean * q_mean  (formule de Nei)
# =============================================================================
freq_mean_allele <- freq_pop %>%
  group_by(ID) %>%
  summarise(
    p_mean = mean(p, na.rm = TRUE),
    q_mean = mean(q, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(Ht = 2 * p_mean * q_mean)

Ht_global <- mean(freq_mean_allele$Ht, na.rm = TRUE)
cat(sprintf("Ht (total expected heterozygosity):             %.6f\n", Ht_global))

# =============================================================================
# 5. Indices de différenciation globaux
# =============================================================================
Fst_Nei     <- (Ht_global - Hs_global) / Ht_global
Dst     <- Ht_global - Hs_global
Gst         <- Fst_Nei
Gst_Hedrick <- Gst * (n_pops + 1) / (n_pops - 1)
D_Jost      <- ((Ht_global - Hs_global) / (1 - Hs_global)) * (n_pops / (n_pops - 1))

cat(sprintf("Fst Nei (= Gst = [Ht-Hs]/Ht):                 %.6f\n", Fst_Nei))
cat(sprintf("Fst absolu (Ht - Hs):                          %.6f\n", Dst))
cat(sprintf("G'st Hedrick (standardised):                   %.6f\n", Gst_Hedrick))
cat(sprintf("D de Jost (Dest):                              %.6f\n", D_Jost))

# =============================================================================
# 6. FST Weir & Cockerham depuis PLINK 2
#    .fst.summary : FST moyen par paire de populations
#    .fst.var     : FST par SNP (pour moyenne/médiane globale)
# =============================================================================
fst_summary <- read.table(fst_summary_file, header = TRUE, stringsAsFactors = FALSE,
                           comment.char = "")
colnames(fst_summary)[1] <- "POP1"
# Colonnes attendues : POP1 POP2 FST_WC (ou similaire selon version PLINK2)
# On prend la dernière colonne numérique comme FST
fst_col <- names(fst_summary)[ncol(fst_summary)]

# Fallback : moyenne des FST par paire depuis .fst.summary
Fst_WC_mean   <- mean(fst_summary[[fst_col]], na.rm = TRUE)
Fst_WC_median <- median(fst_summary[[fst_col]], na.rm = TRUE)
cat("  Note : fst.var absent — Fst W&C calculé depuis fst.summary (par paire)\n")
cat(sprintf("Fst W&C moyen  (par paire):                    %.6f\n", Fst_WC_mean))
cat(sprintf("Fst W&C médian (par paire):                    %.6f\n", Fst_WC_median))

# Chargement optionnel de .fst.var pour la table per-locus uniquement
fst_var <- NULL
if (file.exists(fst_var_file)) {
  fst_var <- read.table(fst_var_file, header = TRUE, stringsAsFactors = FALSE,
                         comment.char = "")
  colnames(fst_var)[1] <- "CHROM"
  cat("  fst.var chargé pour table per-locus.\n")
}

# =============================================================================
# 7. Ho et He par individu, puis par population
#    Colonnes PLINK 2 .het : #FID IID O(HOM) E(HOM) OBS_CT F
#    O(HOM) = homozygotes observés
#    E(HOM) = homozygotes attendus
#    Ho_ind = (OBS_CT - O(HOM)) / OBS_CT
#    He_ind = (OBS_CT - E(HOM)) / OBS_CT
# =============================================================================
het <- read.table(het_file, header = TRUE, stringsAsFactors = FALSE,
                  comment.char = "")
# Renommage : retire '#' du premier nom de colonne et normalise O(HOM)/E(HOM)
colnames(het) <- c("FID", "IID", "O_HOM", "E_HOM", "OBS_CT", "F")

pop_assign <- read.table(popfile, header = FALSE, stringsAsFactors = FALSE,
                          col.names = c("FID", "IID", "Population"))

het <- het %>%
  left_join(pop_assign, by = c("FID", "IID")) %>%
  mutate(
    Ho_ind = (OBS_CT - O_HOM) / OBS_CT,
    He_ind = (OBS_CT - E_HOM) / OBS_CT
  )

# Par population
ho_he_per_pop <- het %>%
  group_by(Population) %>%
  summarise(
    Ho    = mean(Ho_ind, na.rm = TRUE),
    He    = mean(He_ind, na.rm = TRUE),
    Fis   = mean(F,      na.rm = TRUE),
    n_ind = n(),
    .groups = "drop"
  )

# Pi par population (depuis fréquences alléliques = He_pop moyen)
pi_per_pop <- freq_pop %>%
  group_by(GROUP) %>%
  summarise(pi = mean(He_pop, na.rm = TRUE), .groups = "drop") %>%
  rename(Population = GROUP)

# Jointure Ho, He, Fis, pi par population
pop_summary <- ho_he_per_pop %>%
  left_join(pi_per_pop, by = "Population")

cat("\nRésumé par population :\n")
print(as.data.frame(pop_summary))

# Valeurs globales
Ho_global  <- mean(het$Ho_ind, na.rm = TRUE)
He_global  <- mean(het$He_ind, na.rm = TRUE)
Fis_global <- mean(het$F,      na.rm = TRUE)
pi_total   <- Ht_global   # pi total = Ht (diversité nucléotidique totale)

cat(sprintf("\nHo global :  %.6f\n", Ho_global))
cat(sprintf("He global :  %.6f\n", He_global))
cat(sprintf("Fis global : %.6f\n", Fis_global))
cat(sprintf("Pi total :   %.6f\n", pi_total))

# =============================================================================
# 8. Indices pairwise
# =============================================================================
pop_pairs <- combn(populations, 2, simplify = FALSE)

compute_pairwise <- function(pop1, pop2) {

  freq_pair <- freq_pop %>% filter(GROUP %in% c(pop1, pop2))

  Hs_pair <- freq_pair %>%
    group_by(ID) %>%
    summarise(Hs = mean(He_pop, na.rm = TRUE), .groups = "drop") %>%
    summarise(Hs = mean(Hs, na.rm = TRUE)) %>% pull(Hs)

  Ht_pair <- freq_pair %>%
    group_by(ID) %>%
    summarise(p_mean = mean(p, na.rm = TRUE),
              q_mean = mean(q, na.rm = TRUE), .groups = "drop") %>%
    mutate(Ht = 2 * p_mean * q_mean) %>%
    summarise(Ht = mean(Ht, na.rm = TRUE)) %>% pull(Ht)

  Dst_pair  <- Ht_pair - Hs_pair
  Gst_pair      <- (Ht_pair - Hs_pair) / Ht_pair
  Gst_Hed_pair  <- Gst_pair * 3 / 1    # n_pops = 2 → (2+1)/(2-1) = 3
  D_Jost_pair   <- ((Ht_pair - Hs_pair) / (1 - Hs_pair)) * 2  # n/(n-1) = 2/1

  # Ho, He, Fis, pi depuis résumé par pop déjà calculé
  get_pop <- function(pop, col) {
    val <- pop_summary %>% filter(Population == pop) %>% pull(!!col)
    if (length(val) == 0) NA else val
  }

  # FST W&C depuis fst.summary pour cette paire
  fst_wc_pair <- fst_summary %>%
    filter((POP1 == pop1 & POP2 == pop2) | (POP1 == pop2 & POP2 == pop1)) %>%
    pull(!!fst_col)
  fst_wc_pair <- if (length(fst_wc_pair) == 0) NA else fst_wc_pair[1]

  data.frame(
    Pop1         = pop1,
    Pop2         = pop2,
    Hs           = round(Hs_pair,       6),
    Ht           = round(Ht_pair,       6),
    Dst          = round(Dst_pair,  6),
    Gst          = round(Gst_pair,      6),
    Gst_Hedrick  = round(Gst_Hed_pair,  6),
    D_Jost       = round(D_Jost_pair,   6),
    Fst_WC       = round(fst_wc_pair,   6),
    Ho_pop1      = round(get_pop(pop1, "Ho"),  6),
    Ho_pop2      = round(get_pop(pop2, "Ho"),  6),
    He_pop1      = round(get_pop(pop1, "He"),  6),
    He_pop2      = round(get_pop(pop2, "He"),  6),
    Fis_pop1     = round(get_pop(pop1, "Fis"), 6),
    Fis_pop2     = round(get_pop(pop2, "Fis"), 6),
    Pi_pop1      = round(get_pop(pop1, "pi"),  6),
    Pi_pop2      = round(get_pop(pop2, "pi"),  6)
  )
}

cat("\nCalcul des indices pairwise...\n")
pairwise_results <- do.call(rbind, lapply(pop_pairs, function(pair) {
  compute_pairwise(pair[1], pair[2])
}))

cat("\nRésultats pairwise :\n")
print(pairwise_results)
write_tsv(pairwise_results, out_pairwise)
cat(sprintf("\nTableau pairwise sauvegardé : %s\n", out_pairwise))

# =============================================================================
# 9. Table per-locus
# =============================================================================
per_locus <- Hs_per_locus %>%
  left_join(freq_mean_allele %>% select(ID, Ht), by = "ID") %>%
  mutate(
    Fst_Nei = (Ht - Hs) / Ht,
    Gst     = Fst_Nei,
    D_Jost  = ((Ht - Hs) / (1 - Hs)) * (n_pops / (n_pops - 1))
  )

# Ajout FST W&C par SNP si disponible
if (file.exists(fst_var_file)) {
  fst_col_var <- names(fst_var)[ncol(fst_var)]
  id_col_var  <- names(fst_var)[2]   # colonne ID dans fst.var
  per_locus <- per_locus %>%
    left_join(fst_var %>% select(ID = !!id_col_var, FST_WC = !!fst_col_var), by = "ID")
}

write_tsv(per_locus, out_file)
cat(sprintf("Table per-locus sauvegardée : %s\n", out_file))

# =============================================================================
# 10. Fichier résumé global
# =============================================================================
sink(out_summary)
cat("=== Differentiation indices —", SPECIES, "===\n\n")
cat(sprintf("Nombre de populations : %d\n", n_pops))
cat(sprintf("Populations           : %s\n\n", paste(populations, collapse = ", ")))
cat(sprintf("Hs                    : %.6f\n", Hs_global))
cat(sprintf("Ht                    : %.6f\n", Ht_global))
cat(sprintf("Ho global             : %.6f\n", Ho_global))
cat(sprintf("He global             : %.6f\n", He_global))
cat(sprintf("Fis global            : %.6f\n", Fis_global))
cat(sprintf("Fst (= Gst = Ht-Hs/Ht): %.6f\n", Fst_Nei))
cat(sprintf("Fst absolu (Ht-Hs)    : %.6f\n", Dst))
cat(sprintf("G'st Hedrick          : %.6f\n", Gst_Hedrick))
cat(sprintf("D de Jost             : %.6f\n", D_Jost))
cat(sprintf("Fst W&C moyen         : %.6f\n", Fst_WC_mean))
cat(sprintf("Fst W&C médian        : %.6f\n", Fst_WC_median))
cat(sprintf("Pi total              : %.6f\n\n", pi_total))
cat("Ho / He / Fis / Pi par population :\n")
write.table(pop_summary, stdout(), row.names = FALSE, quote = FALSE, sep = "\t")
cat("\nIndices pairwise :\n")
write.table(pairwise_results, stdout(), row.names = FALSE, quote = FALSE, sep = "\t")
sink()

cat(sprintf("\nRésumé global sauvegardé : %s\n", out_summary))
cat("\n=== Done ===\n")