### Avertissement : ce script a été écrit avec de l'IA et a été ajusté à la main.

# =============================================================================
# admixture_analysis_TL.R
# Analyse des résultats ADMIXTURE :
#   1. Cross-validation — sélection du meilleur K
#   2. Barplots d'ancestralité pour le meilleur K (et optionnellement tous les K)
#
# Usage :
#   sbatch runR_graphs_ADMIXTURE.r <SPECIES>
#   sbatch runR_graphs_ADMIXTURE.r <SPECIES> <K_BEST>   # forcer un K précis
#
# Entrées attendues (produites par admixture_CV_TL.sh) :
#   <BASE_DIR>/ADMIXTURE/CV_results.tsv
#   <BASE_DIR>/ADMIXTURE/K<k>_rep<r>/<SPECIES>_K<k>_rep<r>.Q   (pour chaque K/rep)
#   <BASE_DIR>/ind_ind_pop_<SPECIES>.txt   (FID IID POP, sans en-tête)
#
# Sorties :
#   <BASE_DIR>/ADMIXTURE/CV_error_plot.pdf
#   <BASE_DIR>/ADMIXTURE/admixture_K<k>_best.pdf   (barplot meilleur K)
#   <BASE_DIR>/ADMIXTURE/admixture_all_K.pdf        (barplots tous les K)
# =============================================================================
 
# =============================================================================
# 0. Packages
# =============================================================================
required_packages <- c("ggplot2", "dplyr", "tidyr", "patchwork", "RColorBrewer")
 
for (pkg in required_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org")
  }
  library(pkg, character.only = TRUE)
}
 
# =============================================================================
# 1. Arguments
# =============================================================================
args <- commandArgs(trailingOnly = TRUE)
 
if (length(args) < 1) {
  stop("Usage : sbatch runR_graphs_ADMIXTURE.r <SPECIES> [K_BEST]")
}
 
SPECIES <- args[1]
K_FORCE <- if (length(args) >= 2) as.integer(args[2]) else NA
 
BASE_DIR  <- file.path("/projects/phenolep/analyses_thibault", SPECIES)
ADMIX_DIR <- file.path(BASE_DIR, "ADMIXTURE")
POPFILE   <- file.path(BASE_DIR, paste0("ind_ind_pop_", SPECIES, ".txt"))
CV_FILE   <- file.path(ADMIX_DIR, "CV_results.tsv")
 
cat("=== ADMIXTURE analysis ===\n")
cat("  Espèce     :", SPECIES, "\n")
cat("  Dossier    :", ADMIX_DIR, "\n\n")
 
# =============================================================================
# 2. Vérifications
# =============================================================================
for (f in c(CV_FILE, POPFILE)) {
  if (!file.exists(f)) stop("Fichier introuvable : ", f)
}
 
# =============================================================================
# 3. Lecture du fichier de populations
# =============================================================================
pop_data <- read.table(POPFILE, header = FALSE,
                       col.names = c("FID", "IID", "POP"),
                       stringsAsFactors = FALSE)
 
cat("  Individus  :", nrow(pop_data), "\n")
cat("  Populations:", length(unique(pop_data$POP)), "\n\n")
 
# =============================================================================
# 4. Cross-validation — sélection du meilleur K
# =============================================================================
cv <- read.table(CV_FILE, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
 
cv_summary <- cv %>%
  group_by(K) %>%
  summarise(
    mean_cv = mean(CV_ERROR, na.rm = TRUE),
    sd_cv   = sd(CV_ERROR,   na.rm = TRUE),
    n_rep   = sum(!is.na(CV_ERROR)),
    .groups = "drop"
  ) %>%
  arrange(K)
 
cat("--- CV error par K ---\n")
print(as.data.frame(cv_summary), row.names = FALSE)
cat("\n")
 
K_BEST <- if (!is.na(K_FORCE)) {
  cat("  K forcé par l'utilisateur :", K_FORCE, "\n\n")
  K_FORCE
} else {
  k <- cv_summary$K[which.min(cv_summary$mean_cv)]
  cat("  Meilleur K (CV minimum) :", k, "\n\n")
  k
}
 
# ---- Graphique CV error ----
p_cv <- ggplot(cv_summary, aes(x = K, y = mean_cv)) +
  geom_line(colour = "grey50", linewidth = 0.6) +
  geom_errorbar(aes(ymin = mean_cv - sd_cv,
                    ymax = mean_cv + sd_cv),
                width = 0.2, colour = "grey50") +
  geom_point(size = 3, colour = "grey20") +
  geom_point(data = cv_summary[cv_summary$K == K_BEST, ],
             aes(x = K, y = mean_cv),
             colour = "#D85A30", size = 4) +
  geom_vline(xintercept = K_BEST,
             linetype   = "dashed",
             colour     = "#D85A30",
             linewidth  = 0.5) +
  annotate("text",
           x      = K_BEST + 0.15,
           y      = max(cv_summary$mean_cv),
           label  = paste0("K = ", K_BEST),
           hjust  = 0,
           colour = "#D85A30",
           size   = 3.5) +
  scale_x_continuous(breaks = cv_summary$K) +
  labs(title = paste0(SPECIES, " — Cross-validation ADMIXTURE"),
       x     = "K",
       y     = "Cross-validation error") +
  theme_classic(base_size = 12) +
  theme(plot.title         = element_text(face = "bold"),
        panel.grid.major.y = element_line(colour = "grey90"))
 
ggsave(file.path(ADMIX_DIR, "CV_error_plot.pdf"),
       p_cv, width = 7, height = 4)
cat("  Graphique CV error sauvegardé : CV_error_plot.pdf\n\n")
 
# =============================================================================
# 5. Fonctions utilitaires
# =============================================================================
 
make_palette <- function(k) {
  base_cols <- c(
    "#4477AA", "#EE6677", "#228833", "#CCBB44",
    "#66CCEE", "#AA3377", "#BBBBBB", "#E8913A",
    "#8B5E3C", "#5DADE2", "#A9DFBF", "#F1948A"
  )
  if (k <= length(base_cols)) base_cols[seq_len(k)]
  else colorRampPalette(base_cols)(k)
}
 
read_best_Q <- function(k, admix_dir, species, pop_data) {
 
  rep_dirs <- list.dirs(admix_dir, recursive = FALSE)
  rep_dirs <- rep_dirs[grepl(paste0("/K", k, "_rep"), rep_dirs)]
 
  if (length(rep_dirs) == 0) {
    warning("Aucun répertoire trouvé pour K=", k)
    return(NULL)
  }
 
  best_ll <- -Inf
  best_Q  <- NULL
 
  for (rdir in rep_dirs) {
    rep_id  <- sub(".*_rep", "", basename(rdir))
    qfile   <- file.path(rdir, paste0(species, "_K", k, "_rep", rep_id, ".Q"))
    logfile <- file.path(rdir, paste0(species, "_K", k, "_rep", rep_id, ".log"))
 
    if (!file.exists(qfile)) next
 
    Q <- tryCatch(read.table(qfile, header = FALSE), error = function(e) NULL)
    if (is.null(Q) || nrow(Q) != nrow(pop_data)) next
 
    ll <- -Inf
    if (file.exists(logfile)) {
      log_lines <- readLines(logfile)
      ll_line   <- grep("Loglikelihood:", log_lines, value = TRUE)
      if (length(ll_line) > 0)
        ll <- as.numeric(sub(".*Loglikelihood:\\s*", "", tail(ll_line, 1)))
    }
 
    if (ll > best_ll) { best_ll <- ll ; best_Q <- Q }
  }
 
  if (is.null(best_Q)) {
    warning("Impossible de lire un fichier .Q valide pour K=", k)
    return(NULL)
  }
 
  colnames(best_Q) <- paste0("Cluster", seq_len(k))
  best_Q
}
 
# Barplot ADMIXTURE — individus triés par pop, noms individuels en vertical
make_barplot <- function(Q_mat, pop_data, k, species, palette) {
 
  # Ordre des individus : triés par population
  ind_order <- pop_data %>%
    arrange(POP, IID) %>%
    pull(IID)
 
  # Data.frame large avec ordre appliqué
  df_wide <- pop_data %>%
    arrange(POP, IID) %>%
    bind_cols(as.data.frame(Q_mat[match(
      pop_data %>% arrange(POP, IID) %>% pull(IID),
      pop_data$IID), , drop = FALSE]))
 
  # Data.frame pour les labels individuels (construit AVANT le pivot)
  df_labels <- df_wide %>%
    select(IID, POP) %>%
    mutate(
      IID  = factor(IID, levels = ind_order),
      xpos = as.integer(factor(IID, levels = ind_order)),
      y    = -0.02
    )
 
  # Positions des séparateurs et labels de population
  pop_bounds <- df_labels %>%
    group_by(POP) %>%
    summarise(
      mid   = mean(xpos),
      right = max(xpos) + 0.5,
      .groups = "drop"
    )
 
  sep_pos <- head(pop_bounds$right, -1)
 
  # Pivot — xpos numérique comme axe X (évite conflit discret/continu avec geom_text)
  df_long <- df_wide %>%
    mutate(xpos = match(IID, ind_order)) %>%
    pivot_longer(cols      = starts_with("Cluster"),
                 names_to  = "Cluster",
                 values_to = "Proportion") %>%
    mutate(Cluster = factor(Cluster, levels = paste0("Cluster", seq_len(k))))
 
  ggplot(df_long, aes(x = xpos, y = Proportion, fill = Cluster)) +
    geom_col(width = 1, position = "stack") +
    geom_vline(xintercept = sep_pos,
               colour     = "white",
               linewidth  = 0.8) +
    # Noms des individus en vertical sous chaque barre
    geom_text(data        = df_labels,
              aes(x = xpos, y = y, label = as.character(IID)),
              inherit.aes = FALSE,
              size        = 2.2,
              hjust       = 1,
              vjust       = 0.5,
              angle       = 90,
              colour      = "grey30") +
    # Noms des populations
    annotate("text",
             x        = pop_bounds$mid,
             y        = -0.55,
             label    = pop_bounds$POP,
             size     = 3.2,
             hjust    = 0.5,
             fontface = "bold",
             colour   = "grey20") +
    # Separateurs entre populations
    annotate("segment",
             x         = sep_pos,
             xend      = sep_pos,
             y         = -0.52,
             yend      = -0.08,
             colour    = "grey60",
             linewidth = 0.3) +
    scale_fill_manual(values = palette, name = "Cluster") +
    scale_y_continuous(expand = c(0, 0)) +
    scale_x_continuous(expand = c(0, 0),
                       limits = c(0.5, nrow(pop_data) + 0.5),
                       breaks = NULL) +
    labs(title = paste0(species, " — ADMIXTURE K = ", k),
         x     = NULL,
         y     = "Proportion d'ancestralité") +
    coord_cartesian(clip = "off") +
    theme_classic(base_size = 11) +
    theme(
      axis.text.x     = element_blank(),
      axis.ticks.x    = element_blank(),
      axis.line.x     = element_blank(),
      legend.position = "right",
      legend.key.size = unit(0.4, "cm"),
      plot.title      = element_text(face = "bold", size = 11),
      plot.margin     = margin(t = 5, r = 5, b = 70, l = 5)
    )
}
 
# =============================================================================
# 6. Barplot du meilleur K
# =============================================================================
cat("--- Barplot meilleur K (K =", K_BEST, ") ---\n")
 
Q_best <- read_best_Q(K_BEST, ADMIX_DIR, SPECIES, pop_data)
 
if (!is.null(Q_best)) {
  pal_best <- make_palette(K_BEST)
  p_best   <- make_barplot(Q_best, pop_data, K_BEST, SPECIES, pal_best)
 
  out_best <- file.path(ADMIX_DIR, paste0("admixture_K", K_BEST, "_best.pdf"))
  ggsave(out_best, p_best,
         width  = max(8, nrow(pop_data) * 0.15 + 2),
         height = 5)
  cat("  Sauvegardé :", basename(out_best), "\n\n")
} else {
  cat("  AVERTISSEMENT : impossible de lire les fichiers .Q pour K =", K_BEST, "\n\n")
}
 
# =============================================================================
# 7. Barplots pour tous les K — assemblés en une seule page PDF
# =============================================================================
cat("--- Barplots tous les K ---\n")
 
K_values   <- sort(unique(cv_summary$K))
plot_list  <- list()
 
for (k in K_values) {
  Q_k <- read_best_Q(k, ADMIX_DIR, SPECIES, pop_data)
  if (is.null(Q_k)) {
    cat("  K =", k, ": fichiers .Q introuvables, ignoré\n")
    next
  }
  pal_k <- make_palette(k)
  p_k   <- make_barplot(Q_k, pop_data, k, SPECIES, pal_k)
 
  if (k == K_BEST) {
    p_k <- p_k +
      theme(plot.background = element_rect(colour    = "#D85A30",
                                           fill      = NA,
                                           linewidth = 1.2))
  }
  plot_list[[as.character(k)]] <- p_k
  cat("  K =", k, ": OK\n")
}
 
if (length(plot_list) > 0) {
  p_all <- wrap_plots(plot_list, ncol = 1) +
    plot_annotation(
      title = paste0(SPECIES, " — Structure génétique ADMIXTURE"),
      theme = theme(plot.title = element_text(face = "bold", size = 13))
    )
 
  out_all <- file.path(ADMIX_DIR, "admixture_all_K.pdf")
  ggsave(out_all, p_all,
         width  = max(10, nrow(pop_data) * 0.15 + 2),
         height = length(plot_list) * 4.0 + 1.5)
  cat("\n  Sauvegardé :", basename(out_all), "\n")
}
 
# =============================================================================
# 8. Résumé final
# =============================================================================
cat("\n========================================\n")
cat(" Analyse terminée.\n")
cat(" Meilleur K :", K_BEST, "\n")
cat(" Sorties dans :", ADMIX_DIR, "\n")
cat("   - CV_error_plot.pdf\n")
if (!is.null(Q_best))
  cat("   - admixture_K", K_BEST, "_best.pdf\n", sep = "")
if (length(plot_list) > 0)
  cat("   - admixture_all_K.pdf\n")
cat("========================================\n")
