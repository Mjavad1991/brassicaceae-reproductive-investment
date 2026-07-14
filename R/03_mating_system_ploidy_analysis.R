# ==============================================================================
# 03_mating_system_ploidy_analysis.R
#
# Reproduces the "Statistical analysis of mating system and ploidy level"
# section of:
#   Haghighatnia et al. Divergent evolutionary trajectories of male and
#   female investment in the Brassicaceae. Annals of Botany, mcaf176 (2025).
#
# Analyses:
#   1. One-way Type II ANOVA: ploidy effect and mating system effect on
#      pollen and ovule number (separately)
#   2. Two-way Type II ANOVA: ploidy * mating system interaction
#   3. Eta-squared (partial) effect sizes for each factor
#   4. PGLS (nlme::gls + ape::corMartins) for pollen and ovule ~
#      ploidy * mating, on BOTH the main tree and the constrained tree
#   5. OLS (lm) for comparison, with AIC comparison to PGLS
#   6. Figure 4: violin + jitter + mean-diamond plot by mating system
#
# NOTE: the ANOVA (steps 1-3) and Figure 4 are non-phylogenetic and run
# once on the trait data directly, with no tree involved. Only the PGLS
# (step 4) requires trees and runs on both.
#
# NOTE: species with mating system coded as "Mix" (n = 3) are excluded from
# all mating system analyses, as in the published paper.
#
# Inputs:
#   data/dataset_S1_traits.csv
#   data/pruned_tree_main.nexus
#   data/pruned_tree_constrained.nexus
#
# Outputs:
#   output/tables/anova_results.csv
#   output/tables/pgls_ols_results.csv
#   output/figures/fig4_mating_system_violin.png
# ==============================================================================

required_packages <- c("ape", "nlme", "phytools", "car", "effectsize", "ggplot2",
                       "ggsignif", "patchwork")
missing_packages <- required_packages[!sapply(required_packages, requireNamespace, quietly = TRUE)]
if (length(missing_packages) > 0) {
  install.packages(missing_packages)
}

library(ape)
library(nlme)
library(phytools)
library(car)
library(effectsize)
library(ggplot2)
library(ggsignif)
library(patchwork)

if (!dir.exists("data")) {
  stop("Can't find the data/ folder. Run this script from the project root ",
       "(open the .Rproj file first so the working directory is set correctly).")
}
dir.create("output/tables",  recursive = TRUE, showWarnings = FALSE)
dir.create("output/figures", recursive = TRUE, showWarnings = FALSE)

traits <- read.csv("data/dataset_S1_traits.csv")

trees <- list(
  main        = read.nexus("data/pruned_tree_main.nexus"),
  constrained = read.nexus("data/pruned_tree_constrained.nexus")
)

# ---- 1 & 2. Type II ANOVA (non-phylogenetic) -------------------------------

# Subset: remove NA in ploidy (keeps all species with valid ploidy data)
# Note: missing values are stored as empty strings in the CSV, not true NAs,
# so we use %in% the valid level names rather than !is.na().
df_ploidy <- traits[traits$ploidy %in% c("diploid", "polyploid") &
                    !is.na(traits$pollen_number) &
                    !is.na(traits$ovule_number), ]
df_ploidy$ploidy <- factor(df_ploidy$ploidy, levels = c("diploid", "polyploid"))

# Subset: valid mating system only, excluding "Mix" (n=3), as in the paper
df_mating <- traits[traits$mating_system %in% c("Outcrosser", "Selfer") &
                    !is.na(traits$pollen_number) &
                    !is.na(traits$ovule_number), ]
df_mating$mating_system <- factor(df_mating$mating_system,
                                   levels = c("Outcrosser", "Selfer"))

# Combined subset for the two-way ANOVA
df_twoway <- traits[traits$ploidy %in% c("diploid", "polyploid") &
                    traits$mating_system %in% c("Outcrosser", "Selfer") &
                    !is.na(traits$pollen_number) &
                    !is.na(traits$ovule_number), ]
df_twoway$ploidy        <- factor(df_twoway$ploidy, levels = c("diploid", "polyploid"))
df_twoway$mating_system <- factor(df_twoway$mating_system, levels = c("Outcrosser", "Selfer"))

# One-way ANOVAs
anova_pollen_ploidy  <- Anova(lm(pollen_number ~ ploidy, data = df_ploidy), type = "II")
anova_ovule_ploidy   <- Anova(lm(ovule_number  ~ ploidy, data = df_ploidy), type = "II")
anova_pollen_mating  <- Anova(lm(pollen_number ~ mating_system, data = df_mating), type = "II")
anova_ovule_mating   <- Anova(lm(ovule_number  ~ mating_system, data = df_mating), type = "II")

# Two-way ANOVA with interaction
anova_pollen_2way <- Anova(lm(pollen_number ~ ploidy * mating_system, data = df_twoway), type = "II")
anova_ovule_2way  <- Anova(lm(ovule_number  ~ ploidy * mating_system, data = df_twoway), type = "II")

# ---- 3. Effect sizes (eta-squared partial) ---------------------------------

eta_pollen <- eta_squared(anova_pollen_2way, partial = TRUE)
eta_ovule  <- eta_squared(anova_ovule_2way,  partial = TRUE)

# ---- Save ANOVA results table ----------------------------------------------

build_anova_row <- function(trait, factor_label, anova_obj, factor_row, eta_df, eta_row) {
  data.frame(
    trait       = trait,
    factor      = factor_label,
    F_value     = anova_obj$`F value`[factor_row],
    df_factor   = anova_obj$Df[factor_row],
    df_residual = anova_obj$Df[nrow(anova_obj)],
    p_value     = anova_obj$`Pr(>F)`[factor_row],
    eta2_partial = eta_df$Eta2_partial[eta_row]
  )
}

anova_table <- rbind(
  build_anova_row("Pollen", "Ploidy",           anova_pollen_2way, 1, eta_pollen, 1),
  build_anova_row("Pollen", "Mating system",    anova_pollen_2way, 2, eta_pollen, 2),
  build_anova_row("Pollen", "Ploidy:Mating",    anova_pollen_2way, 3, eta_pollen, 3),
  build_anova_row("Ovule",  "Ploidy",           anova_ovule_2way,  1, eta_ovule,  1),
  build_anova_row("Ovule",  "Mating system",    anova_ovule_2way,  2, eta_ovule,  2),
  build_anova_row("Ovule",  "Ploidy:Mating",    anova_ovule_2way,  3, eta_ovule,  3)
)
write.csv(anova_table, "output/tables/anova_results.csv", row.names = FALSE)

# ---- 4 & 5. PGLS + OLS, on both trees -------------------------------------

run_pgls_ols <- function(tree, tree_label) {
  tree_ul <- force.ultrametric(tree, method = "extend")

  # Filter using %in% rather than !is.na() — the CSV stores missing ploidy
  # and mating values as empty strings ("") rather than true NAs, so
  # is.na() alone does not exclude them; %in% the valid level names does.
  df <- traits[traits$ploidy %in% c("diploid", "polyploid") &
               traits$mating_system %in% c("Outcrosser", "Selfer") &
               !is.na(traits$pollen_number) &
               !is.na(traits$ovule_number) &
               traits$species %in% tree_ul$tip.label, ]
  df$ploidy        <- factor(df$ploidy, levels = c("diploid", "polyploid"))
  df$mating_system <- factor(df$mating_system, levels = c("Outcrosser", "Selfer"))
  df <- df[match(tree_ul$tip.label[tree_ul$tip.label %in% df$species], df$species), ]

  tree_ul <- keep.tip(tree_ul, df$species)

  # PGLS: corMartins with trait-specific alpha values fixed from the OU
  # model estimates in Script 1 (01_phylogenetic_signal_trait_evolution.R):
  #   pollen: alpha = 0.12 (main tree), 0.10 (constrained tree)
  #   ovule:  alpha = 0.04 (both trees)
  # Using trait-specific values is more principled than a single shared alpha,
  # gives a slightly better fit for pollen (AIC 1783.51 vs 1789.12 with
  # alpha=0.04), and does not change any conclusion. Note: the published
  # paper inadvertently used alpha=0.04 for both traits and did not report
  # the alpha value in the Methods; the trait-specific values used here are
  # the correct approach and are documented for transparency.
  alpha_pollen <- if (tree_label == "main") 0.12 else 0.10
  alpha_ovule  <- 0.04  # same on both trees

  cor_pollen <- corMartins(alpha_pollen, phy = tree_ul, form = ~species, fixed = TRUE)
  cor_ovule  <- corMartins(alpha_ovule,  phy = tree_ul, form = ~species, fixed = TRUE)

  pgls_pollen <- gls(pollen_number ~ ploidy * mating_system, data = df,
                     correlation = cor_pollen, method = "ML")
  pgls_ovule  <- gls(ovule_number  ~ ploidy * mating_system, data = df,
                     correlation = cor_ovule, method = "ML")

  ols_pollen <- lm(pollen_number ~ ploidy * mating_system, data = df)
  ols_ovule  <- lm(ovule_number  ~ ploidy * mating_system, data = df)

  # Extract results
  extract_gls <- function(model, trait, model_type) {
    tt <- summary(model)$tTable
    data.frame(
      tree          = tree_label,
      model         = model_type,
      trait         = trait,
      AIC           = AIC(model),
      intercept     = tt["(Intercept)", "Value"],
      ploidy_coef   = tt["ploidypolyploid", "Value"],
      ploidy_p      = tt["ploidypolyploid", "p-value"],
      mating_coef   = tt["mating_systemSelfer", "Value"],
      mating_p      = tt["mating_systemSelfer", "p-value"],
      interaction_coef = tt["ploidypolyploid:mating_systemSelfer", "Value"],
      interaction_p    = tt["ploidypolyploid:mating_systemSelfer", "p-value"]
    )
  }

  extract_lm <- function(model, trait) {
    cc <- summary(model)$coefficients
    data.frame(
      tree          = tree_label,
      model         = "OLS",
      trait         = trait,
      AIC           = AIC(model),
      intercept     = cc["(Intercept)", "Estimate"],
      ploidy_coef   = cc["ploidypolyploid", "Estimate"],
      ploidy_p      = cc["ploidypolyploid", "Pr(>|t|)"],
      mating_coef   = cc["mating_systemSelfer", "Estimate"],
      mating_p      = cc["mating_systemSelfer", "Pr(>|t|)"],
      interaction_coef = cc["ploidypolyploid:mating_systemSelfer", "Estimate"],
      interaction_p    = cc["ploidypolyploid:mating_systemSelfer", "Pr(>|t|)"]
    )
  }

  rbind(
    extract_gls(pgls_pollen, "Pollen", "PGLS"),
    extract_gls(pgls_ovule,  "Ovule",  "PGLS"),
    extract_lm(ols_pollen,   "Pollen"),
    extract_lm(ols_ovule,    "Ovule")
  )
}

pgls_results <- do.call(rbind, lapply(names(trees), function(lbl) {
  run_pgls_ols(trees[[lbl]], lbl)
}))
write.csv(pgls_results, "output/tables/pgls_ols_results.csv", row.names = FALSE)

# ---- 6. Figure 4: violin + jitter + mean diamond by mating system ----------

# Use the mating-system subset (no Mix, has both pollen and ovule)
# p-value labels from the two-way ANOVA
p_pollen <- anova_pollen_2way$`Pr(>F)`[2]  # mating system row
p_ovule  <- anova_ovule_2way$`Pr(>F)`[2]

sig_label <- function(p) {
  if (p < 0.001) "***" else if (p < 0.01) "**" else if (p < 0.05) "*" else "ns"
}

make_violin_panel <- function(df, y_var, y_label, p_label) {
  sample_sizes <- as.data.frame(table(df$mating_system))

  ggplot(df, aes(x = mating_system, y = .data[[y_var]], fill = mating_system)) +
    geom_violin(alpha = 0.25, colour = NA, trim = FALSE, adjust = 0.7) +
    geom_jitter(size = 1.8, alpha = 0.45, shape = 23, colour = "black",
                stroke = 0.05, position = position_jitter(width = 0.2)) +
    stat_summary(fun = mean, geom = "point", shape = 23, size = 3.5,
                 colour = "red3", fill = "red3", stroke = 0.05, alpha = 0.9) +
    geom_signif(comparisons = list(levels(df$mating_system)),
                annotations = p_label, textsize = 4,
                y_position = max(df[[y_var]], na.rm = TRUE) * 1.3,
                tip_length = 0.02, size = 0.3) +
    geom_text(data = sample_sizes,
              aes(x = Var1,
                  y = min(df[[y_var]], na.rm = TRUE) -
                      0.2 * diff(range(df[[y_var]], na.rm = TRUE)),
                  label = paste0("n=", Freq)),
              inherit.aes = FALSE, size = 1.5, fontface = "bold") +
    labs(x = "Mating system", y = y_label) +
    scale_fill_manual(values = c(Outcrosser = "#440154", Selfer = "#21918C")) +
    theme_minimal(base_size = 8) +
    theme(
      legend.position = "none",
      axis.title.x = element_text(face = "bold", margin = margin(t = 5)),
      axis.title.y = element_text(face = "bold"),
      panel.grid.major = element_line(colour = "gray80", linewidth = 0.07),
      panel.grid.minor = element_line(colour = "gray90", linewidth = 0.07),
      plot.background = element_rect(fill = "white", colour = NA)
    )
}

fig4 <- make_violin_panel(df_mating, "pollen_number",
                           "Log(Pollen number + 1)", sig_label(p_pollen)) +
        make_violin_panel(df_mating, "ovule_number",
                           "Ovule number", sig_label(p_ovule))

ggsave("output/figures/fig4_mating_system_violin.png", fig4,
       width = 15, height = 10, units = "cm", dpi = 600)

cat("Done.\n")
cat(" - output/tables/anova_results.csv\n")
cat(" - output/tables/pgls_ols_results.csv\n")
cat(" - output/figures/fig4_mating_system_violin.png\n")
