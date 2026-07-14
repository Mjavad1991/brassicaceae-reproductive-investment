# ==============================================================================
# 02_phylogenetic_independent_contrasts.R
#
# Reproduces the "Phylogenetically independent contrasts" section of:
#   Haghighatnia et al. Divergent evolutionary trajectories of male and
#   female investment in the Brassicaceae. Annals of Botany, mcaf176 (2025).
#
# For pollen number and ovule number, on BOTH the main tree and the
# constrained tree:
#   1. Phylogenetically independent contrasts (PICs) via ape::pic, based on
#      log(x + 1)-transformed trait values (BM model of evolution)
#   2. Linear regression of PIC(pollen) ~ PIC(ovule)
#   3. Pearson correlation between the PIC-transformed values
#   4. Scatterplot with regression line + 95% CI (Supplementary Figs S3 / S4)
#
# NOTE: two pieces present in the original working scripts are NOT
# reproduced here, since neither is described in the published Methods or
# Results:
#   - a non-phylogenetic (raw) log-log OLS correlation between pollen and
#     ovule number, computed before the PIC step
#   - a PGLS regression of pollen ~ ovule number via the `caper` package.
#     The paper's actual PGLS analysis (mating system/ploidy effects) uses a
#     different method - nlme::gls + ape::corMartins - see Script 3.
#
# Inputs:
#   data/dataset_S1_traits.csv
#   data/pruned_tree_main.nexus
#   data/pruned_tree_constrained.nexus
#
# Outputs:
#   output/tables/pic_correlation.csv
#   output/figures/figS3_pic_main.png
#   output/figures/figS4_pic_constrained.png
# ==============================================================================

required_packages <- c("ape", "ggplot2")
missing_packages <- required_packages[!sapply(required_packages, requireNamespace, quietly = TRUE)]
if (length(missing_packages) > 0) {
  install.packages(missing_packages)
}

library(ape)
library(ggplot2)

if (!dir.exists("data")) {
  stop("Can't find the data/ folder. Run this script from the project root ",
       "(open the .Rproj file first so the working directory is set correctly).")
}
dir.create("output/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("output/figures", recursive = TRUE, showWarnings = FALSE)

traits <- read.csv("data/dataset_S1_traits.csv")

trees <- list(
  main        = read.nexus("data/pruned_tree_main.nexus"),
  constrained = read.nexus("data/pruned_tree_constrained.nexus")
)

# ---- Helper: PIC analysis for one tree -------------------------------------

#' Computes PICs for log(pollen+1) and log(ovule+1) on one tree, fits the
#' regression and Pearson correlation, and returns everything needed for
#' both the results table and the scatterplot.
compute_pic_analysis <- function(tree, tree_label) {
  tr <- traits[match(tree$tip.label, traits$species), ]

  log_pollen <- setNames(log(tr$pollen_number + 1), tr$species)
  log_ovule  <- setNames(log(tr$ovule_number + 1), tr$species)

  pic_pollen <- pic(log_pollen, tree)
  pic_ovule  <- pic(log_ovule, tree)

  pic_data <- data.frame(pic_pollen = pic_pollen, pic_ovule = pic_ovule)

  reg  <- lm(pic_pollen ~ pic_ovule, data = pic_data)
  corr <- cor.test(pic_data$pic_ovule, pic_data$pic_pollen)

  list(
    tree_label  = tree_label,
    pic_data    = pic_data,
    regression  = reg,
    correlation = corr,
    summary_row = data.frame(
      tree        = tree_label,
      n_contrasts = nrow(pic_data),
      pearson_r   = unname(corr$estimate),
      p_value     = corr$p.value,
      intercept   = unname(coef(reg)[1]),
      slope       = unname(coef(reg)[2])
    )
  )
}

#' Builds the PIC scatterplot (Supplementary Fig. S3 / S4 style): points,
#' linear fit with 95% CI ribbon, and an r / P annotation.
plot_pic_scatter <- function(pic_result) {
  corr <- pic_result$correlation
  label <- sprintf("r = %.2f, P = %s",
                    unname(corr$estimate),
                    formatC(corr$p.value, format = "g", digits = 2))

  ggplot(pic_result$pic_data, aes(x = pic_ovule, y = pic_pollen)) +
    geom_point(shape = 21, size = 1.5, alpha = 0.6, colour = "black",
               fill = "#440154", stroke = 0.1) +
    geom_smooth(method = "lm", colour = "#56B4E9", fill = "#56B4E9",
                alpha = 0.2, linewidth = 0.5) +
    labs(x = "PIC (log ovule number)", y = "PIC (log pollen number)") +
    annotate("text", x = -Inf, y = Inf, label = label,
             hjust = -0.1, vjust = 1.5, size = 4) +
    theme_minimal(base_size = 11) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = "grey90")
    )
}

# ---- Run for both trees ----------------------------------------------------

pic_main        <- compute_pic_analysis(trees$main, "main")
pic_constrained <- compute_pic_analysis(trees$constrained, "constrained")

summary_table <- rbind(pic_main$summary_row, pic_constrained$summary_row)
write.csv(summary_table, "output/tables/pic_correlation.csv", row.names = FALSE)

ggsave("output/figures/figS3_pic_main.png", plot_pic_scatter(pic_main),
       width = 12, height = 9, units = "cm", dpi = 600)
ggsave("output/figures/figS4_pic_constrained.png", plot_pic_scatter(pic_constrained),
       width = 12, height = 9, units = "cm", dpi = 600)

cat("Done.\n")
cat(" - output/tables/pic_correlation.csv\n")
cat(" - output/figures/figS3_pic_main.png\n")
cat(" - output/figures/figS4_pic_constrained.png\n")
