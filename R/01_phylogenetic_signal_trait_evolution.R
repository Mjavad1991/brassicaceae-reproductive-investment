# ==============================================================================
# 01_phylogenetic_signal_trait_evolution.R
#
# Reproduces the "Phylogenetic signal and trait evolution" section of:
#   Haghighatnia et al. Divergent evolutionary trajectories of male and
#   female investment in the Brassicaceae. Annals of Botany, mcaf176 (2025).
#
# Covers, for pollen number and ovule number, on BOTH the main tree and the
# constrained tree:
#   1. Phylogenetic signal  - Blomberg's K and Pagel's lambda (+ LR test)
#   2. Trait evolution models - BM / OU / EB, compared by AIC and AIC weight
#   3. Ancestral state reconstruction (ML) and continuous trait mapping
#   4. Figure 1 (main tree) / Supplementary Figure S2 (constrained tree)
#
# NOTE: The phylogenetic reconstruction itself (alignment, IQ-TREE, BEAST
# dating) is NOT part of this repository - it is archived separately on OSF
# (https://doi.org/10.17605/OSF.IO/XMREJ). This script starts from the
# already-pruned, already-dated 158-species trees in data/.
#
# Inputs  (relative to project root):
#   data/dataset_S1_traits.csv
#   data/pruned_tree_main.nexus
#   data/pruned_tree_constrained.nexus
#
# Outputs:
#   output/tables/phylogenetic_signal.csv
#   output/tables/trait_evolution_models.csv
#   output/figures/fig1_pollen_ovule_evolution_main.png
#   output/figures/figS2_pollen_ovule_evolution_constrained.png
# ==============================================================================

# ---- Required packages ----------------------------------------------------
# Installs anything missing, so the script runs on a fresh R setup with no
# manual setup step beyond this.
required_packages <- c("ape", "phytools", "geiger")
missing_packages <- required_packages[!sapply(required_packages, requireNamespace, quietly = TRUE)]
if (length(missing_packages) > 0) {
  install.packages(missing_packages)
}

library(ape)
library(phytools)
library(geiger)

set.seed(1)  # for the Blomberg's K randomization test (1000 randomizations)

# ---- 0. Setup -----------------------------------------------------------

if (!dir.exists("data")) {
  stop("Can't find the data/ folder. Run this script from the project root ",
       "(open the .Rproj file first so the working directory is set correctly).")
}
dir.create("output/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("output/figures", recursive = TRUE, showWarnings = FALSE)

# Published colour scheme (verified pixel-for-pixel against the published
# Figure 1: blue #0072B2 / orange #D55E00 for the alpha-sigma^2 bar insets;
# blue-grey-gold for the tree gradient).
COL_BAR    <- c("#0072B2", "#D55E00")
COL_GRADIENT <- c("#0072B2", "#999999", "#E69F00")

traits <- read.csv("data/dataset_S1_traits.csv")
traits$log_pollen <- log(traits$pollen_number + 1)
traits$log_ovule  <- log(traits$ovule_number + 1)

trees <- list(
  main        = read.nexus("data/pruned_tree_main.nexus"),
  constrained = read.nexus("data/pruned_tree_constrained.nexus")
)

TRAITS <- c("log_pollen", "log_ovule")
TRAIT_LABELS <- c(log_pollen = "Pollen number", log_ovule = "Ovule number")

# ---- 1. Helper functions --------------------------------------------------

#' Force a tree to be exactly ultrametric.
#' Dated trees from treePL/BEAST can carry tiny floating-point rounding
#' that makes ape/phytools' strict ultrametricity check fail; this
#' stretches tip edges to equalize root-to-tip distance (phytools'
#' "extend" method), matching what the original analysis scripts did.
force_ultrametric <- function(tree) {
  phytools::force.ultrametric(tree, method = "extend")
}

#' Pull one trait column from `traits`, aligned to `tree`'s tip order,
#' as a named numeric vector (required by phytools/geiger functions).
get_trait_vector <- function(tree, trait_col) {
  tr <- traits[match(tree$tip.label, traits$species), ]
  stats::setNames(tr[[trait_col]], tr$species)
}

# ---- 2. Phylogenetic signal: Blomberg's K and Pagel's lambda --------------

compute_phylo_signal <- function(tree, tree_label) {
  rows <- lapply(TRAITS, function(trait_name) {
    y <- get_trait_vector(tree, trait_name)
    
    k_res      <- phylosig(tree, y, method = "K", test = TRUE, nsim = 1000)
    lambda_res <- phylosig(tree, y, method = "lambda", test = TRUE)
    
    # Note: some phytools versions don't return $LR directly - compute it
    # from the fitted vs. null (lambda = 0) log-likelihoods, which is what
    # LR actually is: LR = 2 * (logL - logL0).
    LR_stat <- 2 * (lambda_res$logL - lambda_res$logL0)
    
    data.frame(
      tree        = tree_label,
      trait       = unname(TRAIT_LABELS[trait_name]),
      blomberg_K  = k_res$K,
      K_pvalue    = k_res$P,
      pagel_lambda = lambda_res$lambda,
      lambda_logL  = lambda_res$logL,
      LR_stat      = LR_stat,
      LR_pvalue    = lambda_res$P
    )
  })
  do.call(rbind, rows)
}

# ---- 3. Trait evolution models: BM / OU / EB ------------------------------

#' Fits BM, EB and OU models for both traits on one tree.
#' Returns the AIC comparison table, plus everything Figure 1 needs
#' (ancestral state reconstructions and contMap objects) so the model
#' fitting is only done once per tree.
compute_trait_evolution <- function(tree, tree_label) {
  tree_ul <- force_ultrametric(tree)
  tree_ul <- ladderize(tree_ul, right = FALSE)
  
  aic_rows <- list()
  anc_results <- list()
  
  for (trait_name in TRAITS) {
    y <- get_trait_vector(tree_ul, trait_name)
    
    bm <- fitContinuous(tree_ul, y, model = "BM")
    # EB (early burst) commonly hits its parameter boundary ("a") when the
    # data don't show an early-burst pattern - geiger warns about this, but
    # it's an expected result here, not a bug: the paper itself reports EB
    # as the worst-supported model for both traits on both trees.
    eb <- fitContinuous(tree_ul, y, model = "EB")
    ou <- fitContinuous(tree_ul, y, model = "OU")
    
    aic_vals <- c(BM = bm$opt$aic, EB = eb$opt$aic, OU = ou$opt$aic)
    aic_w    <- aic.w(aic_vals)
    
    aic_rows[[trait_name]] <- data.frame(
      tree       = tree_label,
      trait      = unname(TRAIT_LABELS[trait_name]),
      model      = names(aic_vals),
      AIC        = as.numeric(aic_vals),
      AIC_weight = as.numeric(aic_w)
    )
    
    ancestral <- fastAnc(tree_ul, y, vars = TRUE, CI = TRUE)
    cmap <- contMap(tree_ul, y, plot = FALSE, res = 800)
    cmap <- setMap(cmap, COL_GRADIENT)
    
    anc_results[[trait_name]] <- list(
      contmap  = cmap,
      alpha    = ou$opt$alpha,
      sigsq    = ou$opt$sigsq,
      ancestral = ancestral
    )
  }
  
  list(
    tree_ul   = tree_ul,
    aic_table = do.call(rbind, aic_rows),
    results   = anc_results
  )
}

# ---- 4. Figure 1 / Figure S2 plotting -------------------------------------

#' Draws one alpha/sigma^2 bar inset at the current plot position.
draw_param_bars <- function(alpha, sigsq, side = c("left", "right")) {
  side <- match.arg(side)
  bar_pos <- barplot(
    c(alpha, sigsq),
    names.arg = c(expression(alpha), expression(sigma^2)),
    col = COL_BAR, ylim = c(0, 0.8),
    cex.names = 1, cex.axis = 1, las = 1,
    yaxt = "n", border = NA
  )
  axis(side = if (side == "left") 2 else 4,
       at = seq(0, 0.8, by = 0.2), las = 1, cex.axis = 0.7, lwd = 2)
  text(x = bar_pos, y = c(alpha, sigsq) + 0.05,
       labels = sprintf("%.2f", c(alpha, sigsq)), cex = 0.8)
}

#' Draws a time-axis scale bar (in mybp) below a contMap tree plot.
draw_time_axis <- function(cmap_tree, reverse = FALSE) {
  h <- max(nodeHeights(cmap_tree))
  ticks <- pretty(c(0, h), n = 6)
  ticks <- ticks[ticks <= h]
  tick_pos <- if (reverse) ticks else h - ticks
  
  line_y <- -0.7
  lines(x = c(0, h), y = rep(line_y, 2), lwd = 2, col = "black")
  segments(x0 = tick_pos, y0 = line_y - 0.2, x1 = tick_pos, y1 = line_y + 0.2, col = "black")
  text(x = tick_pos, y = line_y - 1.2, labels = rev(ticks), cex = 0.9)
  text(x = mean(range(tick_pos)), y = line_y - 3.2, labels = "Time (mybp)", cex = 0.9, font = 2)
}

#' Builds the full two-panel Figure 1 / Figure S2 (pollen left, ovule right,
#' with alpha/sigma^2 bar insets) on whatever graphics device is currently open.
plot_evolution_figure <- function(trait_evolution) {
  pollen <- trait_evolution$results$log_pollen
  ovule  <- trait_evolution$results$log_ovule
  
  # Every element below sets its own `fig` region explicitly (page-relative
  # 0-1 coordinates) rather than relying on mfrow's automatic panel-advance,
  # which is fragile once you start overlaying inset bar charts on top of
  # a panel via `new = TRUE`.
  
  # -- Pollen tree (left half of the page) --
  # A generous top margin (9 lines) reserves real blank space above the
  # tree for the bar inset, rather than the inset overlapping the tree's
  # topmost branches.
  par(fig = c(0, 0.5, 0, 1), mar = c(3, 2, 9, 1))
  plot(pollen$contmap, sig = 1, fsize = c(0.6, 1), lwd = c(3, 3),
       legend = FALSE, ftype = "off", outline = FALSE)
  draw_time_axis(pollen$contmap$tree)
  mtext("Pollen number evolution", side = 3, line = 1, cex = 1, font = 2)
  
  # -- Pollen alpha/sigma^2 bar inset (overlaid, top-left, in the reserved margin) --
  par(fig = c(0.03, 0.24, 0.83, 0.99), mar = c(2, 3, 1, 1), new = TRUE, mgp = c(3, 0.7, 0))
  draw_param_bars(pollen$alpha, pollen$sigsq, side = "left")
  
  # -- Ovule tree (right half of the page) --
  par(fig = c(0.5, 1, 0, 1), mar = c(3, 1, 9, 2), new = TRUE)
  plot(ovule$contmap, direction = "leftwards", sig = 1, fsize = c(0.6, 1),
       lwd = c(3, 3), legend = FALSE, ftype = "off", outline = FALSE)
  draw_time_axis(ovule$contmap$tree, reverse = TRUE)
  mtext("Ovule number evolution", side = 3, line = 1, cex = 1, font = 2)
  
  # -- Ovule alpha/sigma^2 bar inset (overlaid, top-right, in the reserved margin) --
  par(fig = c(0.76, 0.97, 0.83, 0.99), mar = c(2, 3, 1, 2), new = TRUE, mgp = c(3, 0.7, 0))
  draw_param_bars(ovule$alpha, ovule$sigsq, side = "right")
}

#' Saves plot_evolution_figure() to a PNG file at publication resolution.
save_evolution_figure <- function(trait_evolution, path) {
  png(path, width = 17.3, height = 20, units = "cm", res = 600)
  plot_evolution_figure(trait_evolution)
  dev.off()
}

# ---- 5. Run everything, for both trees ------------------------------------

signal_table <- do.call(rbind, lapply(names(trees), function(lbl) {
  compute_phylo_signal(trees[[lbl]], lbl)
}))
write.csv(signal_table, "output/tables/phylogenetic_signal.csv", row.names = FALSE)

trait_evolution_main        <- compute_trait_evolution(trees$main, "main")
trait_evolution_constrained <- compute_trait_evolution(trees$constrained, "constrained")

aic_table <- rbind(trait_evolution_main$aic_table, trait_evolution_constrained$aic_table)
write.csv(aic_table, "output/tables/trait_evolution_models.csv", row.names = FALSE)

save_evolution_figure(trait_evolution_main,
                      "output/figures/fig1_pollen_ovule_evolution_main.png")
save_evolution_figure(trait_evolution_constrained,
                      "output/figures/figS2_pollen_ovule_evolution_constrained.png")

cat("Done.\n")
cat(" - output/tables/phylogenetic_signal.csv\n")
cat(" - output/tables/trait_evolution_models.csv\n")
cat(" - output/figures/fig1_pollen_ovule_evolution_main.png\n")
cat(" - output/figures/figS2_pollen_ovule_evolution_constrained.png\n")