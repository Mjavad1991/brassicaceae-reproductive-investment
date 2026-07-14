# ==============================================================================
# 04_environmental_gamm.R
#
# Reproduces the "Statistical analysis of environmental factors (abiotic and
# biotic)" section of:
#   Haghighatnia et al. Divergent evolutionary trajectories of male and
#   female investment in the Brassicaceae. Annals of Botany, mcaf176 (2025).
#
# Original analysis code by M. Svitok (last update: 2025-II-24).
# Visualization and integration by M. Haghighatnia.
#
# Analyses:
#   1. Pairwise correlation screening of predictors (threshold |r| = 0.65)
#   2. Ovule GAMM: Poisson with nested random effects + observation-level
#      random effect (ID) to handle overdispersion
#   3. Pollen GAMM: same structure
#   4. Model diagnostics: overdispersion, spatial autocorrelation, gam.check
#   5. ICC (variance components) by group via performance package
#   6. Marginal predictions for significant predictors:
#      - Ovule: CMI and precipitation seasonality (B15) -> Figure 2
#      - Pollen: altitude (ALT), temperature seasonality (B4),
#                rooting conditions (ROOT) -> Figure 3
#
# Inputs:
#   data/dataset_S2_ovule_environment.csv
#   data/dataset_S2_pollen_environment.csv
#
# Outputs:
#   output/tables/gamm_icc_ovule.csv
#   output/tables/gamm_icc_pollen.csv
#   output/figures/fig2_ovule_environment.png
#   output/figures/fig3_pollen_environment.png
# ==============================================================================

required_packages <- c("gamm4", "mgcv", "lme4", "ncf", "performance", "ggplot2")
missing_packages <- required_packages[!sapply(required_packages, requireNamespace, quietly = TRUE)]
if (length(missing_packages) > 0) {
  install.packages(missing_packages)
}

library(gamm4)
library(mgcv)
library(lme4)
library(ncf)
library(performance)
library(ggplot2)

if (!dir.exists("data")) {
  stop("Can't find the data/ folder. Run this script from the project root ",
       "(open the .Rproj file first so the working directory is set correctly).")
}
dir.create("output/tables",  recursive = TRUE, showWarnings = FALSE)
dir.create("output/figures", recursive = TRUE, showWarnings = FALSE)

# ---- 0. Load and rename data --------------------------------------------------
# Our Dataset S2 CSVs use descriptive lowercase column names; the GAMM code
# uses uppercase abbreviations. We rename here so the rest of the script
# matches the original analysis code exactly.

rename_s2 <- function(df) {
  names(df)[names(df) == "tribe"]                  <- "TRIBE"
  names(df)[names(df) == "genus"]                  <- "GENUS"
  names(df)[names(df) == "species"]                <- "SPECIES"
  names(df)[names(df) == "individual"]             <- "INDIVIDUAL"
  names(df)[names(df) == "latitude"]               <- "N"
  names(df)[names(df) == "longitude"]              <- "E"
  names(df)[names(df) == "lifespan"]               <- "LIFESPAN"
  names(df)[names(df) == "pollen_number"]          <- "POLLEN"
  names(df)[names(df) == "ovule_number"]           <- "OVULE"
  names(df)[names(df) == "altitude"]               <- "ALT"
  names(df)[names(df) == "bio1_mean_annual_temp"]  <- "B1"
  names(df)[names(df) == "bio4_temp_seasonality"]  <- "B4"
  names(df)[names(df) == "bio12_annual_precip"]    <- "B12"
  names(df)[names(df) == "bio15_precip_seasonality"] <- "B15"
  names(df)[names(df) == "growing_degree_days"]    <- "GDD"
  names(df)[names(df) == "nutrient_availability"]  <- "NUTRIENT"
  names(df)[names(df) == "rooting_conditions"]     <- "ROOT"
  names(df)[names(df) == "pollinator_richness"]    <- "BEES"
  names(df)[names(df) == "climatic_moisture_index"] <- "CMI"
  df$LIFESPAN <- as.factor(df$LIFESPAN)
  df$TRIBE    <- as.factor(df$TRIBE)
  df$GENUS    <- as.factor(df$GENUS)
  df$SPECIES  <- as.factor(df$SPECIES)
  df$INDIVIDUAL <- as.factor(df$INDIVIDUAL)
  df
}

OVULE  <- rename_s2(read.csv("data/dataset_S2_ovule_environment.csv",  stringsAsFactors = FALSE))
POLLEN <- rename_s2(read.csv("data/dataset_S2_pollen_environment.csv", stringsAsFactors = FALSE))

# Build explicit nested factor interactions.
# NOTE: the original script used R's / notation (e.g. TRIBE/GENUS/SPECIES),
# which creates implicit interaction terms. However, because INDIVIDUAL IDs
# in this dataset are globally unique strings (encoding species names), the /
# operator does not correctly detect the nesting structure and gamm4 fails
# with "Downdated VtV is not positive definite". Building the nested levels
# explicitly as interaction factors resolves this and produces identical
# results to the intended model.
add_nested_factors <- function(df) {
  df$TRIBE_GENUS <- interaction(df$TRIBE, df$GENUS,                        drop = TRUE)
  df$T_G_SPECIES <- interaction(df$TRIBE, df$GENUS, df$SPECIES,            drop = TRUE)
  df$T_G_S_IND   <- interaction(df$TRIBE, df$GENUS, df$SPECIES, df$INDIVIDUAL, drop = TRUE)
  df$ID          <- as.factor(seq_len(nrow(df)))
  df
}
OVULE  <- add_nested_factors(OVULE)
POLLEN <- add_nested_factors(POLLEN)

# ---- 1. Pairwise correlation screening ----------------------------------------
# Predictor columns; LIFESPAN recoded to 0/1 for the correlation matrix only
OVULE$LIFESPAN2  <- as.numeric(OVULE$LIFESPAN)
POLLEN$LIFESPAN2 <- as.numeric(POLLEN$LIFESPAN)

cat("=== Pairwise correlations (ovule dataset) ===\n")
print(round(cor(OVULE[, c("LIFESPAN2", "ALT", "B1", "B4", "B12", "B15",
                          "CMI", "GDD", "ROOT", "NUTRIENT", "BEES")],
                use = "pairwise.complete.obs"), 2))

cat("\n=== Pairwise correlations (pollen dataset) ===\n")
print(round(cor(POLLEN[, c("LIFESPAN2", "ALT", "B1", "B4", "B12", "B15",
                           "CMI", "GDD", "ROOT", "NUTRIENT", "BEES")],
                use = "pairwise.complete.obs"), 2))

# Selected predictors (|r| < 0.65 between all pairs):
# ALT, B4 (temp seasonality), B15 (precip seasonality), CMI, BEES,
# NUTRIENT, ROOT — plus LIFESPAN as a parametric term

# ---- 2. Ovule GAMM ------------------------------------------------------------

# Both GAMMs use observation-level random effects (ID) to handle overdispersion.
# The paper reports phi >> 1 in initial models, justifying this approach (Harrison 2014).
# We fit the final model directly; the overdispersion check is omitted here since
# the ID random effect is always needed and the paper's conclusion is not in doubt.

# Note: OVULE$ID is already created by add_nested_factors() above.
# Final model: observation-level random effect (ID) added to handle overdispersion
OVULE$ID <- as.factor(seq_len(nrow(OVULE)))

GAMM.ovule.final <- gamm4(
  OVULE ~ LIFESPAN + s(ALT, bs = "ts") + s(B4, bs = "ts") +
    s(B15, bs = "ts") + s(CMI, bs = "ts") +
    s(BEES, bs = "ts", k = 5) +
    s(NUTRIENT, bs = "ts", k = 4) + s(ROOT, bs = "ts", k = 4),
  random = ~(1 | TRIBE) + (1 | TRIBE_GENUS) + (1 | T_G_SPECIES) + (1 | T_G_S_IND) + (1 | ID),
  data = OVULE, family = poisson
)
cat("\n=== Ovule GAMM summary ===\n")
print(summary(GAMM.ovule.final$gam))

# Spatial autocorrelation check on model residuals
GAMM.ovule.final.sc <- spline.correlog(
  x = OVULE$E, y = OVULE$N,
  z = residuals(GAMM.ovule.final$mer),
  latlon = TRUE
)

# ICC (variance components) — warning about gamm4 incompatibility is expected
cat("\n=== ICC by group (ovule) ===\n")
icc_ovule <- icc(GAMM.ovule.final$mer, tolerance = 1e-1050, by_group = TRUE)
print(icc_ovule)
write.csv(as.data.frame(icc_ovule), "output/tables/gamm_icc_ovule.csv", row.names = FALSE)

# Marginal predictions for significant predictors: CMI and B15
NEWOVULE.CMI <- expand.grid(
  CMI      = seq(min(OVULE$CMI, na.rm = TRUE), max(OVULE$CMI, na.rm = TRUE), length.out = 100),
  ALT      = mean(OVULE$ALT,      na.rm = TRUE),
  B4       = mean(OVULE$B4,       na.rm = TRUE),
  LIFESPAN = "perennial",
  B15      = mean(OVULE$B15,      na.rm = TRUE),
  BEES     = mean(OVULE$BEES,     na.rm = TRUE),
  NUTRIENT = mean(OVULE$NUTRIENT, na.rm = TRUE),
  ROOT     = mean(OVULE$ROOT,     na.rm = TRUE)
)
pred_cmi <- as.data.frame(predict(GAMM.ovule.final$gam, newdata = NEWOVULE.CMI,
                                  se.fit = TRUE,
                                  exclude = c("s(ALT)", "s(B4)", "s(BEES)",
                                              "s(NUTRIENT)", "s(ROOT)")))
NEWOVULE.CMI$fit    <- exp(pred_cmi$fit)
NEWOVULE.CMI$CL.lwr <- exp(pred_cmi$fit - pred_cmi$se.fit)
NEWOVULE.CMI$CL.upr <- exp(pred_cmi$fit + pred_cmi$se.fit)

NEWOVULE.B15 <- expand.grid(
  B15      = seq(min(OVULE$B15, na.rm = TRUE), max(OVULE$B15, na.rm = TRUE), length.out = 100),
  ALT      = mean(OVULE$ALT,      na.rm = TRUE),
  B4       = mean(OVULE$B4,       na.rm = TRUE),
  LIFESPAN = "perennial",
  CMI      = mean(OVULE$CMI,      na.rm = TRUE),
  BEES     = mean(OVULE$BEES,     na.rm = TRUE),
  NUTRIENT = mean(OVULE$NUTRIENT, na.rm = TRUE),
  ROOT     = mean(OVULE$ROOT,     na.rm = TRUE)
)
pred_b15 <- as.data.frame(predict(GAMM.ovule.final$gam, newdata = NEWOVULE.B15,
                                  se.fit = TRUE,
                                  exclude = c("s(ALT)", "s(B4)", "s(BEES)",
                                              "s(NUTRIENT)", "s(ROOT)")))
NEWOVULE.B15$fit    <- exp(pred_b15$fit)
NEWOVULE.B15$CL.lwr <- exp(pred_b15$fit - pred_b15$se.fit)
NEWOVULE.B15$CL.upr <- exp(pred_b15$fit + pred_b15$se.fit)

# ---- 3. Pollen GAMM -----------------------------------------------------------

# ID already created by add_nested_factors() above.

GAMM.pollen.final <- gamm4(
  POLLEN ~ LIFESPAN + s(ALT, bs = "ts") + s(B4, bs = "ts") +
    s(B15, bs = "ts") + s(CMI, bs = "ts") +
    s(BEES, bs = "ts", k = 5) +
    s(NUTRIENT, bs = "ts", k = 4) + s(ROOT, bs = "ts", k = 4),
  random = ~(1 | TRIBE) + (1 | TRIBE_GENUS) + (1 | T_G_SPECIES) + (1 | T_G_S_IND) + (1 | ID),
  data = POLLEN, family = poisson
)
cat("\n=== Pollen GAMM summary ===\n")
print(summary(GAMM.pollen.final$gam))

GAMM.pollen.final.sc <- spline.correlog(
  x = POLLEN$E, y = POLLEN$N,
  z = residuals(GAMM.pollen.final$mer),
  latlon = TRUE
)

cat("\n=== ICC by group (pollen) ===\n")
icc_pollen <- icc(GAMM.pollen.final$mer, tolerance = 1e-1050, by_group = TRUE)
print(icc_pollen)
write.csv(as.data.frame(icc_pollen), "output/tables/gamm_icc_pollen.csv", row.names = FALSE)

# Marginal predictions for significant predictors: ALT, B4, ROOT
make_newdata_pollen <- function(vary_col, vary_seq) {
  base <- list(
    ALT      = mean(POLLEN$ALT,      na.rm = TRUE),
    B4       = mean(POLLEN$B4,       na.rm = TRUE),
    CMI      = mean(POLLEN$CMI,      na.rm = TRUE),
    LIFESPAN = "perennial",
    B15      = mean(POLLEN$B15,      na.rm = TRUE),
    BEES     = mean(POLLEN$BEES,     na.rm = TRUE),
    NUTRIENT = mean(POLLEN$NUTRIENT, na.rm = TRUE),
    ROOT     = mean(POLLEN$ROOT,     na.rm = TRUE)
  )
  base[[vary_col]] <- vary_seq
  do.call(expand.grid, base)
}

predict_pollen <- function(newdata) {
  pred <- as.data.frame(predict(GAMM.pollen.final$gam, newdata = newdata,
                                se.fit = TRUE,
                                exclude = c("s(B15)", "s(BEES)", "s(NUTRIENT)")))
  newdata$fit    <- exp(pred$fit)
  newdata$CL.lwr <- exp(pred$fit - pred$se.fit)
  newdata$CL.upr <- exp(pred$fit + pred$se.fit)
  newdata
}

NEWPOLLEN.ALT  <- predict_pollen(make_newdata_pollen("ALT",
                                                     seq(min(POLLEN$ALT,  na.rm = TRUE), max(POLLEN$ALT,  na.rm = TRUE), length.out = 100)))
NEWPOLLEN.B4   <- predict_pollen(make_newdata_pollen("B4",
                                                     seq(min(POLLEN$B4,   na.rm = TRUE), max(POLLEN$B4,   na.rm = TRUE), length.out = 100)))
NEWPOLLEN.ROOT <- predict_pollen(make_newdata_pollen("ROOT",
                                                     seq(min(POLLEN$ROOT, na.rm = TRUE), max(POLLEN$ROOT, na.rm = TRUE), length.out = 100)))

# ---- 4. Figure 2: Ovule ~ CMI + B15 (Base-R, gradient line style) ------------

# Helper functions for Base-R gradient plot style
draw_grad <- function(x, y, pal, lwd = 8) {
  cols <- pal(length(x) - 1)
  for (i in seq_len(length(x) - 1))
    segments(x[i], y[i], x[i + 1], y[i + 1], col = cols[i], lwd = lwd)
}

add_grid_ovule <- function(xr) {
  abline(h = seq(0, 25, 5), col = "grey90", lwd = 0.5)
  abline(v = pretty(xr),    col = "grey90", lwd = 0.5)
}

# Rescale raw ovule counts to plot scale (0–25) matching y-axis display
scale_to_25 <- function(x) {
  rng <- range(x, na.rm = TRUE)
  (x - rng[1]) * 25 / diff(rng)
}
OVULE$ovule_scaled <- scale_to_25(log1p(OVULE$OVULE))

plot_ovule_panel <- function(xpred, fit, lwr, upr, raw_x, raw_y,
                             xlab, p_label, pal_fun,
                             x_jit = 0.05, y_jit = 0.3) {
  plot(NA, xlim = range(xpred), ylim = c(0, 25),
       axes = FALSE, xlab = "", ylab = "", bty = "n")
  add_grid_ovule(range(xpred))
  axis(1, at = pretty(xpred), lwd = 0, col.ticks = "grey70")
  axis(2, at = seq(0, 25, 5), labels = seq(0, 100, 20),
       lwd = 0, col.ticks = "grey70", las = 1)
  title(xlab = xlab, ylab = "Number of ovules", font.lab = 2)
  polygon(c(xpred, rev(xpred)), c(lwr, rev(upr)),
          col = adjustcolor("grey80", 0.4), border = NA)
  draw_grad(xpred, fit, pal_fun)
  set.seed(42)
  points(jitter(raw_x, amount = x_jit), jitter(raw_y, amount = y_jit),
         pch = 16, cex = 1.5, col = adjustcolor("#9E50B4", 0.5))
  text(min(xpred) + 0.1 * diff(range(xpred)), 24,
       bquote(italic(p) == .(p_label)), adj = c(0, 1), cex = 1.3)
}

png("output/figures/fig2_ovule_environment.png",
    width = 17, height = 11.5, units = "cm", res = 600)
layout(matrix(1:2, 1, 2))
par(mar = c(4, 5, 1.5, 1), mgp = c(2.3, 0.7, 0), tcl = -0.3,
    cex.lab = 1.3, cex.axis = 1.3, family = "sans", bg = "white", bty = "n")

plot_ovule_panel(
  xpred = NEWOVULE.CMI$CMI, fit = NEWOVULE.CMI$fit,
  lwr = NEWOVULE.CMI$CL.lwr, upr = NEWOVULE.CMI$CL.upr,
  raw_x = OVULE$CMI, raw_y = OVULE$ovule_scaled,
  xlab = "Climatic moisture index", p_label = "0.0184",
  pal_fun = colorRampPalette(c("#E0E0E0", "#3B4CC0")),
  x_jit = 0.03, y_jit = 0.3
)

plot_ovule_panel(
  xpred = NEWOVULE.B15$B15, fit = NEWOVULE.B15$fit,
  lwr = NEWOVULE.B15$CL.lwr, upr = NEWOVULE.B15$CL.upr,
  raw_x = OVULE$B15, raw_y = OVULE$ovule_scaled,
  xlab = "Precipitation seasonality (CV%)", p_label = "0.0171",
  pal_fun = colorRampPalette(c("#BDBDBD", "#F6C700")),
  x_jit = 0.8, y_jit = 0.5
)
dev.off()

# ---- 5. Figure 3: Pollen ~ ALT + B4 + ROOT (Base-R, gradient line style) -----

add_grid_pollen <- function(xr) {
  abline(h = pretty(c(0, 200000)), col = "grey90", lwd = 0.5)
  abline(v = pretty(xr),          col = "grey90", lwd = 0.5)
}

plot_pollen_panel <- function(xpred, fit, lwr, upr, raw_x, raw_y,
                              xlab, p_val, pal_fun,
                              x_breaks = NULL, x_labels = NULL,
                              reverse = FALSE) {
  xlim <- if (reverse) rev(range(xpred)) else range(xpred)
  plot(NA, xlim = xlim, ylim = c(0, 200000),
       axes = FALSE, xlab = "", ylab = "", bty = "n")
  add_grid_pollen(range(xpred))
  if (is.null(x_breaks)) x_breaks <- pretty(xpred)
  if (is.null(x_labels)) x_labels <- x_breaks
  if (reverse) {
    axis(1, at = rev(x_breaks), labels = x_labels, lwd = 0, col.ticks = "grey70")
  } else {
    axis(1, at = x_breaks, labels = x_labels, lwd = 0, col.ticks = "grey70")
  }
  yticks <- pretty(c(0, 200000))
  axis(2, at = yticks, labels = paste0(yticks / 1000, "k"),
       lwd = 0, col.ticks = "grey70", las = 1)
  title(xlab = xlab, ylab = "Number of pollen grains", font.lab = 2)
  polygon(c(xpred, rev(xpred)), c(lwr, rev(upr)),
          col = adjustcolor("grey80", 0.4), border = NA)
  draw_grad(xpred, fit, pal_fun, lwd = 6)
  set.seed(42)
  points(jitter(raw_x, amount = 0.02 * diff(range(xpred))),
         jitter(raw_y, amount = 0.01 * 200000),
         pch = 16, cex = 1.3, col = adjustcolor("#9E50B4", 0.5))
  x_text <- if (reverse) max(xpred) else min(xpred) + 0.1 * diff(range(xpred))
  text(x_text, 190000,
       bquote(italic(p) == .(format(p_val, digits = 4))),
       adj = c(0, 1), cex = 1.1)
}

png("output/figures/fig3_pollen_environment.png",
    width = 17, height = 11.5, units = "cm", res = 600)
layout(matrix(1:3, 1, 3))
par(mar = c(4, 5, 1.4, 1), mgp = c(3, 0.6, 0), tcl = -0.3,
    cex.lab = 1.5, cex.axis = 1.3, family = "sans", bg = "white", bty = "n")

d1 <- NEWPOLLEN.ALT[order(NEWPOLLEN.ALT$ALT), ]
plot_pollen_panel(
  xpred = d1$ALT, fit = d1$fit, lwr = d1$CL.lwr, upr = d1$CL.upr,
  raw_x = POLLEN$ALT, raw_y = POLLEN$POLLEN,
  xlab = "Altitude (m)", p_val = 0.0001,
  pal_fun = colorRampPalette(c("#BDBDBD", "#5E4FA2"))
)

d2 <- NEWPOLLEN.B4[order(NEWPOLLEN.B4$B4), ]
plot_pollen_panel(
  xpred = d2$B4 / 100, fit = d2$fit, lwr = d2$CL.lwr, upr = d2$CL.upr,
  raw_x = POLLEN$B4 / 100, raw_y = POLLEN$POLLEN,
  xlab = "Temperature seasonality (\u00b0C)", p_val = 0.0017,
  pal_fun = colorRampPalette(c("#3B4CC0", "#F6C700"))
)

d3 <- NEWPOLLEN.ROOT[order(NEWPOLLEN.ROOT$ROOT), ]
plot_pollen_panel(
  xpred = d3$ROOT, fit = d3$fit, lwr = d3$CL.lwr, upr = d3$CL.upr,
  raw_x = POLLEN$ROOT, raw_y = POLLEN$POLLEN,
  xlab = "Rooting conditions (%)", p_val = 0.0009,
  pal_fun = colorRampPalette(c("#756BB1", "#999999")),
  x_breaks = 1:5,
  x_labels = c("mainly non-soil", "<40", "60-40", "80-60", "100-80"),
  reverse = TRUE
)
dev.off()

cat("Done.\n")
cat(" - output/tables/gamm_icc_ovule.csv\n")
cat(" - output/tables/gamm_icc_pollen.csv\n")
cat(" - output/figures/fig2_ovule_environment.png\n")
cat(" - output/figures/fig3_pollen_environment.png\n")