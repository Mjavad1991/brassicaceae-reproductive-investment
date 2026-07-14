# ==============================================================================
# 00_geographic_map.R
#
# Produces Supplementary Figure S1 of:
#   Haghighatnia et al. Divergent evolutionary trajectories of male and
#   female investment in the Brassicaceae. Annals of Botany, mcaf176 (2025).
#
# Figure S1: geographical distribution of the 43 cultivated species based on
# population-level sampling, shown on a map of Europe/West Asia with three
# inset panels for outlying regions (Canary Islands, Iceland, China).
#
# Inputs:
#   data/dataset_S2_pollen_environment.csv
#   data/dataset_S2_ovule_environment.csv
#
# Outputs:
#   output/figures/figS1_geographic_map.png
# ==============================================================================

required_packages <- c("ggplot2", "dplyr", "tidyr", "maps",
                       "rnaturalearth", "rnaturalearthdata",
                       "ggspatial", "cowplot")
missing_packages <- required_packages[!sapply(required_packages, requireNamespace, quietly = TRUE)]
if (length(missing_packages) > 0) {
  install.packages(missing_packages)
}

library(ggplot2)
library(dplyr)
library(tidyr)
library(rnaturalearth)
library(rnaturalearthdata)
library(ggspatial)
library(cowplot)

if (!dir.exists("data")) {
  stop("Can't find the data/ folder. Run this script from the project root ",
       "(open the .Rproj file first so the working directory is set correctly).")
}
dir.create("output/figures", recursive = TRUE, showWarnings = FALSE)

# ---- Load data ---------------------------------------------------------------
# Dataset S2 uses descriptive lowercase column names; rename to match the
# original map script's conventions (N = latitude, E = longitude).
load_s2 <- function(path) {
  df <- read.csv(path, stringsAsFactors = FALSE)
  names(df)[names(df) == "latitude"]   <- "N"
  names(df)[names(df) == "longitude"]  <- "E"
  names(df)[names(df) == "species"]    <- "SPECIES"
  names(df)[names(df) == "individual"] <- "INDIVIDUAL"
  df
}

ovule_data  <- load_s2("data/dataset_S2_ovule_environment.csv")
pollen_data <- load_s2("data/dataset_S2_pollen_environment.csv")

# ---- Deduplicate to one row per individual -----------------------------------
prep_pops <- function(df) {
  df <- df[!duplicated(df$INDIVIDUAL), c("SPECIES", "INDIVIDUAL", "N", "E")]
  # Split INDIVIDUAL (format: "Genus_species_POPCODE_INDn") into
  # species (everything up to last underscore group) and population
  df <- tidyr::separate(df, INDIVIDUAL,
                        into = c("species", "population"),
                        sep = "_", extra = "merge")
  df
}

ovule_final  <- prep_pops(ovule_data)
pollen_final <- prep_pops(pollen_data)

# Combine ovule and pollen populations, keep unique sampling locations
all_pops <- dplyr::bind_rows(ovule_final, pollen_final) %>%
  dplyr::distinct(population, .keep_all = TRUE)

# ---- World base map ----------------------------------------------------------
world <- ne_countries(scale = "medium", returnclass = "sf")

main_map <- ggplot() +
  geom_rect(aes(xmin = -180, xmax = 180, ymin = -90, ymax = 90),
            fill = "aliceblue", color = NA) +
  geom_sf(data = world, fill = "#f0e6d6", color = "grey60", linewidth = 0.2) +
  geom_point(data = all_pops, aes(x = E, y = N),
             color = "#0072B2", size = 1.6) +
  coord_sf(xlim = c(-10, 60), ylim = c(25, 65), expand = FALSE) +
  annotation_north_arrow(location = "tl", which_north = "true",
                         style = north_arrow_fancy_orienteering,
                         height = unit(1.2, "cm"), width = unit(1.2, "cm")) +
  annotation_scale(location = "bl", width_hint = 0.25) +
  theme_minimal(base_size = 14) +
  theme(legend.position = "none",
        panel.grid.major = element_line(color = "grey90",
                                        linetype = "dotted", linewidth = 0.2),
        panel.grid.minor = element_blank())

# ---- Inset regions -----------------------------------------------------------
china     <- all_pops %>% dplyr::filter(E > 100)
canary    <- all_pops %>% dplyr::filter(E > -20 & E < -10 & N > 25 & N < 35)
iceland   <- all_pops %>% dplyr::filter(N > 60 & E < -10)

make_inset <- function(data, xlim, ylim) {
  ggplot() +
    geom_rect(aes(xmin = -180, xmax = 180, ymin = -90, ymax = 90),
              fill = "aliceblue", color = NA) +
    geom_sf(data = world, fill = "#f0e6d6", color = "grey60", linewidth = 0.2) +
    geom_point(data = data, aes(x = E, y = N),
               color = "#0072B2", size = 1.6) +
    coord_sf(xlim = xlim, ylim = ylim, expand = FALSE) +
    theme_void() +
    theme(
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
      panel.grid.major = element_line(color = "grey90",
                                      linetype = "dotted", linewidth = 0.2),
      panel.background = element_rect(fill = NA, color = NA)
    )
}

inset_china   <- make_inset(china,   xlim = c(100, 125), ylim = c(25, 45))
inset_canary  <- make_inset(canary,  xlim = c(-20, -15), ylim = c(26, 30))
inset_iceland <- make_inset(iceland, xlim = c(-25, -10), ylim = c(60, 75))

# ---- Compose full figure -----------------------------------------------------
full_plot <- ggdraw(xlim = c(0, 1), ylim = c(0, 1)) +
  draw_plot(main_map,      x = 0,    y = 0,    width = 1,   height = 1) +
  draw_plot(inset_canary,  x = 0.01, y = 0.01, width = 0.2, height = 0.2) +
  draw_plot(inset_china,   x = 0.80, y = 0.78, width = 0.2, height = 0.2) +
  draw_plot(inset_iceland, x = 0.02, y = 0.75, width = 0.2, height = 0.2) +
  draw_label("Canary Islands", x = 0.08,  y = 0.22, hjust = 0, vjust = 0,
             size = 10, fontface = "bold") +
  draw_label("China",          x = 0.885, y = 0.75, hjust = 0, vjust = 0,
             size = 10, fontface = "bold") +
  draw_label("Iceland",        x = 0.105, y = 0.96, hjust = 0, vjust = 0,
             size = 10, fontface = "bold")

# ---- Save --------------------------------------------------------------------
ggsave("output/figures/figS1_geographic_map.png",
       plot = full_plot,
       width = 15, height = 8, units = "cm", dpi = 600, bg = "white")

cat("Done.\n")
cat(" - output/figures/figS1_geographic_map.png\n")
