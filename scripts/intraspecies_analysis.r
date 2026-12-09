#!/usr/bin/env Rscript

library(ggplot2)
library(dplyr)

# loking at slope relationships for all measurements broken up by species

out_dir <- "./results/figures/intraspecies/all"
in_dir <- "./data/processed/log_transformed"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

species_long <- list.files(in_dir, pattern = "\\.csv", full.names = TRUE)

for (f in species_long) {
    long_data <- read.csv(f, check.names = FALSE)
    IV <- long_data$Standard_Length #define independent variable
    DV <- long_data$mm_or_count
    standard_length_plot <- ggplot(long_data, aes(x = IV, y = DV, color = measurement)) + #defining my data set, axis, and lines
        geom_line()+ #gives me the line
        geom_point()+ #shows all the points
        labs(x="Standard Length", y="log_corrected_value")
    sp <- tools::file_path_sans_ext(basename(f))
        ggsave(file.path(out_dir, paste0("hist._", sp, ".png")), plot = standard_length_plot, width = 8, height = 6, dpi = 300)
}

# just the facials
out_dir <- "./results/figures/intraspecies/facial"
in_dir <- "./data/processed/log_transformed"

keep <- c("Head_Length_mm", "Eye_Length_mm", "Head_Height_mm", "PCSA_width", "PCSA_height", "PCSA_area", "Upper_jaw_protrusion_distance", "Vertical_gape", "Head_Width_mm")   # the measurements you want

for (f in species_long) {
  long_data <- read.csv(f, check.names = FALSE)

  plot_data <- long_data |>
    filter(measurement %in% keep)

  if (nrow(plot_data) == 0) next   # skip species with none of these measurements

  facial_plot <- ggplot(plot_data,
                                 aes(x = Standard_Length_mm, y = mm_or_count, color = measurement)) +
    geom_line() +
    geom_point() +
    labs(x = "Standard Length", y = "log_corrected_value")

  sp <- tools::file_path_sans_ext(basename(f))
  ggsave(file.path(out_dir, paste0("facial._", sp, ".png")),
         plot = facial_plot, width = 8, height = 6, dpi = 300)
}

# body proportions

out_dir <- "./results/figures/intraspecies/body"
in_dir <- "./data/processed/log_transformed"

keep <- c("Head_Length_mm", "Body_Length_mm", "Head_Height_mm", "PF_length_mm", "PF_width_mm", "Head_Width_mm", "Vertical_gape", "Body_Width_mm", "Body_Height_mm", "Height_at_Anus_mm", "Height_1/2_Tail_mm", "Height_1/4_Tail_mm", "Height_Base_Tail_mm")   # the measurements you want

for (f in species_long) {
  long_data <- read.csv(f, check.names = FALSE)

  plot_data <- long_data |>
    filter(measurement %in% keep)

  if (nrow(plot_data) == 0) next   # skip species with none of these measurements

  facial_plot <- ggplot(plot_data,
                                 aes(x = Standard_Length_mm, y = mm_or_count, color = measurement)) +
    geom_line() +
    geom_point() +
    labs(x = "Standard Length", y = "log_corrected_value")

  sp <- tools::file_path_sans_ext(basename(f))
  ggsave(file.path(out_dir, paste0("body._", sp, ".png")),
         plot = facial_plot, width = 8, height = 6, dpi = 300)
}

# vertebrae

out_dir <- "./results/figures/intraspecies/vertebrae"
in_dir <- "./data/processed/log_transformed"

keep <- c("C_H", "C_W", "C_L", "PC_H", "PC_W", "PC_L", "WUIC")   # the measurements you want

for (f in species_long) {
  long_data <- read.csv(f, check.names = FALSE)

  plot_data <- long_data |>
    filter(measurement %in% keep)

  if (nrow(plot_data) == 0) next   # skip species with none of these measurements

  facial_plot <- ggplot(plot_data,
                                 aes(x = Standard_Length_mm, y = mm_or_count, color = measurement)) +
    geom_line() +
    geom_point() +
    labs(x = "Standard Length", y = "log_corrected_value")

  sp <- tools::file_path_sans_ext(basename(f))
  ggsave(file.path(out_dir, paste0("vertebrae._", sp, ".png")),
         plot = facial_plot, width = 8, height = 6, dpi = 300)
}