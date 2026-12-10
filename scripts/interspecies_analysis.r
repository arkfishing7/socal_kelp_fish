#!/usr/bin/env Rscript


library(dplyr)
library(ggplot2)
library(readr)
library(tidyr)
library(ggrepel)


# getting linear regressions

out_dir <- "./results/tables"
in_dir <- "./data/processed/log_transformed"

species_long <- list.files(in_dir, pattern = "\\.csv", full.names = TRUE)
linear_reg <- list()

for (f in species_long) {
  long_data <- read.csv(f, check.names = FALSE)
  sp <- tools::file_path_sans_ext(basename(f))

  linear_reg[[sp]] <- long_data |>
  group_by(measurement) |>
  group_modify(~ {
      if (nrow(.x) < 3 || n_distinct(.x$Standard_Length_mm) < 2) return(tibble())
      fit <- lm(mm_or_count ~ Standard_Length_mm, data = .x)
      s <- summary(fit)
      tibble(slope     = coef(fit)[[2]],)
    }) |>
    ungroup() |>
    mutate(species = sp, .before = 1)
}

all_linear_reg <- bind_rows(linear_reg)
write.csv(all_linear_reg, file.path(out_dir, "lm_table.csv"), row.names = FALSE)


# scaling data and taking out bad fish
out_dir <- "./results/tables"
in_dir <- "./results/tables/lm_table.csv"

PCA_data <- read.csv(in_dir)
normalized_PCA_data <- PCA_data |>
  filter(!species %in% c("S_californiensis", "E_jacksoni", "M_californiensis", "O_californica")) |>
  mutate(slope_scaled = as.numeric(scale(slope)))
write.csv(normalized_PCA_data, file.path(out_dir, "normalized_lm.csv"), row.names = FALSE)

# transforming into wide format
wide_lm <- normalized_PCA_data |>
  filter(is.finite(slope_scaled)) |>
  select(species, measurement, slope_scaled) |>
  group_by(species, measurement) |>
  pivot_wider(names_from = measurement, values_from = slope_scaled)
write.csv(wide_lm, file.path(out_dir, "wide_lm.csv"), row.names = FALSE)

#creating pc components
out_dir <- "./results/tables/PCA_summary3"
in_file <- "./results/tables/wide_lm.csv"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

wide_lm2 <- read.csv(in_file, check.names = FALSE)

pca_input <- wide_lm2 |>
  select(-species) |>                                   # PCA needs numbers only
  select(where(~ !any(is.na(.x))))                 # drop measurements with any NA

pca_res <- prcomp(pca_input, scale. = TRUE)
summary(pca_res)

scores <- as.data.frame(pca_res$x)
write.csv(scores, file.path(out_dir, "pca_scores.csv"), row.names = TRUE)

variance_summary <- as.data.frame(summary(pca_res)$importance)
write.csv(variance_summary, file.path(out_dir, "pca_variance.csv"), row.names = TRUE)

loadings <- as.data.frame(pca_res$rotation)
write.csv(loadings, file.path(out_dir, "pca_loadings.csv"), row.names = TRUE)

scores <- as.data.frame(pca_res$x[, 1:2])
scores$species <- wide_lm2$species
write.csv(scores, file.path(out_dir, "labeled_pcs_scores3.csv"), row.names = TRUE)

# adding diet variable 
diet_table <- tribble(
  ~species,          ~diet,
  "A_holderi",       "carnivorous",
  "B_frenatus",      "carnivorous",
  "C_punctipinnis",  "omniverous",
  "G_elegans",  "carnivorous",
  "G_nigricans",  "omniverous",
  "H_argenteum",  "carnivorous",
  "H_rostratus",  "carnivorous",
  "P_clathratus",  "carnivorous",
  "P_integripinnis",  "carnivorous",
)

  scores <- scores |> left_join(diet_table, by = "species")

# Plotting out whole PCA 
out_dir <- "./results/figures/interspecies/PCA/"
pct <- round(100 * pca_res$sdev^2 / sum(pca_res$sdev^2), 1)

# 4. Plot
altered_PCAs <-
ggplot(scores, aes(PC1, PC2, color = diet, label = species)) +
  geom_point(size = 3) +
  geom_text_repel(size = 3, show.legend = FALSE) +
  labs(x = paste0("PC1 (", pct[1], "%)"),
       y = paste0("PC2 (", pct[2], "%)"),
       title = "PCA of growth rates in Southern California Kelp Fish",
       subtitle = "Each point represents one species, divided based on their main diet with PCA's",      
       color = "Diet") +
  theme_minimal()
ggsave(file.path(out_dir, "PCA3.png"), plot = altered_PCAs, width = 8, height = 6, dpi = 300)

## Craniofacial features

out_dir <- "./results/tables/PCA_summary_craniofacial"
in_file <- "./results/tables/wide_lm.csv"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

wide_lm2 <- read.csv(in_file, check.names = FALSE)

pca_input <- wide_lm2 |>
  select(-species) |>                                   # PCA needs numbers only
  select(Head_Height_mm, Head_Length_mm, Head_Width_mm, PCSA_area, Upper_jaw_protrusion_distance, Vertical_gape)

pca_res <- prcomp(pca_input, scale. = TRUE)
summary(pca_res)

scores <- as.data.frame(pca_res$x)
write.csv(scores, file.path(out_dir, "pca_scores.csv"), row.names = TRUE)

variance_summary <- as.data.frame(summary(pca_res)$importance)
write.csv(variance_summary, file.path(out_dir, "pca_variance.csv"), row.names = TRUE)

loadings <- as.data.frame(pca_res$rotation)
write.csv(loadings, file.path(out_dir, "pca_loadings.csv"), row.names = TRUE)

scores <- as.data.frame(pca_res$x[, 1:2])
scores$species <- wide_lm2$species
write.csv(scores, file.path(out_dir, "labeled_pcs_scores_craniofacial.csv"), row.names = TRUE)

diet_table <- tribble(
  ~species,          ~diet,
  "A_holderi",       "carnivorous",
  "B_frenatus",      "carnivorous",
  "C_punctipinnis",  "omniverous",
  "G_elegans",  "carnivorous",
  "G_nigricans",  "omniverous",
  "H_argenteum",  "carnivorous",
  "H_rostratus",  "carnivorous",
  "P_clathratus",  "carnivorous",
  "P_integripinnis",  "carnivorous",
)

  scores <- scores |> left_join(diet_table, by = "species")

out_dir <- "./results/figures/interspecies/PCA/"
pct <- round(100 * pca_res$sdev^2 / sum(pca_res$sdev^2), 1)

altered_PCAs <-
ggplot(scores, aes(PC1, PC2, color = diet, label = species)) +
  geom_point(size = 3) +
  geom_text_repel(size = 3, show.legend = FALSE) +
  labs(x = paste0("PC1 (", pct[1], "%)"),
       y = paste0("PC2 (", pct[2], "%)"),
       title = "Craniofacial PCA of growth rates in Southern California Kelp Fish",
       subtitle = "Each point represents one species, divided based on their main diet with PCA's",      
       color = "Diet") +
  theme_minimal()
ggsave(file.path(out_dir, "PCA_craniofacial.png"), plot = altered_PCAs, width = 8, height = 6, dpi = 300)

## Vertabrae Features

out_dir <- "./results/tables/PCA_summary_skeletal"
in_file <- "./results/tables/wide_lm.csv"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

wide_lm2 <- read.csv(in_file, check.names = FALSE)

pca_input <- wide_lm2 |>
  select(-species) |>                                   # PCA needs numbers only
  select(C_H, C_L, C_W, PC_H, PC_L, PC_W)

pca_res <- prcomp(pca_input, scale. = TRUE)
summary(pca_res)

scores <- as.data.frame(pca_res$x)
write.csv(scores, file.path(out_dir, "pca_scores.csv"), row.names = TRUE)

variance_summary <- as.data.frame(summary(pca_res)$importance)
write.csv(variance_summary, file.path(out_dir, "pca_variance.csv"), row.names = TRUE)

loadings <- as.data.frame(pca_res$rotation)
write.csv(loadings, file.path(out_dir, "pca_loadings.csv"), row.names = TRUE)

scores <- as.data.frame(pca_res$x[, 1:2])
scores$species <- wide_lm2$species
write.csv(scores, file.path(out_dir, "labeled_pcs_scores_skeletal.csv"), row.names = TRUE)

diet_table <- tribble(
  ~species,          ~diet,
  "A_holderi",       "carnivorous",
  "B_frenatus",      "carnivorous",
  "C_punctipinnis",  "omniverous",
  "G_elegans",  "carnivorous",
  "G_nigricans",  "omniverous",
  "H_argenteum",  "carnivorous",
  "H_rostratus",  "carnivorous",
  "P_clathratus",  "carnivorous",
  "P_integripinnis",  "carnivorous",
)

  scores <- scores |> left_join(diet_table, by = "species")

out_dir <- "./results/figures/interspecies/PCA/"
pct <- round(100 * pca_res$sdev^2 / sum(pca_res$sdev^2), 1)

altered_PCAs <-
ggplot(scores, aes(PC1, PC2, color = diet, label = species)) +
  geom_point(size = 3) +
  geom_text_repel(size = 3, show.legend = FALSE) +
  labs(x = paste0("PC1 (", pct[1], "%)"),
       y = paste0("PC2 (", pct[2], "%)"),
       title = "Vertabrae PCA of growth rates in Southern California Kelp Fish",
       subtitle = "Each point represents one species, divided based on their main diet with PCA's",      
       color = "Diet") +
  theme_minimal()
ggsave(file.path(out_dir, "PCA_skeletal.png"), plot = altered_PCAs, width = 8, height = 6, dpi = 300)

# dot-plot analysis

out_dir <- "./results/tables"

wide_lm <- normalized_PCA_data |>
  filter(is.finite(slope)) |>
  select(species, measurement, slope) |>
  group_by(species, measurement) |>
  pivot_wider(names_from = measurement, values_from = slope)
write.csv(wide_lm, file.path(out_dir, "wide_slopes.csv"), row.names = FALSE)

diet_table <- tribble(
  ~species,          ~diet,
  "A_holderi",       "carnivorous",
  "B_frenatus",      "carnivorous",
  "C_punctipinnis",  "omniverous",
  "E_jacksoni",  "carnivorous",
  "G_elegans",  "carnivorous",
  "G_nigricans",  "omniverous",
  "H_argenteum",  "carnivorous",
  "H_rostratus",  "carnivorous",
  "M_californiensis",  "omniverous",
  "O_californica",  "omniverous",
  "P_clathratus",  "carnivorous",
  "P_integripinnis",  "carnivorous",
  "S_californiensis",  "carnivorous",
)

  normalized_PCA_data <- normalized_PCA_data |> left_join(diet_table, by = "species")

## PCSA box plot


out_dir <- "./results/figures/interspecies/PCSA/"

keep <- c("PCSA_area", "PCSA_width", "PCSA_height") 

plot_data <- normalized_PCA_data |>
  filter(measurement %in% keep)

PCSA_box <-
  ggplot(plot_data, aes(x = measurement, y = slope, color = diet, label = species)) +
  geom_point(aes(color = diet), size = 3,
             position = position_jitter(width = 0.15, seed = 1)) +
  geom_text_repel(aes(label = species, color = diet), size = 3.5,
                  position = position_jitter(width = 0.15, seed = 1),
                  show.legend = FALSE) +
  labs(x = "Epaxial calculations",
       y = "Slope",
       color = "Diet",
       title = "Epaxial area box plot") +
  theme_minimal()
ggsave(file.path(out_dir, "Epaxial_dot_plot.png"), plot = PCSA_box, width = 8, height = 6, dpi = 300)


## WUIC box plot

out_dir <- "./results/figures/interspecies/WUIC/"

keep <- c("I_CC", "I_CPC", "WUIC") 

plot_data <- normalized_PCA_data |>
  filter(measurement %in% keep)

WUIC_box <-
  ggplot(plot_data, aes(x = measurement, y = slope, color = diet, label = species)) +
  geom_point(aes(color = diet), size = 3,
             position = position_jitter(width = 0.15, seed = 1)) +
  geom_text_repel(aes(label = species, color = diet), size = 3.5,
                  position = position_jitter(width = 0.15, seed = 1),
                  show.legend = FALSE) +
  labs(x = "Vertebral calculations",
       y = "Slope",
       color = "Diet",
       title = "Vertebrae box plot") +
  theme_minimal()
ggsave(file.path(out_dir, "WUIC_dot_plot.png"), plot = WUIC_box, width = 8, height = 6, dpi = 300)