library(ggplot2)
library(dplyr)
library(tidyr)
# Read the data from a file
orthogroups_df <- read.table(file.choose(), header = TRUE, stringsAsFactors = FALSE)
# Select species columns
selected_species <- colnames(orthogroups_df)[2:(ncol(orthogroups_df) - 1)]
# Convert values in the data to binary (0 or 1)
orthogroups_df[orthogroups_df > 0] <- 1

# 2. Define species columns in the order you want
# ---------------------------------------------------------
selected_species <- c(
  "Asper_GPI",
  "AspergillusNidulans_merged",
  "Beauveria_GPI",
  "Blasto_GPI",
  "Botrytis_GPI",
  "Cocci_GPI",
  "Cochlio_GPI",
  "Colleto_GPI",
  "Crypto_GPI",
  "FB_merged",
  "Fol_GPI",
  "Fov89_merged",
  "Fsol_GPI",
  "Fusarium_falci_GPI",
  "Fv_merged",
  "Histo_GPI",
  "Mucor_GPI",
  "Neuro_merged",
  "Penicillium_GPI",
  "Pyri_merged",
  "Sclerotinia_GPI",
  "Ustilago_GPI",
  "merged_AltSol",
  "merged_Saccharo"
)

# Check missing columns
missing_cols <- setdiff(selected_species, colnames(orthogroups_df))
if (length(missing_cols) > 0) {
  stop("Missing columns:\n", paste(missing_cols, collapse = "\n"))
}

# ---------------------------------------------------------
# 3. Keep only Orthogroup + species columns
# ---------------------------------------------------------
upset_df <- orthogroups_df[, c("Orthogroup", selected_species)]

# ---------------------------------------------------------
# 4. Convert counts to binary presence/absence
# ---------------------------------------------------------
upset_df[selected_species] <- lapply(
  upset_df[selected_species],
  function(x) ifelse(x > 0, 1, 0)
)

# ---------------------------------------------------------
# 5. Define intersections of interest
# ---------------------------------------------------------

# 1. All fungi
all_fungi <- c(
  "Asper_GPI",
  "AspergillusNidulans_merged",
  "Beauveria_GPI",
  "Blasto_GPI",
  "Botrytis_GPI",
  "Cocci_GPI",
  "Cochlio_GPI",
  "Colleto_GPI",
  "Crypto_GPI",
  "FB_merged",
  "Fol_GPI",
  "Fov89_merged",
  "Fsol_GPI",
  "Fusarium_falci_GPI",
  "Fv_merged",
  "Histo_GPI",
  "Mucor_GPI",
  "Neuro_merged",
  "Penicillium_GPI",
  "Pyri_merged",
  "Sclerotinia_GPI",
  "Ustilago_GPI",
  "merged_AltSol",
  "merged_Saccharo"
)

# 2. All Sordariomycetes
all_sordariomycetes <- c(
  "Beauveria_GPI",
  "Colleto_GPI",
  "FB_merged",
  "Fol_GPI",
  "Fov89_merged",
  "Fsol_GPI",
  "Fusarium_falci_GPI",
  "Fv_merged",
  "Neuro_merged",
  "Pyri_merged"
)

# 3. All Fusarium
all_fusarium <- c(
  "FB_merged",
  "Fol_GPI",
  "Fov89_merged",
  "Fsol_GPI",
  "Fusarium_falci_GPI",
  "Fv_merged"
)

# 4. FOSC
FOSC <- c(
  "Fol_GPI",
  "Fov89_merged"
)

# 5. FSSC
FSSC <- c(
  "FB_merged",
  "Fsol_GPI",
  "Fusarium_falci_GPI",
  "Fv_merged"
)

# 6. F. falciforme
F_falciforme <- c(
  "Fusarium_falci_GPI"
)

# 7. Fol
Fol <- c(
  "Fol_GPI"
)

# 8. Fov
Fov <- c(
  "Fov89_merged"
)

intersections <- list(
  all_fungi,
  all_sordariomycetes,
  all_fusarium,
  FOSC,
  FSSC,
  F_falciforme,
  Fol,
  Fov
)

upset(
  upset_df,
  sets = selected_species,
  nsets = length(selected_species),
  keep.order = TRUE,
  order.by = c("degree","freq" ),
  intersections = intersections,
  sets.x.label = "Total number of GPI-anchor genes",
  mainbar.y.label = "Number of overlapping orthogroups",
  matrix.color = "gray23",
  main.bar.color = "gray23",
  sets.bar.color = "darkolivegreen4",
  point.size = 2.5,
  line.size = 0.8,
  mb.ratio = c(0.6, 0.4),
  text.scale = 1.3
)

# ---------------------------------------------------------
# 7. Save as PDF
# ---------------------------------------------------------
pdf("GPI_Orthogroups_UpSet.pdf", width = 18, height = 9)

upset(
  upset_df,
  sets = selected_species,
  nsets = length(selected_species),
  keep.order = TRUE,
  order.by = c("freq", "degree"),
  intersections = intersections,
  sets.x.label = "Total number of GPI-anchor genes",
  mainbar.y.label = "Number of overlapping orthogroups",
  matrix.color = "gray23",
  main.bar.color = "gray23",
  sets.bar.color = "darkolivegreen4",
  point.size = 2.5,
  line.size = 0.8,
  mb.ratio = c(0.6, 0.4),
  text.scale = 1.3
)

dev.off()

# ---------------------------------------------------------
# 8. Save as PNG
# ---------------------------------------------------------
png("GPI_Orthogroups_UpSet.png", width = 3600, height = 1800, res = 250)

upset(
  upset_df,
  sets = selected_species,
  nsets = length(selected_species),
  keep.order = TRUE,
  order.by = c("freq", "degree"),
  intersections = intersections,
  sets.x.label = "Total number of GPI-anchor genes",
  mainbar.y.label = "Number of overlapping orthogroups",
  matrix.color = "gray23",
  main.bar.color = "gray23",
  sets.bar.color = "darkolivegreen4",
  point.size = 2.5,
  line.size = 0.8,
  mb.ratio = c(0.6, 0.4),
  text.scale = 1.3
)

dev.off()
