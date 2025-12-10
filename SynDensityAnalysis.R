#!/usr/bin/env Rscript

## ----------------------------------------------------------
## Synapse density analysis: merge, normalize & summarize
## ----------------------------------------------------------

## Packages -------------------------------------------------
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(lme4)
  library(lmerTest)
})

options(max.print = 1000)

## ----------------------------------------------------------
## 1) Load data
## ----------------------------------------------------------

syn_cx5  <- read_tsv("SHANK3_SYN1_wellLevel_results_updated_all.txt")
syn_conf <- read_tsv("Confocal_SYN1_PSD95_all_processed_covSlipLevel_batchNormalized.txt")
id_map   <- read_tsv("Final_idMapping_all_iPSC_synDens.txt")

# Ensure we have a clean donor column
id_map <- id_map %>%
  mutate(donor = as.character(donor))

## ----------------------------------------------------------
## 2) Harmonise donor IDs
## ----------------------------------------------------------

syn_cx5 <- syn_cx5 %>%
  mutate(
    Donor = dplyr::recode(
      Donor,
      "HDF6" = "A18945",
      "N1"   = "No1",
      "CLM5" = "MS22",
      "CLM3" = "MS16",
      "CLM14" = "MS21"
    )
  )

syn_conf <- syn_conf %>%
  mutate(
    donor = dplyr::recode(
      donor,
      "CMNGN2" = "C_M_V13"
    )
  )

## ----------------------------------------------------------
## 3) Batch-normalise CX5 measurements (outlier-trimmed mean)
## ----------------------------------------------------------

# all numeric feature columns from column 9 onward
cx5_feature_cols <- names(syn_cx5)[9:ncol(syn_cx5)]

syn_cx5_norm <- syn_cx5 %>%
  group_by(batch) %>%
  mutate(
    across(
      all_of(cx5_feature_cols),
      ~ {
        x <- .
        low  <- quantile(x, 0.25, na.rm = TRUE) - 1.5 * IQR(x, na.rm = TRUE)
        high <- quantile(x, 0.75, na.rm = TRUE) + 1.5 * IQR(x, na.rm = TRUE)
        inlier <- x >= low & x <= high
        inlier[is.na(inlier)] <- FALSE
        batch_mean <- mean(x[inlier], na.rm = TRUE)
        x / batch_mean
      }
    )
  ) %>%
  ungroup()

## Features to bring along in final frame
pars <- c("Neurite_Syn1Count",
          "Neurite_Syn1Area",
          "CB_TotalArea",
          "Neurite_TotalArea")

## ----------------------------------------------------------
## 4) Build unified well-level frame (CX5 + Confocal)
## ----------------------------------------------------------

# CX5 part
f_frame_cx5 <- syn_cx5_norm %>%
  transmute(
    donor     = Donor,
    diagnosis = diagnosis,
    platform  = "CX5",
    batch     = batch,
    across(all_of(pars))
  )

# Confocal part – map to same column names
f_frame_conf <- syn_conf %>%
  transmute(
    donor     = donor,
    diagnosis = NA_character_,  # will be filled from id_map
    platform  = "Confocal",
    batch     = batch,
    Neurite_Syn1Count   = Count_RelateObjects_Neurite_Syn1,
    Neurite_Syn1Area    = AreaOccupied_AreaOccupied_CellImage_Neurite_Syn1,
    CB_TotalArea        = AreaOccupied_AreaOccupied_CellImage_Soma_mask,
    Neurite_TotalArea   = AreaOccupied_AreaOccupied_CellImage_Neurite_mask
  ) %>%
  # fill diagnosis from id_map
  left_join(id_map %>% select(donor, diagnosis), by = "donor",
            suffix = c("", ".idmap")) %>%
  mutate(
    diagnosis = coalesce(diagnosis.idmap, diagnosis)
  ) %>%
  select(-diagnosis.idmap)

# Combine
f_frame <- bind_rows(f_frame_cx5, f_frame_conf)

# Save combined well-level data
write_tsv(f_frame, "All_merged_synDens_wellLevel_final.txt")

## ----------------------------------------------------------
## 5) Donor-level aggregation with outlier filtering
## ----------------------------------------------------------

# metrics for donor-level summary
donor_metrics <- c("Neurite_Syn1Count", "Neurite_Syn1Area", "CB_TotalArea")

# Compute IQR-based inlier flags for each metric across all wells
for (m in donor_metrics) {
  x <- f_frame[[m]]
  low  <- quantile(x, 0.25, na.rm = TRUE) - 1.5 * IQR(x, na.rm = TRUE)
  high <- quantile(x, 0.75, na.rm = TRUE) + 1.5 * IQR(x, na.rm = TRUE)
  inlier <- x >= low & x <= high
  inlier[is.na(inlier)] <- FALSE
  f_frame[[paste0(m, "_inlier")]] <- inlier
}

# Donor-level means after filtering outliers
d_frame <- f_frame %>%
  group_by(donor) %>%
  summarise(
    Neurite_Syn1Count = mean(
      Neurite_Syn1Count[Neurite_Syn1Count_inlier],
      na.rm = TRUE
    ),
    Neurite_Syn1Area = mean(
      Neurite_Syn1Area[Neurite_Syn1Area_inlier],
      na.rm = TRUE
    ),
    CB_TotalArea = mean(
      CB_TotalArea[CB_TotalArea_inlier],
      na.rm = TRUE
    ),
    .groups = "drop"
  )

# Add diagnosis and any other donor-level annotations from id_map
d_frame <- id_map %>%
  inner_join(d_frame, by = "donor")

# Save donor-level table
write_tsv(d_frame, "All_merged_synDens_donorLevel_outlierFiltered.txt")

## ----------------------------------------------------------
## 6) Mixed-effects model on well-level data
## ----------------------------------------------------------

# model uses well-level data (f_frame)
m1 <- lmer(
  Neurite_Syn1Area ~ CB_TotalArea + platform + diagnosis + (1 | donor),
  data = f_frame
)

print(summary(m1))

## ----------------------------------------------------------
## 7) Donor-level plots
## ----------------------------------------------------------

pdf(file = "Donor_levelResults.pdf", width = 12, height = 10)

p1 <- ggplot(d_frame, aes(x = diagnosis, y = Neurite_Syn1Count)) +
  geom_violin(position = position_dodge(0.9), trim = FALSE) +
  geom_boxplot(position = position_dodge(0.9), width = 0.1) +
  ylab("Neurite_Syn1Count") +
  ggtitle(paste0("Neurite_Syn1Count (n = ", nrow(d_frame), ")")) +
  theme_bw()

print(p1)

p2 <- ggplot(d_frame, aes(x = diagnosis, y = Neurite_Syn1Area)) +
  geom_violin(position = position_dodge(0.9), trim = FALSE) +
  geom_boxplot(position = position_dodge(0.9), width = 0.1) +
  ylab("Neurite_Syn1Area") +
  ggtitle(paste0("Neurite_Syn1Area (n = ", nrow(d_frame), ")")) +
  theme_bw()

print(p2)

dev.off()
