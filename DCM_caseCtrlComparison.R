#!/usr/bin/env Rscript

## ----------------------------------------------------------
## DCM–EEG vs diagnosis (HC vs SSD)
## ----------------------------------------------------------

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tidyr)
  library(stringr)
  library(ggplot2)
})

options(stringsAsFactors = FALSE)
options(max.print = 1000)

## ----------------------------------------------------------
## 0) Helper: Capitalise first letter (replacement for Hmisc::capitalize)
## ----------------------------------------------------------
capitalize_first <- function(x) {
  paste0(toupper(substr(x, 1, 1)), substr(x, 2, nchar(x)))
}

## ----------------------------------------------------------
## 1) File paths (adapt to your project structure)
## ----------------------------------------------------------

base_dir        <- "."  # assume script is run in the directory with the input files

eeg_geno_file   <- file.path(base_dir, "EEG_genotypeId_donor_map.txt")
eeg_psd_file    <- file.path(base_dir, "2023-10-05_rsEEG_PSD_Table_withMeanofSignificantElectrodes.csv")
meta_file       <- file.path(base_dir, "FullMetaTable_0523.txt")

# DCM result files (exp011*.txt) living in base_dir
dcm_pattern     <- "exp011.*\\.txt$"

## ----------------------------------------------------------
## 2) Load core tables
## ----------------------------------------------------------

# EEG ID ↔ GenoID mapping
c_map <- read_tsv(eeg_geno_file, show_col_types = FALSE) %>%
  rename(EEG_ID = 1) %>%             # first column is EEG ID
  mutate(
    EEG_ID = str_replace_all(EEG_ID, " ", "")
  )

# Main EEG PSD table
main_tab <- read_csv(
  eeg_psd_file,
  comment = "",
  show_col_types = FALSE
) %>%
  mutate(
    Sex = str_replace_all(Sex, " ", "")
  )

# Meta table for Age / Sex / EEG codes
meta_dat <- read_tsv(
  meta_file,
  comment = "",
  show_col_types = FALSE
)

## ----------------------------------------------------------
## 3) Attach Age / Sex to EEG IDs using EEG.Code.* columns
## ----------------------------------------------------------

# Go to long format on EEG codes and map Age/Sex to each EEG_ID
meta_long <- meta_dat %>%
  select(starts_with("EEG.Code"), Age_All, Sex_All) %>%
  pivot_longer(
    cols = starts_with("EEG.Code"),
    names_to = "code_type",
    values_to = "EEG_ID"
  ) %>%
  filter(!is.na(EEG_ID), EEG_ID != "") %>%
  mutate(
    EEG_ID = str_replace_all(EEG_ID, " ", ""),
    Age_All = floor(as.numeric(Age_All)),
    Sex_All = Sex_All %>%
      toupper() %>%
      str_replace_all("W", "F")
  ) %>%
  distinct(EEG_ID, .keep_all = TRUE) %>%
  rename(Age = Age_All, Sex = Sex_All)

# Add Age / Sex to c_map
c_map <- c_map %>%
  left_join(meta_long %>% select(EEG_ID, Age, Sex), by = "EEG_ID")

## ----------------------------------------------------------
## 4) Load DCM result files (exp011…) and pick the one to analyse
## ----------------------------------------------------------

dcm_files <- list.files(
  path = base_dir,
  pattern = dcm_pattern,
  full.names = TRUE
)

if (length(dcm_files) == 0L) {
  stop("No DCM files matching pattern '", dcm_pattern, "' found in ", base_dir)
}

# Read all DCM files into a named list
dcm_list <- lapply(dcm_files, read_tsv, show_col_types = FALSE)
names(dcm_list) <- basename(dcm_files)

# In the original script, the 2nd file in the list was used (fList[[2]]).
# We keep this behaviour but make it explicit here.
d_frame <- dcm_list[[2]]

## ----------------------------------------------------------
## 5) Select EC EEGs for Absolute power, ica_automatic
## ----------------------------------------------------------

power_type <- c( "Absolute","Relative")
processing <- "ica_automatic"
freq_test  <- c("Alpha", "Beta", "Gamma1", "Gamma2", "Delta", "Theta")

k <- 2  # Absolute
i <- 1  # ica_automatic

sel_ec <- main_tab$Condition == "EC" &
  main_tab$Power == power_type[k] &
  main_tab$Prep_Type == processing

m_tab <- main_tab[sel_ec, ]

# Clean and harmonise sex; define a single EEG_ID from the three EEG codes
m_tab <- m_tab %>%
  mutate(
    Sex = Sex %>%
      toupper() %>%
      str_replace_all("W", "F"),
    EEG_ID = coalesce(EEG.Code.CDP, EEG.Code.MIMICSS, EEG.Code.CLM),
    EEG_ID = str_replace_all(EEG_ID, " ", "")
  ) %>%
  filter(!is.na(EEG_ID), EEG_ID != "")

# Map to genotype and covariates via c_map
m_tab <- c_map %>%
  inner_join(m_tab, by = "EEG_ID") %>%
  distinct(EEG_ID, .keep_all = TRUE)

## ----------------------------------------------------------
## 6) Merge DCM measures with EEG meta (via gId ↔ GenoID)
## ----------------------------------------------------------

if (!("gId" %in% colnames(d_frame))) {
  stop("d_frame must contain a 'gId' column (genotype ID).")
}
if (!("GenoID" %in% colnames(m_tab))) {
  stop("m_tab must contain a 'GenoID' column.")
}

joint_tab <- d_frame %>%
  inner_join(m_tab, by = c("gId" = "GenoID"))

# Cosmetics: capitalise column names (like Hmisc::capitalize)
names(joint_tab) <- capitalize_first(names(joint_tab))

# Diagnosis variable (HC/SSD) from Group_SSD
# Ensure Group_SSD exists and is a factor with 'HC' as reference if present
if (!("Group_SSD" %in% names(joint_tab))) {
  stop("Expected a 'Group_SSD' column in joint_tab.")
}

joint_tab <- joint_tab %>%
  mutate(
    Group_SSD = factor(Group_SSD),
    Dx = Group_SSD
  )

## ----------------------------------------------------------
## 7) Band-wise regression vs diagnosis (HC vs SSD)
## ----------------------------------------------------------

# Condition label used in output filenames
condition_label <- "Measured_Density_reprocessed_Neurite_Syn1Area"

# For each frequency band, regress band ~ Dx (HC vs SSD),
# with simple IQR-based outlier removal on the band.
p_res_mat <- sapply(freq_test, function(band) {
  if (!(band %in% names(joint_tab))) {
    warning("Band '", band, "' not found in joint_tab; returning NAs.")
    return(c(NA, NA, NA, NA))
  }
  
  y <- joint_tab[[band]]
  dx <- joint_tab$Dx
  
  # Outlier filtering on band
  lowV <- quantile(y, 0.25, na.rm = TRUE) - 1.5 * IQR(y, na.rm = TRUE)
  upV  <- quantile(y, 0.75, na.rm = TRUE) + 1.5 * IQR(y, na.rm = TRUE)
  indO <- y > lowV & y <= upV
  indO[is.na(indO)] <- FALSE
  
  if (sum(indO) < 15) {
    return(c(NA, NA, NA, NA))
  } else {
    form <- as.formula(paste0(band, " ~ Dx"))
    df   <- joint_tab[indO, , drop = FALSE]
    fit  <- lm(form, df)
    sfit <- summary(fit)
    
    # We assume Dx has a level 'SSD' and we want the contrast HC vs SSD
    coef_name <- "DxSSD"
    if (!(coef_name %in% rownames(sfit$coefficients))) {
      # Fallback: second row of coefficients if naming is unexpected
      coef_name <- rownames(sfit$coefficients)[2]
    }
    
    R        <- sqrt(sfit$r.squared)
    Estimate <- sfit$coefficients[coef_name, 1]
    SD       <- sfit$coefficients[coef_name, 2]
    Pvalue   <- sfit$coefficients[coef_name, 4]
    
    return(c(R, Estimate, SD, Pvalue))
  }
})

rownames(p_res_mat) <- c("R", "Estimate", "SD", "Pvalue")
colnames(p_res_mat) <- freq_test

# Save diagnosis comparison results
out_res_file <- file.path(
  base_dir,
  paste0("All_TestResults_DCM_", condition_label, "_diagnosis_v6.txt")
)
write.table(
  p_res_mat,
  out_res_file,
  quote = FALSE,
  sep = "\t"
)

## ----------------------------------------------------------
## 8) Quick band summaries (example: Theta by group)
## ----------------------------------------------------------

if ("Theta" %in% names(joint_tab)) {
  cat("Theta quantiles for HC:\n")
  print(quantile(joint_tab[joint_tab$Group_SSD == "HC", "Theta", drop = TRUE], na.rm = TRUE))
  cat("Theta quantiles for SSD:\n")
  print(quantile(joint_tab[joint_tab$Group_SSD == "SSD", "Theta", drop = TRUE], na.rm = TRUE))
}

## ----------------------------------------------------------
## 9) Violin+boxplots of bands by diagnosis (Wilcoxon p-values)
## ----------------------------------------------------------

pdf_file <- file.path(
  base_dir,
  paste0("DCM_diagnosis_", condition_label, "_v7.pdf")
)

pdf(file = pdf_file, width = 12, height = 10)

for (band in freq_test) {
  if (!(band %in% names(joint_tab))) {
    next
  }
  
  # Wilcoxon rank-sum test: band ~ Group_SSD
  w_p <- tryCatch(
    {
      stats::wilcox.test(
        as.formula(paste(band, "~ Group_SSD")),
        data = joint_tab
      )$p.value
    },
    error = function(e) NA_real_
  )
  
  p <- ggplot(joint_tab, aes(x = Group_SSD, y = .data[[band]])) +
    geom_violin(trim = FALSE) +
    geom_boxplot(width = 0.1) +
    ylab(paste0(band, " (p = ", signif(w_p, 3), ")")) +
    ggtitle(paste("Band:", band))
  
  print(p)
}

dev.off()
