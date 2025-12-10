#!/usr/bin/env Rscript

## ----------------------------------------------------------
## EEG–DCM sensitivity analysis and synaptic density links
## ----------------------------------------------------------

## Packages -------------------------------------------------
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tidyr)
  library(stringr)
  library(ggplot2)
  library(reshape2)  # for melt (could be replaced by tidyr::pivot_longer)
  library(qvalue)
})

options(max.print = 1000)

## ----------------------------------------------------------
## 0) File paths (adapt as needed)
## ----------------------------------------------------------

eeg_genotype_file  <- "EEG_genotypeId_donor_map.txt"
eeg_psd_file       <- "2023-10-05_rsEEG_PSD_Table_withMeanofSignificantElectrodes.csv"
meta_file          <- "FullMetaTable_0523.txt"

sensitivity_dir    <- "SensitivityAnalysis"
syn_density_file   <- file.path(
  sensitivity_dir,
  "All_merged_synDens_revisionFinal_0611.txt"
)

## ----------------------------------------------------------
## 1) Load and prepare core tables
## ----------------------------------------------------------

# EEG ID ↔ genotype/donor map
c_map <- read_tsv(eeg_genotype_file, show_col_types = FALSE) %>%
  rename(EEG_ID = 1) %>%                # first column is EEG ID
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

# Full meta with covariates (age, sex, EEG codes)
meta <- read_tsv(
  meta_file,
  comment = "",
  show_col_types = FALSE
)

## ----------------------------------------------------------
## 2) Attach Age / Sex to EEG IDs using any EEG code column
## ----------------------------------------------------------

# Meta contains EEG.Code.MIMICSS, EEG.Code.CDP, EEG.Code.CLM
# We go to long format to map AGE/SEX to each EEG_ID
meta_long <- meta %>%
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
  distinct(EEG_ID, .keep_all = TRUE)

# Add age / sex to c_map
c_map <- c_map %>%
  left_join(
    meta_long %>% select(EEG_ID, Age = Age_All, Sex = Sex_All),
    by = "EEG_ID"
  )

## ----------------------------------------------------------
## 3) Build DCM sensitivity matrix (combine exp011 txt files)
## ----------------------------------------------------------

# List all sensitivity files matching exp011*.txt
sens_files <- list.files(
  sensitivity_dir,
  pattern = "exp011.*\\.txt$",
  full.names = TRUE
)

if (length(sens_files) == 0L) {
  stop("No sensitivity files (exp011*.txt) found in '", sensitivity_dir, "'.")
}

# Use a clean label for each file that will prefix its columns
sens_labels <- basename(sens_files)

sens_labels <- sens_labels %>%
  str_replace("abs", "Absolute") %>%
  str_replace("rel", "Relative")

# Third token (split by space) is used as key label (replicates original code)
file_keys <- vapply(
  sens_labels,
  function(x) str_split(x, " ", simplify = TRUE)[, 3],
  FUN.VALUE = character(1)
)

names(sens_files) <- file_keys

# Load synaptic density donor table used for matching
syn_dat <- read_tsv(syn_density_file, show_col_types = FALSE)

# Original code: rDat[,2] = gsub("X", "", rDat[,2])
# We assume column 2 is some genotype ID with potential 'X' prefix
syn_dat[[2]] <- str_replace_all(syn_dat[[2]], "X", "")

# syn_dat[,c(1,2)] were "donor" and a genotype/ipsId column
# We keep that structure and rely on column names already being correct.
syn_key <- syn_dat[, c(1, 2)]

## Combine all sensitivity result files into one wide table (f_dat)
f_dat <- NULL

for (key in names(sens_files)) {
  tmp <- read_tsv(sens_files[[key]], show_col_types = FALSE)
  
  # Merge with donor/genotype mapping (original: merge on "donor")
  tmp <- syn_key %>%
    inner_join(tmp, by = "donor")
  
  # Keep donor, genotype column (2nd), and selected model columns (4:11)
  tmp <- tmp[, c(1, 2, 4:11)]
  
  # Prefix DCM/model columns with the file key
  colnames(tmp)[4:ncol(tmp)] <- paste(
    key,
    colnames(tmp)[4:ncol(tmp)],
    sep = "__"
  )
  
  if (is.null(f_dat)) {
    f_dat <- tmp
  } else {
    # Subsequent merges: donor + new columns only
    f_dat <- f_dat %>%
      inner_join(tmp[, c(1, 4:ncol(tmp))], by = "donor")
  }
}

## ----------------------------------------------------------
## 4) Select EC EEG subset and map to genotype/donor
## ----------------------------------------------------------

power_type <- c("Absolute", "Relative")
processing <- "ica_automatic"
conditions <- "Measured_Density_reprocessed_Neurite_Syn1Area"
freq_test  <- c("alpha", "beta", "gamma1", "gamma2", "delta", "theta")

# For now: single combination (k=1: "Absolute", i=1: "ica_automatic", j=1 condition)
k <- 1
i <- 1
j <- 1

sel_ec <- main_tab$Condition == "EC" &
  main_tab$Power == power_type[k] &
  main_tab$Prep_Type == processing[i]

m_tab <- main_tab[sel_ec, ]

# Clean sex coding
m_tab <- m_tab %>%
  mutate(
    Sex = Sex %>%
      toupper() %>%
      str_replace_all("W", "F")
  )

# Derive a unified EEG_ID column based on available EEG code
# (if multiple present per row, we prefer CDP, then MIMICSS, then CLM;
#  adjust order if needed for your data)
m_tab <- m_tab %>%
  mutate(
    EEG_ID = coalesce(EEG.Code.CDP, EEG.Code.MIMICSS, EEG.Code.CLM),
    EEG_ID = str_replace_all(EEG_ID, " ", "")
  ) %>%
  filter(!is.na(EEG_ID), EEG_ID != "")

# Merge with c_map to attach genotype/donor information
m_tab <- c_map %>%
  inner_join(m_tab, by = "EEG_ID") %>%
  distinct(EEG_ID, .keep_all = TRUE)

## ----------------------------------------------------------
## 5) Merge DCM sensitivity (f_dat) with EEG meta (m_tab)
## ----------------------------------------------------------

# Original: jointTab <- merge(dFrame, mTab, by.x="ipsId", by.y="GenoID")
# f_dat columns: donor, <second-column>, ...
# c_map/m_tab must contain "GenoID" (genotype ID).
# We assume syn_dat second column is "ipsId" and m_tab has "GenoID".
d_frame <- f_dat

joint_tab <- d_frame %>%
  inner_join(m_tab, by = c("ipsId" = "GenoID"))

# Save combined table (for reproducibility)
out_joint_file <- file.path(
  sensitivity_dir,
  paste(
    "Matched_EEG_MIMICS",
    "EC",
    power_type[k],
    "DCM_relative",
    processing[i],
    "tab_joint_v9.txt",
    sep = "_"
  )
)
write_tsv(joint_tab, out_joint_file)

## ----------------------------------------------------------
## 6) Sensitivity plots across frequency bands
## ----------------------------------------------------------

# Electrode labels (originally inferred from Alpha column names)
s_labels <- names(joint_tab)[grep("Alpha", names(joint_tab))]
s_labels <- str_replace(s_labels, "Alpha_", "")

pdf(
  file = file.path(sensitivity_dir, "DCM_EEG_SensitivityAnalysis_noEmp.pdf"),
  width = 12,
  height = 10
)

for (freq in freq_test) {
  # Core covariates
  c_frame <- joint_tab[, c("Age", "Sex", "Group_SSD")]
  
  # All model-based and "allelectrodes" signals
  dat <- cbind(
    joint_tab[, grep("model", names(joint_tab))],
    joint_tab[, grep("allelectrodes", names(joint_tab))]
  )
  names(dat) <- tolower(names(dat))
  
  # Keep only columns belonging to this frequency band
  dat <- dat[, grep(freq, names(dat))]
  
  c_frame <- cbind(c_frame, dat)
  
  # Long format for plotting
  df <- melt(c_frame[, 2:ncol(c_frame)])  # remove Age as in original
  df <- cbind(df, diagnosis = NA, batch = NA)
  
  p <- ggplot(df, aes(x = variable, y = value, col = Group_SSD)) +
    geom_boxplot(width = 0.5) +
    ylab(freq)
  
  print(p)
}

dev.off()

## ----------------------------------------------------------
## 7) Example: F8 Gamma1 scatter plot
## ----------------------------------------------------------

pdf(
  file = file.path(
    sensitivity_dir,
    "DCM_EEG_SensitivityAnalysis_F8_Gamma1.pdf"
  ),
  width = 12,
  height = 10
)

c_frame <- joint_tab[, c("Age", "Sex", "Group_SSD")]

dat <- cbind(
  joint_tab[, grep("model", names(joint_tab))],
  joint_tab[, grep("F8", names(joint_tab))]
)
names(dat) <- tolower(names(dat))
dat <- dat[, grep("gamma1", names(dat))]

c_frame <- cbind(c_frame, dat)

df <- melt(
  c_frame,
  id.vars = c("Group_SSD", "Sex", "Age", names(dat)[1])
)

p <- ggplot(
  df,
  aes(x = value, y = !!as.name(names(dat)[1]), col = variable)
) +
  geom_point() +
  geom_smooth(method = "lm", se = FALSE)

print(p)
dev.off()

## ----------------------------------------------------------
## 8) Frequency-wise regression vs EEG band power (pRes table)
## ----------------------------------------------------------

# Capitalise first letter of each column name (Hmisc::capitalize equivalent)
capitalize_first <- function(x) {
  paste0(toupper(substr(x, 1, 1)), substr(x, 2, nchar(x)))
}

names(joint_tab) <- capitalize_first(names(joint_tab))

p_res <- sapply(freq_test, function(X) {
  sel_e <- grep(X, names(joint_tab))
  t_mat <- joint_tab[, c(sel_e, 16, 17)]
  names(t_mat)[c(ncol(t_mat) - 1, ncol(t_mat))] <- c("Age", "Sex")
  
  res_mat <- sapply(names(t_mat)[2:(ncol(t_mat) - 2)], function(K) {
    
    # Filter outliers for predictor K
    lowV_k <- quantile(t_mat[, K], 0.25, na.rm = TRUE) -
      1.5 * IQR(t_mat[, K], na.rm = TRUE)
    upV_k  <- quantile(t_mat[, K], 0.75, na.rm = TRUE) +
      1.5 * IQR(t_mat[, K], na.rm = TRUE)
    indO <- t_mat[, K] > lowV_k & t_mat[, K] <= upV_k
    indO[is.na(indO)] <- FALSE
    
    # Filter outliers for band X
    lowV_x <- quantile(t_mat[, X], 0.25, na.rm = TRUE) -
      1.5 * IQR(t_mat[, X], na.rm = TRUE)
    upV_x  <- quantile(t_mat[, X], 0.75, na.rm = TRUE) +
      1.5 * IQR(t_mat[, X], na.rm = TRUE)
    indS <- t_mat[, X] > lowV_x & t_mat[, X] <= upV_x
    indO <- indO & indS
    
    formT <- as.formula(paste0(K, "~", X))
    
    if (sum(indO) < 15) {
      return(c(NA, NA, NA, NA))
    } else {
      m1 <- lm(formT, t_mat[indO, ])
      s1 <- summary(m1)
      out <- c(
        sqrt(s1$r.squared),
        s1$coefficients[X, 1],
        s1$coefficients[X, 2],
        s1$coefficients[X, 4]
      )
      return(out)
    }
  })
  
  rownames(res_mat) <- c("R", "Estimate", "SD", "Pvalue")
  res_mat
})

colnames(p_res) <- paste(colnames(p_res), conditions[j], sep = "_")

# Build long-format result table (f_res)
f_res <- data.frame(
  electrode = rep(NA_character_, nrow(p_res)),
  variable  = rep(NA_character_, nrow(p_res))
)

f_res[seq(1, nrow(f_res), 4), "variable"] <- "R_model"
f_res[seq(2, nrow(f_res), 4), "variable"] <- "Estimate"
f_res[seq(3, nrow(f_res), 4), "variable"] <- "SD"
f_res[seq(4, nrow(f_res), 4), "variable"] <- "Pvalue"

f_res[,"electrode"] <- as.vector(sapply(s_labels, function(x) rep(x, 4)))
f_res <- cbind(f_res, p_res)

# Optional: quickly look at Pvalues for some band & condition
# f_res[f_res$variable == "Pvalue", "Gamma1_Measured_Density_reprocessed_Neurite_Syn1Area"]

## ----------------------------------------------------------
## 9) Multiple testing correction and significant electrodes
## ----------------------------------------------------------

k <- 1
i <- 1
j <- 1

# Example: read pre-computed test results (if used instead of p_res above)
res_file <- file.path(
  sensitivity_dir,
  paste(
    "All_TestResults_DCM",
    power_type[k],
    "DCM_relative",
    processing[i],
    conditions[j],
    "fitted_Age_v6_extended_v2.txt",
    sep = "_"
  )
)

if (file.exists(res_file)) {
  f_res <- read_tsv(res_file, show_col_types = FALSE)
}

freqTest_caps <- c("Alpha", "Beta", "Gamma1", "Gamma2", "Delta", "Theta")
m <- 3  # index of Gamma1 in freqTest_caps

# Example BH correction across three columns of P-values
pval_block <- f_res[f_res$variable == "Pvalue", c(5, 6, 8)]
qval_block <- apply(pval_block, 2, function(x) {
  p.adjust(x[!is.na(x)], method = "BH")
})

# BH correction for the chosen band (Gamma1)
pval_gamma1 <- f_res[f_res$variable == "Pvalue",
                     grep(freqTest_caps[m], names(f_res))]
qval_gamma1 <- p.adjust(pval_gamma1[!is.na(pval_gamma1)], method = "BH")

sig_ind <- pval_gamma1 <= 0.05
sig_ind[is.na(sig_ind)] <- FALSE

sel_electrodes <- f_res[f_res$variable == "Pvalue", "electrode"][sig_ind, ]
sel_electrodes <- str_replace(sel_electrodes, "8.12Hz", "30.50Hz")

## ----------------------------------------------------------
## 10) Refit Age + Gamma1 model for significant electrodes
## ----------------------------------------------------------

# Recreate EC subset for same condition/power/processing
sel_ec <- main_tab$Condition == "EC" &
  main_tab$Power == power_type[k] &
  main_tab$Prep_Type == processing[i]

m_tab <- main_tab[sel_ec, ]

m_tab <- m_tab %>%
  mutate(
    Sex = Sex %>%
      toupper() %>%
      str_replace_all("W", "F")
  ) %>%
  mutate(
    EEG_ID = coalesce(EEG.Code.CDP, EEG.Code.MIMICSS, EEG.Code.CLM),
    EEG_ID = str_replace_all(EEG_ID, " ", "")
  ) %>%
  filter(!is.na(EEG_ID), EEG_ID != "")

m_tab <- c_map %>%
  inner_join(m_tab, by = "EEG_ID") %>%
  distinct(EEG_ID, .keep_all = TRUE)

# Now merge with d_frame using gId ↔ GenoID (as in original)
joint_tab2 <- d_frame %>%
  inner_join(m_tab, by = c("gId" = "GenoID"))

names(joint_tab2) <- capitalize_first(names(joint_tab2))

X_band <- "Gamma1"

t_mat2 <- joint_tab2[, c(grep(X_band, names(joint_tab2)), 35, 36)]
names(t_mat2)[c(ncol(t_mat2) - 1, ncol(t_mat2))] <- c("Age", "Sex")

r_mat <- matrix(0, length(sel_electrodes), 2)
rownames(r_mat) <- sel_electrodes
colnames(r_mat) <- c("R", "pval")

e_frame <- NULL

for (l in seq_along(sel_electrodes)) {
  K <- paste(X_band, sel_electrodes[l], sep = "_")
  
  # Outlier filtering on K
  lowK <- quantile(t_mat2[, K], 0.25, na.rm = TRUE) -
    1.5 * IQR(t_mat2[, K], na.rm = TRUE)
  upK  <- quantile(t_mat2[, K], 0.75, na.rm = TRUE) +
    1.5 * IQR(t_mat2[, K], na.rm = TRUE)
  indO <- t_mat2[, K] > lowK & t_mat2[, K] <= upK
  indO[is.na(indO)] <- FALSE
  
  # Outlier filtering on band X_band
  lowX <- quantile(t_mat2[, X_band], 0.25, na.rm = TRUE) -
    1.5 * IQR(t_mat2[, X_band], na.rm = TRUE)
  upX  <- quantile(t_mat2[, X_band], 0.75, na.rm = TRUE) +
    1.5 * IQR(t_mat2[, X_band], na.rm = TRUE)
  indS <- t_mat2[, X_band] > lowX & t_mat2[, X_band] <= upX
  indO <- indO & indS
  
  formT <- as.formula(paste0(K, "~Age+", X_band))
  
  tmp_df <- data.frame(
    electrode = sel_electrodes[l],
    t_mat2[indO, c(X_band, K)]
  )
  names(tmp_df)[2:3] <- c("DCM_Gamma1", "Gamma1_measured")
  
  if (is.null(e_frame)) {
    e_frame <- tmp_df
  } else {
    e_frame <- rbind(e_frame, tmp_df)
  }
  
  m1 <- lm(formT, t_mat2[indO, ])
  r1 <- summary(m1)
  
  r_mat[l, "pval"] <- r1$coefficients[X_band, 4]
  r_mat[l, "R"]    <- sqrt(r1$r.squared)
}

# Save statistics for significant electrodes
stats_file <- file.path(
  sensitivity_dir,
  "DCM_EEG_sigElectrodes_stats_v6_extended_v2.txt"
)
write.table(
  r_mat,
  stats_file,
  sep = "\t",
  quote = FALSE
)

## ----------------------------------------------------------
## 11) Plot DCM vs measured Gamma1 for significant electrodes
## ----------------------------------------------------------

pdf(
  file = file.path(
    sensitivity_dir,
    "DCM_EEG_sigElectrodes_Gamma1_Age_corrected_SynArea_v6_extended_v2.pdf"
  ),
  width = 12,
  height = 10
)

p <- ggplot(e_frame, aes(x = DCM_Gamma1, y = Gamma1_measured)) +
  geom_point() +
  geom_smooth(method = "lm")
print(p + facet_wrap(~electrode))

p2 <- ggplot(e_frame, aes(x = DCM_Gamma1, y = Gamma1_measured, col = electrode)) +
  geom_point() +
  geom_smooth(method = "lm")
print(p2)

dev.off()
