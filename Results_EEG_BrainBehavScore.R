#!/usr/bin/env Rscript

## ----------------------------------------------------------
## EEG: Brain/Behavior scores & TK plots
## ----------------------------------------------------------

## Packages -------------------------------------------------
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(purrr)
})

options(stringsAsFactors = FALSE)
options(max.print = 1000)

## ----------------------------------------------------------
## 0) Base directories (adjust to your project)
## ----------------------------------------------------------

base_dir       <- "/Users/fb5ifunc003/ownCloud/iPSC-Translation/09_Figures_Tables"

fig3_age_dir   <- file.path(base_dir, "Figure_3", "agesexcorrect_allHCs")
fig3_tk_dir    <- file.path(base_dir, "Figure_3")
fig2_mat_dir   <- file.path(base_dir, "Figure_2", "Material_rev")

## ==========================================================
## PART 1: BrainScore / PhenoScore vs labels
##          (Figure 3, agesexcorrect_allHCs)
## ==========================================================

## ----------------------------------------------------------
## 1.1 Read and combine epsilon/omega tables (All & F8)
## ----------------------------------------------------------

brain_files <- c(
  AllElectrodes = "AllElectrodes_epsilon.txt",
  F8            = "F8_epsilon.txt"
)

pheno_files <- c(
  AllElectrodes = "AllElectrodes_omega.txt",
  F8            = "F8_omega.txt"
)

read_cs_table <- function(electrode_label, filename, dir) {
  read_tsv(
    file.path(dir, filename),
    show_col_types = FALSE
  ) %>%
    mutate(electrodes = electrode_label)
}

brain_tab <- imap_dfr(
  brain_files,
  ~ read_cs_table(electrode_label = .y, filename = .x, dir = fig3_age_dir)
)

pheno_tab <- imap_dfr(
  pheno_files,
  ~ read_cs_table(electrode_label = .y, filename = .x, dir = fig3_age_dir)
)

## ----------------------------------------------------------
## 1.2 Plot BrainScore & PhenoScore
## ----------------------------------------------------------

brain_pdf <- file.path(fig3_age_dir, "EEG_brainBehaviorScore_final.pdf")
pdf(file = brain_pdf, width = 12, height = 10)

# BrainScore (epsilon)
p_brain <- ggplot(brain_tab, aes(x = labels, y = CS, color = electrodes)) +
  geom_point(size = 2) +
  geom_smooth(method = "lm") +
  ylab("BrainScore") +
  ylim(-30, 60)

print(p_brain)

# PhenoScore (omega)
p_pheno <- ggplot(pheno_tab, aes(x = labels, y = CS, color = electrodes)) +
  geom_point(size = 2) +
  geom_smooth(method = "lm") +
  ylab("PhenoScore") +
  ylim(-1, 1)

print(p_pheno)

dev.off()

## ==========================================================
## PART 2: TK EEG (Theta / Gamma bands, Disc vs Val)
##          (Figure 3 root)
## ==========================================================

## ----------------------------------------------------------
## 2.1 Table names and thresholds
## ----------------------------------------------------------

tk_tables <- c(
  Theta_All   = "TK_EEG_Theta_All.txt",
  Gamma1_All  = "TK_EEG_Gamma1_All.txt",
  Gamma2_All  = "TK_EEG_Gamma2_All.txt",
  Gamma1_F8   = "TK_EEG_Gamma1_F8.txt"
)

# x-axis limits for labels per table (as in original code)
thres_list <- list(
  c(-5, 12),
  c(-2, 2),
  c(-2, 6),
  c(-3, 8)
)

## ----------------------------------------------------------
## 2.2 Helper: group-wise outlier filtering on `labels`
## ----------------------------------------------------------

filter_label_outliers <- function(df) {
  # Outlier filtering per Type group based on IQR of `labels`
  df %>%
    group_by(Type) %>%
    mutate(
      low = quantile(labels, 0.25, na.rm = TRUE) - 1.5 * IQR(labels, na.rm = TRUE),
      up  = quantile(labels, 0.75, na.rm = TRUE) + 1.5 * IQR(labels, na.rm = TRUE),
      keep = labels > low & labels <= up
    ) %>%
    ungroup() %>%
    filter(keep) %>%
    select(-low, -up, -keep)
}

## ----------------------------------------------------------
## 2.3 Loop over TK tables, fit Disc/Val regressions & plot
## ----------------------------------------------------------

tk_pdf <- file.path(fig3_tk_dir, "TK_EEG_v3.pdf")
pdf(file = tk_pdf, width = 12, height = 10)

for (i in seq_along(tk_tables)) {
  tab_raw <- read_tsv(
    file.path(fig3_tk_dir, tk_tables[i]),
    show_col_types = FALSE
  )
  
  # Filter outliers within Discovery & Validation_A4 separately (on labels)
  tab <- tab_raw %>%
    filter(Type %in% c("Discovery", "Validation_A4")) %>%
    filter_label_outliers()
  
  # Fit separate models
  mod_disc <- lm(labels ~ CS, tab %>% filter(Type == "Discovery"))
  mod_val  <- lm(labels ~ CS, tab %>% filter(Type == "Validation_A4"))
  
  rs_disc <- summary(mod_disc)
  rs_val  <- summary(mod_val)
  
  # sqrt(R^2) and p-values (coefficients[2,4] = slope p-value)
  r_disc <- sqrt(rs_disc$r.squared)
  p_disc <- rs_disc$coefficients[2, 4]
  
  r_val  <- sqrt(rs_val$r.squared)
  p_val  <- rs_val$coefficients[2, 4]
  
  title_str <- paste(
    names(tk_tables)[i],
    "Disc", round(r_disc, 3), signif(p_disc, 3),
    "Val", round(r_val, 3), signif(p_val, 3)
  )
  
  x_limits <- thres_list[[i]]
  
  p <- ggplot(tab, aes(x = labels, y = CS, color = Type)) +
    geom_point(size = 3) +
    geom_smooth(method = "lm") +
    ggtitle(title_str) +
    xlim(x_limits[1], x_limits[2])
  
  print(p)
}

dev.off()

## ==========================================================
## PART 3: TK Epsilon / Omega plots (Figure 2)
## ==========================================================

## ----------------------------------------------------------
## 3.1 Read epsilon / omega tables and adjust CS
## ----------------------------------------------------------

eps_file <- file.path(fig2_mat_dir, "TK_Epsilon_final.txt")
omg_file <- file.path(fig2_mat_dir, "TK_Omega_final.txt")

tab_eps <- read_tsv(eps_file, show_col_types = FALSE)
tab_omg <- read_tsv(omg_file, show_col_types = FALSE)

# Epsilon: shift empirical_validation_A7 CS by +100
tab_eps <- tab_eps %>%
  mutate(
    CS = ifelse(
      Type == "empirical_validation_A7",
      CS + 100,
      CS
    )
  )

# Omega: ensure Type is in col 4, then shift empirical_validation_A11 CS by +15
# (the original code renamed column 4 to "Type" before doing this)
if (names(tab_omg)[4] != "Type") {
  names(tab_omg)[4] <- "Type"
}

tab_omg <- tab_omg %>%
  mutate(
    CS = ifelse(
      Type == "empirical_validation_A11",
      CS + 15,
      CS
    )
  )

## ----------------------------------------------------------
## 3.2 Plot epsilon / omega TK relationships
## ----------------------------------------------------------

tk_eps_omg_pdf <- file.path(fig2_mat_dir, "TK_Epsilon_Omega_v2.pdf")
pdf(file = tk_eps_omg_pdf, width = 12, height = 10)

p_eps <- ggplot(tab_eps, aes(x = labels, y = CS, col = Type)) +
  geom_point(size = 3) +
  geom_smooth(method = "lm") +
  ggtitle("Epsilon")

print(p_eps)

p_omg <- ggplot(tab_omg, aes(x = labels, y = CS, col = Type)) +
  geom_point(size = 3) +
  geom_smooth(method = "lm") +
  ggtitle("Omega")

print(p_omg)

dev.off()
