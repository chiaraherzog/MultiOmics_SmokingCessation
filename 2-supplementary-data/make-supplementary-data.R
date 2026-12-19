# make-supplementary-data.R (smoking cessation paper) ---------------------------
# Builds the Supplementary Data files as one workbook each (README sheet with
# title, legend and column dictionary + data sheet) in SupplementaryData-nov2026/,
# following the shared TirolGESUND supplementary-table template (column schema
# assay / variable_name / variable; layer names from the Tirol Lifestyle Atlas
# variable dictionary, atlas Table S2), and writes 00-Titles-and-Legends.md with the
# titles and legends of all Supplementary Tables and Supplementary Data.
#
# Naming: everything supplied to the journal as an .xlsx file is "Supplementary Data";
# the two tables inside the Supplementary Information document are "Supplementary Tables".
#
# Manuscript numbering and precursor exports (regenerate the precursor first if
# an analysis changes; statistics are NOT recomputed here, only labelled/formatted):
#   Supplementary Tables (in the Supplementary Information document; not built here)
#   ST1  Baseline characteristics          st1.qmd (gtsummary table)
#   ST2  PERMANOVA                         fig5-microb.qmd
#   Supplementary Data (.xlsx, built here)
#   SD1  Epigenetic biomarker details      src/indices_info_completed.xlsx (hand-curated)
#   SD2  Wilcoxon, complete case           out/wilcoxon-tests.Rdata  (helper-wilcoxon-tests.qmd)
#   SD3  LMM model a, all available data   out/out_lmm_factor.Rdata  (helper-lmm.qmd)
#   SD4  Wilcoxon, compliance comparison   out/wilcoxon-tests.Rdata
#   SD5  LMM model b, interaction          out/out_lmm_factor.Rdata
#   SD6  Wilcoxon, per protocol            out/wilcoxon-tests.Rdata
#   SD7  LMM model c, per protocol         out/out_lmm_factor.Rdata
#   SD8  Baseline features vs cessation    out/assoc.Rdata           (sd8.qmd)
#   SD9  Repeated measures correlations    out/rmcorr_full.Rdata     (helper-rmcorr.qmd; Fig 6b subset)
# Until Dec 2026 all of these were numbered Supplementary Tables 1-11:
#   SD1-SD7 = former ST2-ST8, ST2 = former ST9, SD8 = former ST10, SD9 = former ST11.
#
# Display labels: data layers are mapped from the MultiAssayExperiment keys (which
# stay frozen in code, e.g. "Stool microbiome: ASVs") to the canonical layer names
# ("Gut microbiome: ASVs") via `layer_display_map` below.
#
# Rerun from the repository root:
#   Rscript 2-supplementary-data/make-supplementary-data.R
#   Rscript 2-supplementary-data/check-concordance.R

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(here)
  library(writexl)
  library(readxl)
  library(tibble)
})
here::i_am('2-supplementary-data/make-supplementary-data.R')

out_dir <- here('SupplementaryData-nov2026')
dir.create(out_dir, showWarnings = FALSE)

titles_log <- list()
# `title` and `legend` are the exact text of the Supplementary Information document
# (legends are self-contained, IF-paper format: test/model, participants, P values,
# transformations, then "Columns: ..."); the atlas-label note goes in the README only.
write_sd <- function(number, slug, title, legend, sheets, dict) {
  readme <- dplyr::bind_rows(
    tibble::tibble(column = c("File", "Title", "Legend", "Labels", "Generated", ""),
                   description = c(paste0("Supplementary Data ", number), title, legend,
                                   leg_dict, format(Sys.time(), "%Y-%m-%d"), "")),
    tibble::tibble(column = "— Column dictionary —", description = ""),
    dict
  )
  path <- file.path(out_dir, sprintf("Supplementary_Data_%d_%s.xlsx", number, slug))
  writexl::write_xlsx(c(list(README = readme), sheets), path = path)
  titles_log[[length(titles_log) + 1]] <<- list(kind = "Supplementary Data", number = number,
                                                title = title, legend = legend)
  cat(sprintf("Supplementary Data %d -> %s (%s)\n", number, basename(path),
              paste(names(sheets), sapply(sheets, nrow), collapse = ", ")))
}
dict <- function(...) { x <- c(...); tibble::tibble(column = names(x), description = unname(x)) }

# -- canonical layer names (harmonisation/layer-registry.csv) -------------------
layer_display_map <- c(
  "Stool microbiome: ASVs"      = "Gut microbiome: ASVs",
  "Stool microbiome: families"  = "Gut microbiome: families",
  "Saliva microbiome: ASVs"     = "Oral microbiome: ASVs",
  "Saliva microbiome: families" = "Oral microbiome: families",
  "Immune age: general"         = "Immune age",
  "ImmuneSMK"                   = "Immune age",
  "Cotinine LC/MS Quantitation" = "Cotinine LC/MS quantitation")
normalise_layers <- function(df, cols) {
  for (cl in intersect(cols, colnames(df)))
    df[[cl]] <- dplyr::coalesce(unname(layer_display_map[as.character(df[[cl]])]),
                                as.character(df[[cl]]))
  df
}

# Variable-label fixes agreed for the harmonised set (src/indices.xlsx was corrected
# on 2026-11-15 but src/vars.Rdata predates the fix; applied here at export time)
variable_display_fixes <- c("DNAmGrimAge (V2)" = "GrimAge (V2)")
fix_variable_labels <- function(df, col = "variable") {
  if (col %in% colnames(df))
    df[[col]] <- dplyr::coalesce(unname(variable_display_fixes[as.character(df[[col]])]),
                                 as.character(df[[col]]))
  df
}

# -- shared legend fragments ------------------------------------------------------
leg_dict  <- "Data-layer and variable labels follow the Tirol Lifestyle Atlas variable dictionary (Table S2 of the atlas resource paper); the gut and oral microbiome were profiled in stool and saliva samples, respectively."
# transform statements, per table type (verified against the exported rows 2026-11-16)
leg_trans_wilcoxon <- "Microbiome ASV-level features are CLR-transformed, microbiome family-level features are relative abundances, and metabolome features are TSS-normalised."
leg_trans_lmm <- "Microbiome features whose variable names start with 'clr_' (ASV and family level) are CLR-transformed and those without the prefix are relative abundances; metabolome features are TSS-normalised."
leg_trans_rmcorr <- "Microbiome features are family-level relative abundances (families detected in at least 50% of samples), and metabolome features are TSS-normalised."
# compliance labels as stored in colData; participants who discontinued carry 'lower compliance'
leg_comp  <- "Compliance groups: higher compliance, reported complete smoking cessation at month 6, verified by urine cotinine; lower compliance, continued or reduced smoking."
leg_nominal <- "P values are nominal (not adjusted for multiple testing)."
# src/wilcoxon_tests.R: per feature, M0+M6 (baseline/M6-only assays) or M0+M2+M4+M6 non-missing
leg_cc <- "Analyses include complete cases only: for features assessed at all timepoints, participants with non-missing values at months 0, 2, 4, and 6; for features assessed at baseline and month 6 only (blood tests, exercise capacity, spirometry, vascular features, and part of body composition), participants with non-missing values at both."
# src/summary_lmm_v2.R: Basic/Interaction models use all S-arm rows M0-M6 (42/40/31/24 participants)
leg_alldata <- "fitted on all available data from all participants of the smoking cessation arm, including interim measurements from participants who later discontinued"
leg_lmm_scale <- "Variables were normalised to provide standardised estimates; time was coded as a categorical variable."
cols_core <- "assay, data layer; variable_name, dataset identifier of the feature; variable, feature label"
cols_lmm_tail <- "estimate_age_at_consent and estimate_smoking_py, covariate estimates (age and smoking pack years at consent); columns starting with p_ give the P value of the corresponding term."

# Humanised statistic column names (atlas snake_case style, as in the IF paper): raw lmer
# coefficient terms -> readable names; SD4 group suffixes without spaces.
humanise_stat_cols <- function(df) {
  nm <- colnames(df)
  nm <- gsub("^p\\.value_", "p_", nm)
  nm <- gsub("visitId(M[246])", "\\1", nm)
  nm <- gsub("compliancehigher compliance", "higher_compliance", nm, fixed = TRUE)
  nm <- gsub(":", "_x_", nm, fixed = TRUE)
  nm <- gsub(" compliance$", "", nm)          # M2_lower compliance -> M2_lower
  colnames(df) <- nm
  df
}

dict_core <- c(
  assay = "Data layer of the feature",
  variable_name = "Analysis key of the feature (verbatim dataset identifier)",
  variable = "Display label of the feature")

# -- variable dictionary (as used by src/renameVars*.R) -------------------------
load(here("src/vars.Rdata"))
vars0 <- vars |>
  dplyr::mutate(label = ifelse(!is.na(`second name`), `second name`, label)) |>
  dplyr::select(x, label, assay, assay2)

# =============================================================================
# SD1 — epigenetic biomarker details (hand-curated workbook)
sd1_sheets <- lapply(readxl::excel_sheets(here('src/indices_info_completed.xlsx')),
                     function(s) readxl::read_xlsx(here('src/indices_info_completed.xlsx'), sheet = s) |>
                       fix_variable_labels("label") |>
                       dplyr::mutate(dplyr::across(where(is.character),
                                                   ~ gsub("Epigentic", "Epigenetic", .x, fixed = TRUE))))
names(sd1_sheets) <- readxl::excel_sheets(here('src/indices_info_completed.xlsx'))
sd1_cols <- c(category = "Outcome_cat", outcome = "Outcome", description = "Description",
              training_tissue = "Training tissue", applied_to = "Applied to",
              reference = "Reference", implementation = "Implementation",
              implementation_note = "Implementation note", n_cpgs = "Number of CpGs")
sd1_sheets <- lapply(sd1_sheets, function(d) dplyr::rename(d, dplyr::any_of(sd1_cols)))
if (length(sd1_sheets) == 1) names(sd1_sheets) <- "biomarkers"
write_sd(1, "Epigenetic_Biomarkers",
  "Details of the composite epigenetic biomarkers and scores assessed in the current study.",
  paste("Composite DNA methylation biomarkers and derived scores assessed in buccal, cervical, and blood samples, with training details and references.",
        "Columns: label, biomarker label used in figures and tables; category, biomarker category; outcome, trait or outcome the biomarker estimates;",
        "description, short description of the biomarker; training_tissue, tissue in which the biomarker was trained; applied_to, sample types to which it was applied in this study;",
        "reference, original publication; implementation and implementation_note, software implementation used; n_cpgs, number of CpG sites in the biomarker."),
  sheets = sd1_sheets,
  dict = dict(label = "Biomarker display label",
              category = "Biomarker category",
              outcome = "Trait or outcome the biomarker estimates",
              description = "Short description of the biomarker",
              training_tissue = "Tissue in which the biomarker was trained",
              applied_to = "Sample types to which it was applied in this study",
              reference = "Original publication",
              `implementation / implementation_note` = "Software implementation used",
              n_cpgs = "Number of CpG sites in the biomarker"))

# =============================================================================
# SD2 / SD4 / SD6 — Wilcoxon tables (out/wilcoxon-tests.Rdata)

load(here("out/wilcoxon-tests.Rdata"))

fmt_wilcoxon <- function(df) {
  df |>
    tidyr::separate(rowname, into = c('assay', 'variable_name'), sep = "_", extra = 'merge') |>
    dplyr::left_join(vars0, by = c('variable_name' = 'x', 'assay' = 'assay')) |>
    dplyr::mutate(variable = ifelse(!is.na(label), label, variable_name),
                  assay = ifelse(!is.na(assay2), assay2, assay)) |>
    dplyr::select(-dplyr::any_of(c("label", "assay2"))) |>
    dplyr::mutate(dplyr::across(dplyr::contains(c("p_M2", "p_M4", "p_M6", "sd_")) &
                                  where(is.numeric), ~ signif(., digits = 4))) |>
    normalise_layers("assay") |>
    fix_variable_labels() |>
    dplyr::arrange(assay, dplyr::pick(dplyr::any_of("p_M6"))) |>
    dplyr::relocate(assay, variable_name, variable) |>
    humanise_stat_cols()
}

dict_wilcoxon_paired <- dict(
  dict_core,
  mean_baseline = "Mean at baseline (M0)", sd_baseline = "SD at baseline",
  # src/wilcoxon_tests.R reports mean/SD of the CHANGE from baseline (MCH M2 = 0.04 vs baseline 30), not visit means
  `M2 / M4 / M6` = "Mean change from baseline at months 2 / 4 / 6",
  `sd_M2 / sd_M4 / sd_M6` = "SD of the change from baseline at months 2 / 4 / 6",
  `p_M2 / p_M4 / p_M6` = "Paired two-sided Wilcoxon P value, visit vs baseline (nominal)")
cols_wilcoxon_paired <- paste0("Columns: ", cols_core,
  "; mean_baseline and sd_baseline, mean and SD at baseline; M2, M4, and M6, mean change from baseline at months 2, 4, and 6 (SDs in sd_M2, sd_M4, and sd_M6); p_M2, p_M4, and p_M6, Wilcoxon P values.")

write_sd(2, "Wilcoxon_CompleteCase",
  "Complete case analysis comparing baseline values to month 2, 4, and 6 (paired two-sided Wilcoxon test) in individuals who completed the study.",
  paste("Paired two-sided Wilcoxon tests comparing each follow-up visit (months 2, 4, and 6) with baseline in individuals who completed the study.",
        leg_cc, leg_nominal, leg_trans_wilcoxon, cols_wilcoxon_paired),
  sheets = list(wilcoxon = fmt_wilcoxon(wilcoxon_tests[["overall"]])),
  dict = dict_wilcoxon_paired)

write_sd(4, "Wilcoxon_ComplianceComparison",
  "Comparison of changes from baseline in the higher compliance versus lower compliance group (unpaired two-sided Wilcoxon test at month 2, 4, and 6) in individuals who completed the study.",
  paste("Unpaired two-sided Wilcoxon tests comparing change from baseline at months 2, 4, and 6 between the higher and lower compliance groups, in individuals who completed the study (complete cases only, as in Supplementary Data 2).",
        leg_comp, leg_nominal, leg_trans_wilcoxon,
        paste0("Columns: ", cols_core, "; M2_lower and M2_higher (likewise for M4 and M6), mean change from baseline per compliance group (SDs in the corresponding sd_ columns); p_M2, p_M4, and p_M6, Wilcoxon P values for higher versus lower compliance.")),
  sheets = list(wilcoxon = fmt_wilcoxon(wilcoxon_tests[["compliance comparison"]])),
  dict = dict(
    dict_core,
    `M2_lower / M2_higher (likewise M4, M6)` = "Mean change from baseline at the visit, per compliance group",
    `sd_*` = "SD of the change from baseline",
    `p_M2 / p_M4 / p_M6` = "Unpaired two-sided Wilcoxon P value, higher vs lower compliance (nominal)"))

write_sd(6, "Wilcoxon_PerProtocol",
  "Per protocol analysis comparing baseline values to month 2, 4, and 6 (paired two-sided Wilcoxon test) in highly compliant individuals who completed the study.",
  paste("Paired two-sided Wilcoxon tests comparing each follow-up visit (months 2, 4, and 6) with baseline, restricted to individuals in the higher compliance group (complete cases only, as in Supplementary Data 2).",
        leg_comp, leg_nominal, leg_trans_wilcoxon, cols_wilcoxon_paired),
  sheets = list(wilcoxon = fmt_wilcoxon(wilcoxon_tests[["high compliance only"]])),
  dict = dict_wilcoxon_paired)

# =============================================================================
# SD3 / SD5 / SD7 — LMM tables (out/out_lmm_factor.Rdata)

load(here("out/out_lmm_factor.Rdata"))

fmt_lmm <- function(df) {
  df |>
    tidyr::separate('x', "_", into = c("assay", "variable_name"), extra = "merge") |>
    dplyr::select(-dplyr::starts_with("std.error_")) |>
    dplyr::left_join(vars0, by = c('variable_name' = 'x', 'assay' = 'assay')) |>
    dplyr::mutate(variable = ifelse(!is.na(label), label, variable_name),
                  assay = ifelse(!is.na(assay2), assay2, assay)) |>
    dplyr::select(-dplyr::any_of(c("label", "assay2"))) |>
    dplyr::mutate(dplyr::across(!dplyr::contains(c("variable", "assay")) &
                                  where(is.numeric), ~ signif(., digits = 4))) |>
    dplyr::distinct() |>
    normalise_layers("assay") |>
    fix_variable_labels() |>
    dplyr::arrange(assay) |>
    dplyr::relocate(assay, variable_name, variable) |>
    humanise_stat_cols()
}

dict_lmm <- function(extra = c()) dict(
  dict_core,
  `estimate_M2/M4/M6` = "Fixed-effect estimate of the visit (reference: baseline M0; code term visitIdM*)",
  `estimate_age_at_consent / estimate_smoking_py` = "Covariate estimates (age and smoking pack years at consent)",
  `p_*` = "P value of the corresponding fixed effect (nominal)",
  extra)

write_sd(3, "LMM_ModelA_AllParticipants",
  "Linear mixed-effects analysis of the effect of time (model a), comparing baseline values to month 2, 4, and 6, adjusting for age at baseline and smoking pack years in all participants, including interim measurements from participants who later discontinued.",
  paste0("Model a (time model; see Methods and Table 1): value ~ visit + age at consent + smoking pack years at consent + (1|participant), comparing months 2, 4, and 6 with baseline, ",
         leg_alldata, ". ",
         paste(leg_lmm_scale, leg_nominal, leg_trans_lmm),
         " Columns: ", cols_core, "; estimate_M2, estimate_M4, and estimate_M6, fixed-effect estimates for each visit versus baseline; ", cols_lmm_tail),
  sheets = list(lmm = fmt_lmm(out_lmm$`Basic model with packyears`)),
  dict = dict_lmm())

write_sd(5, "LMM_ModelB_ComplianceInteraction",
  "Linear mixed effects models exploring the interaction of time and high compliance in all participants, including interim measurements from participants who later discontinued, adjusting for age at consent and smoking pack years.",
  paste0("Model b (compliance model; see Methods): Model a plus a visit × compliance interaction (reference: lower compliance), ",
         leg_alldata, "; participants who discontinued are included in the lower compliance group. ",
         paste(leg_comp, leg_lmm_scale, leg_nominal, leg_trans_lmm),
         " Columns: ", cols_core, "; estimate_M2, estimate_M4, and estimate_M6, visit effects in the lower compliance (reference) group;",
         " estimate_higher_compliance, compliance-group main effect (higher versus lower compliance);",
         " estimate_M2_x_higher_compliance, estimate_M4_x_higher_compliance, and estimate_M6_x_higher_compliance, visit × compliance interaction terms; ",
         cols_lmm_tail),
  sheets = list(lmm = fmt_lmm(out_lmm$`Interaction model with packyears`)),
  dict = dict_lmm(c(`estimate_higher_compliance / estimate_M*_x_higher_compliance` =
                      "Compliance main effect and visit x compliance interactions, higher vs lower compliance (code terms compliancehigher compliance, visitIdM*:compliancehigher compliance)")))

write_sd(7, "LMM_ModelC_PerProtocol",
  "Per protocol analysis assessing the impact of time in highly compliant individuals who completed the study using linear mixed-effects model, adjusting for age at consent and smoking pack years.",
  paste0("Model c (per-protocol model; see Methods): Model a fitted in the higher compliance group only. ",
         paste(leg_comp, leg_lmm_scale, leg_nominal, leg_trans_lmm),
         " Columns: ", cols_core, "; estimate_M2, estimate_M4, and estimate_M6, fixed-effect estimates for each visit versus baseline; ", cols_lmm_tail),
  sheets = list(lmm = fmt_lmm(out_lmm$`Higher compliance only with packyears`)),
  dict = dict_lmm())

# =============================================================================
# SD8 — baseline features vs cessation success / methylation change (sd8.qmd)

# out/assoc.Rdata holds `assoc` (exported), plus `assoc_sensitivity` and `st10_inputs`
# (dropout sensitivity analyses and inputs, shown on the sd8.qmd page only; `st10_inputs`
# keeps the former table number because that object name is stored in out/assoc.Rdata)
load(here("out/assoc.Rdata"))
sd8_basic_labels <- c(
  smoking_py     = 'Smoking pack years (at consent)',
  mpstatrs       = 'Menopause status (at consent)',
  age_at_consent = 'Age (at consent)',
  cig_curr       = 'Cigarettes/d (at consent)',
  etoh_curr      = 'Alcohol use (y/n, at consent)',
  intactcurr     = 'Intense activity/week (at consent)')
sd8 <- assoc |>
  # CLR family layers as in the other tables: raw-layer assay + 'clr_' variable_name prefix
  dplyr::mutate(variable_name = ifelse(grepl("_clr$", assay), paste0("clr_", variable_name), variable_name),
                assay = sub("_clr$", "", assay)) |>
  dplyr::left_join(vars0, by = c('variable_name' = 'x', 'assay' = 'assay')) |>
  dplyr::mutate(variable = dplyr::coalesce(unname(sd8_basic_labels[variable_name]), label, variable_name),
                assay = dplyr::coalesce(assay2, assay)) |>
  dplyr::select(assay, variable_name, variable, dplyr::starts_with("p")) |>
  normalise_layers("assay") |>
  fix_variable_labels()
stopifnot(nrow(sd8) == nrow(assoc))

sd8_n <- with(st10_inputs, list(
  quit = sum(outcomes$Success == "quit"), not = sum(outcomes$Success == "did not quit"),
  dropout = sum(participants$group == "dropout"),
  comp_quit = sum(outcomes$Success_completers == "quit"),
  comp_cont = sum(outcomes$Success_completers == "continued smoking"),
  change = max(lengths(outcomes[c("epi_hypoM", "prox_epi_hyperM", "blood_immune_hypoM")]))))

write_sd(8, "Baseline_Associations_Cessation",
  "Associations of baseline features with smoking cessation success and with buccal and blood methylation change at month 6.",
  paste("Baseline features of participants in the smoking cessation arm were tested for association with",
        sprintf("(i) smoking cessation success at month 6 in all participants (quit, n = %d, versus did not quit, n = %d; participants who discontinued the study, n = %d, were assumed to have continued smoking;",
                sd8_n$quit, sd8_n$not, sd8_n$dropout),
        "two-sided Wilcoxon rank-sum test for continuous and Fisher's exact test for categorical features),",
        sprintf("with the same outcome in participants who completed the study as a sensitivity analysis of this assumption (quit, n = %d, versus continued smoking, n = %d; same tests),",
                sd8_n$comp_quit, sd8_n$comp_cont),
        "and with the change from baseline to month 6 in (ii) buccal WID-SMK (epithelial hypoM), (iii) buccal WID-SMK (proximal epithelial hyperM), and (iv) blood WID-SMK (immune hypoM)",
        sprintf("in participants who completed the study and had month 6 data (n = %d; Spearman correlation for continuous and Kruskal-Wallis test for categorical features).", sd8_n$change),
        "Cigarettes per day and hours of intense activity per week were analysed as continuous variables.",
        "P values were Bonferroni-adjusted within each outcome. ASV-level features were excluded;",
        "microbiome family-level features whose variable names start with 'clr_' are CLR-transformed and all other microbiome features are relative abundances.",
        paste0("Columns: ", cols_core, "; p_Success and padj_Success, P value and Bonferroni-adjusted P value for cessation success (i);"),
        "p_Success_completers and padj_Success_completers, likewise for cessation success in completers only;",
        "p_epi_hypoM and padj_epi_hypoM, likewise for change in buccal WID-SMK (epithelial hypoM) (ii);",
        "p_prox_epi_hyperM and padj_prox_epi_hyperM, likewise for buccal WID-SMK (proximal epithelial hyperM) (iii);",
        "p_blood_immune_hypoM and padj_blood_immune_hypoM, likewise for blood WID-SMK (immune hypoM) (iv)."),
  sheets = list(associations = sd8),
  dict = dict(
    dict_core,
    p_Success = "Wilcoxon rank-sum (continuous) or Fisher's exact (categorical) P value, quit vs did not quit, dropouts counted as continued smoking (nominal)",
    padj_Success = "Bonferroni-adjusted P value",
    p_Success_completers = "Wilcoxon rank-sum (continuous) or Fisher's exact (categorical) P value, quit vs continued smoking, completers only (nominal)",
    padj_Success_completers = "Bonferroni-adjusted P value",
    p_epi_hypoM = "Spearman (continuous) or Kruskal-Wallis (categorical) P value, change in buccal WID-SMK (epithelial hypoM) (nominal)",
    padj_epi_hypoM = "Bonferroni-adjusted P value",
    p_prox_epi_hyperM = "Spearman (continuous) or Kruskal-Wallis (categorical) P value, change in buccal WID-SMK (proximal epithelial hyperM) (nominal)",
    padj_prox_epi_hyperM = "Bonferroni-adjusted P value",
    p_blood_immune_hypoM = "Spearman (continuous) or Kruskal-Wallis (categorical) P value, change in blood WID-SMK (immune hypoM) (nominal)",
    padj_blood_immune_hypoM = "Bonferroni-adjusted P value"))
rm(assoc_sensitivity, st10_inputs)

# =============================================================================
# SD9 — significant repeated measures correlations (IF-paper S13 format: only the set
# reported in the paper). Selection = the Fig 6b set in fig6-integration.qmd chunk
# "b) Repeated measures: interaction": rmcorr_full (cross-layer; helper-rmcorr.qmd) with
# p < 0.01, excluding pairs between the two flow cytometry panels and between immune scores
# (Immune age: general, ImmuneSMK) and flow cytometry in EITHER order (helper-rmcorr.qmd's own
# Immune-age x cytometry filter only catches one order). Gives 782 pairs / 327 features, as
# quoted in the Results.
# The change-from-baseline rmcorr columns (*.change) are NOT exported: rmcorr removes each
# participant's mean, so subtracting the baseline value leaves r/p/df unchanged — identical for
# all 782 pairs (and 58,614/58,653 tested pairs, none with opposite sign; checked 2026-11-28),
# so helper-rmcorr.qmd's raw/change sign-concordance filter is a no-op here. (In the IF paper the
# change columns differ for 160/1,248 pairs, so S13 keeps them.)

load(here("out/rmcorr_full.Rdata"))
sd9 <- corr |>
  dplyr::filter(p < 0.01) |>
  dplyr::filter(!(grepl("Flow", assay_lab1) & grepl("Flow", assay_lab2))) |>
  dplyr::filter(!(grepl("Flow", assay_lab1) & grepl("Immune", assay_lab2))) |>
  dplyr::filter(!(grepl("Immune", assay_lab1) & grepl("Flow", assay_lab2))) |>
  dplyr::transmute(assay1 = assay_lab1, variable_name1 = measure1, variable1 = label1,
                   assay2 = assay_lab2, variable_name2 = measure2, variable2 = label2,
                   r, p, df, ci_lo, ci_hi, ci_lvl, padj, padj_v2) |>
  dplyr::arrange(p) |>
  normalise_layers(c("assay1", "assay2")) |>
  fix_variable_labels("variable1") |> fix_variable_labels("variable2")
stopifnot(nrow(sd9) == 782)
n_feat_sd9 <- dplyr::n_distinct(c(paste(sd9$assay1, sd9$variable_name1), paste(sd9$assay2, sd9$variable_name2)))

write_sd(9, "RepeatedMeasures_Correlations",
  "Repeated measures correlations between features from different data layers across visits (P value <0.01).",
  # padj/padj_v2 = BH grouped by measure1 (padj_v2 excludes the self-correlation); not used for selection
  paste0("Repeated measures correlations (rmcorr) between pairs of features from different data layers across up to four visits per participant, computed on normalised values; ",
         "only pairs with P value <0.01 are included (n=", format(nrow(sd9), big.mark = ","),
         " pairs among ", n_feat_sd9, " features; see Methods). ",
         "Correlations between the two flow cytometry panels, and between the immune scores (ImmuneAge and ImmuneSMK) and the flow cytometry populations from which they are derived, are excluded. ",
         leg_trans_rmcorr, " ",
         "Columns: assay1, variable_name1, and variable1, data layer, dataset identifier, and label of the first feature (assay2, variable_name2, and variable2, second feature); ",
         "r, repeated measures correlation coefficient; p, P value; df, degrees of freedom; ci_lo and ci_hi, confidence interval bounds (level in ci_lvl); ",
         "padj and padj_v2, FDR-adjusted P values (Benjamini-Hochberg across all correlations of the first feature; padj_v2 excludes the feature's correlation with itself)."),
  sheets = list(rmcorr = sd9),
  dict = dict(
    `assay1 / assay2` = "Data layer of feature 1 / feature 2",
    `variable_name1 / variable_name2` = "Analysis key of feature 1 / feature 2",
    `variable1 / variable2` = "Display label of feature 1 / feature 2",
    r = "Repeated measures correlation coefficient (normalised values)", p = "Nominal P value (selection: p < 0.01)",
    df = "Error degrees of freedom",
    `ci_lo / ci_hi / ci_lvl` = "Confidence interval bounds and level",
    padj = "FDR-adjusted P value (Benjamini-Hochberg across all correlations of the first feature, including its self-correlation)",
    padj_v2 = "As padj, excluding the feature's correlation with itself"))

# =============================================================================
cat("\nSupplementary Table 1: participant characteristics remain the gtsummary table from st1.qmd.\n")
cat("Supplementary Table 2: PERMANOVA table remains the table produced in fig5-microb.qmd.\n")

# Supplementary Tables 1 and 2 are images in the Supplementary Information document; their
# legends are logged here so 00-Titles-and-Legends.md holds every legend.
titles_log[[length(titles_log) + 1]] <- list(kind = "Supplementary Table", number = 1,
  title = "Baseline characteristics of participants included in the study.",
  # st1.qmd: gtsummary by 3-level outcome, add_p() defaults, mean (SD) except smoking_py/triglycerides
  legend = paste("Participants are grouped by outcome at month 6: Cessation (M6), participants who completed the study and reported complete smoking cessation, verified by urine cotinine (higher compliance);",
                 "No cessation (M6), participants who completed the study and continued or reduced smoking (lower compliance); Dropout, participants who discontinued the study.",
                 "Continuous variables are mean (SD), except smoking pack years and triglycerides (median [IQR]); categorical variables are n (%).",
                 # gtsummary add_p() picked kruskal.test for all continuous and fisher.test for both categorical rows (checked 2026-11-28)
                 "P values compare the three groups (Kruskal-Wallis rank-sum test for continuous and Fisher's exact test for categorical variables).",
                 "BMI, body mass index; HbA1c, glycated haemoglobin; VO2peak, peak oxygen uptake."))
titles_log[[length(titles_log) + 1]] <- list(kind = "Supplementary Table", number = 2,
  title = "Overall and pairwise permutational analysis of variance of the Aitchison distance for groups with different smoking status at baseline and months 2, 4 and 6 of the smoking cessation intervention.",
  # src/pcoa_permanova.R summarize_permanova_aitchison(): adonis2 9999 perms; pairwise.adonis default 999 perms, Bonferroni
  legend = paste("Permutational multivariate analysis of variance (PERMANOVA) of robust Aitchison distances between microbiome samples from never-smoker controls of the parallel intermittent fasting study",
                 "and from participants of the smoking cessation arm at baseline (current smokers) and at months 2, 4, and 6 (split into smoking cessation [higher compliance] and no smoking cessation [lower compliance]).",
                 "Overall tests used 9,999 permutations; pairwise a posteriori tests at months 2, 4, and 6 (999 permutations) were Bonferroni-adjusted.",
                 "Columns: Sample type, saliva (oral microbiome) or stool (gut microbiome); Comparison, groups compared; P value, PERMANOVA P value;",
                 "Adjusted p value, Bonferroni-adjusted P value of the pairwise tests (NA for overall tests)."))

legend_block <- function(kind) {
  items <- Filter(function(t) t$kind == kind, titles_log)
  unlist(lapply(items[order(sapply(items, `[[`, "number"))], function(t) c(
    sprintf("**%s %d.** %s", t$kind, t$number, t$title), "",
    sprintf("*Legend:* %s", t$legend), "")))
}
n_sd <- sum(sapply(titles_log, `[[`, "kind") == "Supplementary Data")
titles_md <- c(
  "# Supplementary Tables and Supplementary Data: titles and legends",
  "",
  "Generated by 2-supplementary-data/make-supplementary-data.R. Titles and legends match the Supplementary",
  sprintf("Information document. Supplementary Tables 1 and 2 are included in that document; Supplementary Data 1–%d are provided as .xlsx files.", n_sd),
  "",
  "## Supplementary Tables", "",
  legend_block("Supplementary Table"),
  "## Supplementary Data", "",
  legend_block("Supplementary Data"))
writeLines(titles_md, file.path(out_dir, "00-Titles-and-Legends.md"))

cat("\nAll Supplementary Data files written to", out_dir, "\n")
