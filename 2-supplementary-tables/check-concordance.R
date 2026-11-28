# check-concordance.R (SMK) ----------------------------------------------------
# Verifies the rebuilt tables (SupplementaryTables-nov2026/) against the tables
# submitted with the Jul 2026 resubmission (../smk-resubmission-jul26/, manuscript
# numbering). Labels/column names/row order may differ; the VALUES must not: for every
# numeric column present in both versions, the SORTED value vectors are compared.
#
# Expected exception: ST10 was regenerated on 2026-11-16 after the st10.qmd (formerly st9.qmd) fix
# (kruskal.test(a, b) instead of the reversed kruskal.test(b, a)) on the current data,
# so its p_Success column, row count and Bonferroni-adjusted columns differ by design.
# On 2026-11-28 st10.qmd was rewritten: outcome i is binary (quit vs did not quit, dropouts =
# continued smoking; Wilcoxon rank-sum / Fisher), cig/day and intense activity are tested as
# numeric (were chi-squared on text levels), and outcome iv (blood WID-SMK immune hypoM) was added.
# ST11 was reduced on 2026-11-28 (IF-paper S13 format) to the 782 significant pairs reported
# in the Results / Fig 6b; it is checked as a SUBSET of the submitted all-pairs table instead.

suppressPackageStartupMessages({ library(dplyr); library(readxl); library(here) })
here::i_am('2-supplementary-tables/check-concordance.R')

new_dir <- here('SupplementaryTables-nov2026')
ref_dir <- here('..', 'smk-resubmission-jul26')
pairs <- list(
  list(lab = "ST03", new = "Table_ST03_Wilcoxon_CompleteCase.xlsx",            old = "Supplementary-Table-3.xlsx"),
  list(lab = "ST04", new = "Table_ST04_LMM_ModelA_AllParticipants.xlsx",       old = "Supplementary-Table-4.xlsx"),
  list(lab = "ST05", new = "Table_ST05_Wilcoxon_ComplianceComparison.xlsx",    old = "Supplementary-Table-5.xlsx"),
  list(lab = "ST06", new = "Table_ST06_LMM_ModelB_ComplianceInteraction.xlsx", old = "Supplementary-Table-6.xlsx"),
  list(lab = "ST07", new = "Table_ST07_Wilcoxon_PerProtocol.xlsx",             old = "Supplementary-Table-7.xlsx"),
  list(lab = "ST08", new = "Table_ST08_LMM_ModelC_PerProtocol.xlsx",           old = "Supplementary-Table-8.xlsx"),
  list(lab = "ST10", new = "Table_ST10_Baseline_Associations_Cessation.xlsx",  old = "Supplementary-Table-10.xlsx"),
  list(lab = "ST11", new = "Table_ST11_RepeatedMeasures_Correlations.xlsx",    old = "Supplementary-Table-11.xlsx"))

# the Nov 2026 tables use humanised statistic names (as make-supplementary-tables.R:
# humanise_stat_cols); map the submitted names the same way so columns line up
humanise <- function(nm) {
  nm <- gsub("^p\\.value_", "p_", nm)
  nm <- gsub("visitId(M[246])", "\\1", nm)
  nm <- gsub("compliancehigher compliance", "higher_compliance", nm, fixed = TRUE)
  nm <- gsub(":", "_x_", nm, fixed = TRUE)
  gsub(" compliance$", "", nm)
}

issues <- 0
for (p in pairs) {
  old <- readxl::read_xlsx(file.path(ref_dir, p$old))
  colnames(old) <- humanise(colnames(old))
  sheets <- setdiff(readxl::excel_sheets(file.path(new_dir, p$new)), "README")
  new <- readxl::read_xlsx(file.path(new_dir, p$new), sheet = sheets[1])

  # old ST10/9 stores Kruskal/chi-sq p as text in some columns -> coerce
  for (cl in colnames(old)) if (is.character(old[[cl]]) && grepl("^p_|^padj", cl))
    old[[cl]] <- suppressWarnings(as.numeric(old[[cl]]))
  for (cl in colnames(new)) if (is.character(new[[cl]]) && grepl("^p_|^padj", cl))
    new[[cl]] <- suppressWarnings(as.numeric(new[[cl]]))

  if (p$lab == "ST11") {   # subset check: every new row's (r, p, df) present in the submitted table
    # (submitted table has labels only, and labels were since harmonised, so match on the statistics)
    ko <- paste(signif(old$r, 12), signif(old$p, 12), old$df); kn <- paste(signif(new$r, 12), signif(new$p, 12), new$df)
    m <- match(kn, ko); ok <- !anyNA(m)
    if (!ok) issues <- issues + 1
    cat(sprintf("%s: %-10s subset of submitted table: %d/%d rows found with identical r, p, df\n", p$lab,
                if (ok) "CONCORDANT" else "CHECK", sum(!is.na(m)), length(kn)))
    next
  }
  num_old <- names(old)[sapply(old, is.numeric)]
  num_new <- names(new)[sapply(new, is.numeric)]
  shared  <- intersect(num_old, num_new)
  only_old <- setdiff(num_old, shared); only_new <- setdiff(num_new, shared)

  row_note <- if (nrow(old) == nrow(new)) sprintf("rows %d = %d", nrow(old), nrow(new))
              else sprintf("ROWS DIFFER: old %d vs new %d", nrow(old), nrow(new))

  bad_cols <- c()
  for (cl in shared) {
    a <- sort(old[[cl]], na.last = TRUE); b <- sort(new[[cl]], na.last = TRUE)
    if (length(a) != length(b)) { bad_cols <- c(bad_cols, paste0(cl, " (n)")); next }
    na_mismatch <- sum(is.na(a)) != sum(is.na(b))
    diff <- suppressWarnings(max(abs(a - b), na.rm = TRUE))
    if (na_mismatch || (is.finite(diff) && diff > 0)) bad_cols <- c(bad_cols, sprintf("%s (max|d|=%.3g)", cl, diff))
  }

  status <- if (length(bad_cols) == 0 && nrow(old) == nrow(new)) "CONCORDANT" else "CHECK"
  if (status != "CONCORDANT") issues <- issues + 1
  cat(sprintf("%s: %-10s %s; %d shared numeric cols%s%s%s\n",
              p$lab, status, row_note, length(shared),
              if (length(bad_cols)) paste0("; VALUE DIFFS: ", paste(bad_cols, collapse = ", ")) else "",
              if (length(only_old)) paste0("; only-old cols: ", paste(only_old, collapse = ", ")) else "",
              if (length(only_new)) paste0("; only-new cols: ", paste(only_new, collapse = ", ")) else ""))
}
cat(sprintf("\n%s\n", if (issues == 0) "All comparable tables fully concordant."
                      else paste(issues, "table(s) flagged — see CHECK lines.")))
