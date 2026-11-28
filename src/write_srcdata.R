#' @name write_srcdata
#' @description Write a figure source-data table (srcdata/) as tab-separated text, one
#' record per line. Plot-label formatting is flattened so the file parses cleanly:
#' line breaks (e.g. "Blood\nomics" from str_wrap) become spaces, and markdown bold
#' (**) and simple HTML tags (<b>, <i>, <sup>, <sub>, <span>, <br>) are removed.
#' @param x data frame or matrix
#' @param file output path
#' @param rownames if not NULL, row names are kept as a first column with this name
#' (use for heatmap matrices, whose row names carry the feature/covariate labels)
write_srcdata <- function(x, file, rownames = NULL) {
  x <- as.data.frame(x, check.names = FALSE)
  if (!is.null(rownames)) x <- tibble::rownames_to_column(x, rownames)
  clean <- function(v) {
    v <- gsub("\\s*\n\\s*", " ", v)
    v <- gsub("</?(b|i|sup|sub|span|br)( [^>]*)?/?>", "", v)
    v <- gsub("**", "", v, fixed = TRUE)
    trimws(v)
  }
  x <- dplyr::mutate(x, dplyr::across(dplyr::where(function(v) is.character(v) || is.factor(v)),
                                      ~ clean(as.character(.x))))
  colnames(x) <- clean(colnames(x))
  utils::write.table(x, file = file, quote = FALSE, sep = "\t",
                     row.names = FALSE, col.names = TRUE)
  invisible(x)
}
