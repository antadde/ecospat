# Run from the repository root with Rscript --vanilla tools/generate-documentation.R
# Use a UTF-8 locale and an R library with ecospat's DESCRIPTION dependencies
# and roxygen2 7.3.3. The generator is a maintenance tool outside the package.
# Edit roxygen comments in ecospat/R and commit them with ecospat/man and
# ecospat/NAMESPACE. A second run should produce no changes to those outputs.
if (!file.exists("ecospat/DESCRIPTION")) {
  stop("Run this script from the ecospat repository root.", call. = FALSE)
}
if (!requireNamespace("roxygen2", quietly = TRUE) ||
    as.character(utils::packageVersion("roxygen2")) != "7.3.3") {
  stop("Install roxygen2 7.3.3 in the current R library.", call. = FALSE)
}
if (!l10n_info()[["UTF-8"]]) {
  stop("Run this script with a UTF-8 locale.", call. = FALSE)
}
roxygen2::roxygenise(package.dir = "ecospat", roclets = c("rd", "namespace"))
