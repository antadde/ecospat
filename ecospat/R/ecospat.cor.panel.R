
# Adjusted by L. Mathys, 2006, modified by N.E. Zimmermann
 panel.cor <- function(x, y, digits = 2, prefix = "", cex.cor) {
#   usr <- par("usr")
#   on.exit(par(usr))
  par(usr = c(0, 1, 0, 1))
  corl <- cor(x, y)
  r <- abs(corl)
  txt <- format(c(corl, 0.123456789), digits = digits)[1]
  txt <- paste(prefix, txt, sep = "")
  if (missing(cex.cor)) 
    cex <- 0.8/strwidth(txt)
  text(0.5, 0.5, txt, cex = cex * r)
}


# Adjusted by L. Mathys, 2006
panel.hist <- function(x) {
  usr <- par("usr")
  par(usr = c(usr[1:2], 0, 1.5))
  # par(usr = c(0, 1, 0, 1.5))
  h <- hist(x, plot = FALSE)
  breaks <- h$breaks
  nB <- length(breaks)
  y <- h$counts
  y <- y/max(y)
  rect(breaks[-nB], 0, breaks[-1], y, col = "skyblue3")
}


panel.smooth <- function(x, y, col = par("col"), bg = NA, pch = par("pch"), cex = 1, 
  col.smooth = "red", span = 2/3, iter = 3, ...) {
  points(x, y, pch = pch, col = col, bg = bg, cex = cex)
  ok <- is.finite(x) & is.finite(y)
  if (any(ok)) 
    lines(stats::lowess(x[ok], y[ok], f = span, iter = iter), col = col.smooth)
}



#' @name cor_plot
#' @usage cor_plot(data)
#'
#' ecospat.cor.plot(data)
#' @title Correlation Plot
#' @description A scatter plot of matrices, with bivariate scatter plots below the diagonal, histograms on the diagonal, and the Pearson correlation above the diagonal. Useful for descriptive statistics of small data sets (better with less than 10 variables).
#' @param data A dataframe object with environmental variables.
#' @details Adapted from the pairs help page. Uses panel.cor, and panel.hist, all taken from the help pages for pairs. It is a simplifies version of \code{ pairs.panels}() function of the package \code{psych}.
#' @returns A scatter plot matrix is drawn in the graphic window. The lower off diagonal draws scatter plots, the diagonal histograms, the upper off diagonal reports the Pearson correlation.
#' @author Adjusted by L. Mathys, 2006, modified by N.E. Zimmermann
#' @examples data <- ecospat_test_data[,4:8]
#' cor_plot(data)
#' @export ecospat.cor.plot
ecospat.cor.plot <- function(data) {
  pairs(data, lower.panel = panel.smooth, diag.panel = panel.hist, upper.panel = panel.cor)
  
}

