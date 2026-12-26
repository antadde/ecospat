#### Calculating Boyce index as in Hirzel et al. 2006
# fit: A vector or a SpatRaster containing the predicted suitability values 
# obs: A vector containing the predicted suitability values or xy-coordinates (if fit is a Raster-Layer) of the validation points (presence records)
# nclass : number of classes or vector with classes threshold. If nclass=0, Boyce index is calculated with a moving window (see next parameters)
# windows.w : width of the moving window (by default 1/10 of the suitability range)
# res : number of moving-window steps (100 steps give 101 windows by default)
# PEplot : if True, plot the predicted to expected ratio along the suitability class
# rm.duplicate : if TRUE, the correlation exclude successive duplicated values
# method : correlation method used to compute the boyce index


#' @name boyce
#' @usage boyce(
#'   fit,
#'   obs,
#'   nclass = 0,
#'   window.w = "default",
#'   res = 100,
#'   PEplot = TRUE,
#'   rm.duplicate = TRUE,
#'   method = "spearman"
#' )
#'
#' ecospat.boyce(
#'   fit,
#'   obs,
#'   nclass = 0,
#'   window.w = "default",
#'   res = 100,
#'   PEplot = TRUE,
#'   rm.duplicate = TRUE,
#'   method = "spearman"
#' )
#' @title Boyce Index for Presence-Only Model Evaluation
#' @description Evaluate how well predicted suitability is associated with observed
#' presences relative to the available background predictions. Absence records are not
#' required. The default continuous Boyce index uses moving windows and
#' Spearman rank correlation. Fixed suitability classes and alternative
#' correlation methods are also available.
#' @param fit Background suitability values: a nonempty finite numeric vector
#'   without dimensions, or a single-layer \code{SpatRaster} from \pkg{terra}.
#'   Missing raster cells (NA/NaN) are excluded; infinite values and rasters
#'   with no usable values are rejected.
#' @param obs Suitability values at presence sites, supplied as a finite
#'   numeric vector without dimensions, not presence/absence labels. If
#'   \code{fit} is a \code{SpatRaster}, a two-column numeric matrix or
#'   data.frame of x/y coordinates may also be supplied. Coordinates must be
#'   finite, in the raster's CRS, and each must extract a finite suitability
#'   value from within the raster. No CRS transformation is performed.
#'   Repeated records are retained. Empty numeric vectors and valid zero-row
#'   coordinate tables are allowed.
#' @param nclass \code{0} for moving windows (default); a positive integer
#'   for that number of equally spaced fixed classes; or a vector of at least
#'   two distinct, finite interior thresholds to define classes manually.
#'   Thresholds are sorted and must lie strictly inside the combined suitability
#'   range. A scalar is always a class count, not a threshold.
#' @param window.w Moving-window width: \code{"default"} uses one tenth of
#'   the \code{fit} range. An explicit width must be a finite positive numeric
#'   scalar no greater than the combined suitability range. Ignored for fixed
#'   classes. See Details for constant predictions.
#' @param res A finite positive integer specifying the number of steps between
#'   moving-window positions. Normally, \code{res} steps give \code{res + 1}
#'   windows (101 by default). Ignored for fixed classes.
#' @param PEplot Whether to draw the predicted-to-expected (P/E) ratio against
#'   suitability. A single logical value; numeric 0/1 is also accepted.
#' @param rm.duplicate Whether to retain only the last position in each run
#'   of exactly equal consecutive P/E ratios when calculating the correlation.
#'   A single logical value; numeric 0/1 is also accepted.
#' @param method Correlation method: \code{"spearman"} (default),
#'   \code{"pearson"} or \code{"kendall"}. Unambiguous abbreviations are
#'   accepted. The method is validated even when the score is undefined.
#' @details Boyce et al. (2002) evaluated presence frequencies relative to availability
#' across ordered suitability classes. Hirzel et al. (2006) developed the
#' continuous Boyce index using constant-width moving windows and Spearman
#' rank correlation.
#'
#' \strong{Workflow:}
#' \enumerate{
#'   \item Supply predicted suitability values for the background (\code{fit})
#'   and at observed presence sites (\code{obs}).
#'   \item Define suitability intervals using moving windows (default) or
#'   fixed classes.
#'   \item Calculate the P/E ratio for each informative interval.
#'   \item Calculate the correlation between suitability and P/E, after
#'   optional removal of consecutive duplicate ratios.
#'   \item Examine both the index and the P/E curve.
#' }
#' @section Scientific interpretation:
#'
#' For each suitability interval \eqn{W}, this function calculates the
#' observed presence frequency and the expected frequency based on the
#' background:
#' \deqn{P(W) = N_{\mathrm{obs}}(W) / N_{\mathrm{obs}}, \qquad
#'        E(W) = N_{\mathrm{fit}}(W) / N_{\mathrm{fit}}.}{P(W) = N_obs(W) / N_obs; E(W) = N_fit(W) / N_fit.}
#' The numerators count presence records and background values within the
#' interval; the denominators are their respective totals. Both frequencies
#' are proportions. In the historical predicted-to-expected (P/E) terminology,
#' \eqn{P} is based on predicted suitability values at observed presence sites,
#' not on presences predicted by the model. No binary threshold is needed.
#'
#' Relative to the background, \eqn{P/E} is greater than one for
#' overrepresented presences, equal to one when the frequencies match,
#' and less than one for underrepresented presences. For example, if 20 of
#' 100 observed presences and 100 of 1000 background values fall within an
#' interval, \eqn{P = 0.2}, \eqn{E = 0.1} and \eqn{P/E = 2}. Presences are
#' then twice as frequent in this interval as expected from the background.
#'
#' The index summarizes the association between suitability and P/E.
#' Defined values range from -1 to 1:
#' \itemize{
#'   \item Positive values indicate that presences tend to be increasingly
#'   represented, relative to the background, towards higher suitability.
#'   \item Negative values indicate the opposite tendency.
#'   \item Values near zero indicate little association according to the
#'   chosen correlation; they do not establish that the predictions are random.
#' }
#' A high index does not establish probability calibration. Background choice
#' and sampling bias affect interpretation. Raster cells are counted equally,
#' without cell-area weights. Use independent evaluation presences whenever
#' possible.
#' @section Moving windows and fixed classes:
#'
#' The suitability range extends from the minimum to the maximum of the
#' combined \code{fit} and \code{obs} values. Moving windows begin at the lower
#' boundary and the final window reaches the upper boundary. Each window
#' includes both endpoints. With overlapping windows, a record may contribute
#' to multiple intervals, so frequencies across windows need not sum to one.
#' The width controls the smoothing of the P/E curve, while \code{res} controls
#' the spacing between window positions. Neither is adjusted automatically.
#'
#' A positive window width equal to the full combined range gives one interval.
#' A zero default width is allowed only when all suitability values are
#' identical. If the \code{fit} range is zero but the combined range is not,
#' specify a positive width.
#'
#' With fixed classes, \code{nclass = k} defines exactly \code{k}
#' nondegenerate classes using \code{k + 1} ordered boundaries.
#' Manual thresholds and the two range endpoints define the full partition.
#' Classes include their lower boundary and exclude their upper boundary,
#' except that the final class includes the maximum. Each value belongs to
#' one class. Fixed classes require a nonzero suitability range.
#' @section Correlation and duplicate handling:
#'
#' Spearman rank correlation is the conventional continuous Boyce measure.
#' Pearson measures linear association, whereas Kendall assesses rank
#' concordance. Pearson uses the returned interval midpoints (\code{HS});
#' Spearman and Kendall retain the lower-boundary rank convention.
#' The change from lower boundaries to midpoints for Pearson can affect
#' scores for unequal-width classes. For equal-width intervals, it leaves
#' Pearson correlations unchanged in ordinary numerical conditions.
#' At extreme offsets or very small interval spacing, floating-point
#' rounding can cause differences, ties or undefined midpoint correlations.
#'
#' P/E ratios are rounded to ten decimal places before duplicate handling.
#' With \code{rm.duplicate = TRUE}, only the last position in each consecutive
#' run of equal retained ratios is used for correlation. For example, for
#' ratios 0.5, 1, 1, 2, the first, third and fourth positions are used.
#' Nonconsecutive repeats remain. This changes the influence of repeated
#' values on the score, not the returned P/E curve.
#'
#' These interval discretization and duplicate-handling conventions, and the
#' additional correlations, are implementation choices in ecospat.
#' @section Input checks and undefined results:
#'
#' Numeric inputs are validated without filtering, imputation or coercion.
#' Suitability values need not be probabilities: negative values and the
#' 0--1000 scale are supported. Invalid presence coordinates or extracted
#' values cause errors, not silent removal of records.
#'
#' An interval with \eqn{P=0} and \eqn{E>0} has a valid zero ratio.
#' Intervals with \eqn{P=E=0} are excluded. If \eqn{P>0} and \eqn{E=0},
#' the index is undefined: a warning is emitted, \code{cor = NA} is returned,
#' and the infinite ratio and its midpoint are retained for diagnosis.
#'
#' Moving windows can leave gaps if their spacing is large relative to their
#' width. If any background or presence values fall outside all windows,
#' a warning reports the two counts and recommends increasing \code{res} or
#' \code{window.w}. The correlation is undefined (\code{NA}), but the P/E
#' ratios, frequency denominators and interval midpoints are preserved.
#' Gaps alone do not invalidate a score if all input values are covered.
#' Fixed classes are unaffected.
#'
#' Presence suitability values outside the sampled background range trigger
#' a warning but remain in the combined range and calculation. Such values
#' do not necessarily invalidate the index, provided the informative intervals
#' have positive expected frequencies and all other conditions for correlation
#' are met.
#'
#' Empty observations, fewer than two selected pairs, or constant ratios or
#' correlation coordinates yield an undefined correlation (\code{NA}).
#' R's correlation routine may warn about zero standard deviation.
#' @section The P/E plot:
#'
#' The curve complements the index by showing where presences are
#' overrepresented or underrepresented along the suitability gradient.
#' Declining portions reveal departures from the expected increasing
#' relationship, while flat portions may indicate limited differentiation
#' between suitability levels. Different curve shapes can have the same
#' rank correlation.
#'
#' Points are drawn at interval midpoints. In ordinary plots, grey points
#' show all retained ratios and black points mark those selected for
#' correlation after duplicate handling. For unsupported or uncovered evaluations,
#' finite diagnostic points are displayed where possible, with an undefined
#' index label; infinite ratios are not plotted. Empty diagnostics
#' produce a labelled empty frame.
#' @returns A list with three components, in this order:
#' \item{F.ratio}{Numeric vector of P/E ratios, rounded to ten decimal places
#' and ordered by interval position. Intervals with P=E=0 are excluded;
#' valid zeros and diagnostic infinities are retained.}
#' \item{cor}{The selected correlation coefficient, rounded to three decimal
#' places, or \code{NA} when undefined.}
#' \item{HS}{Numeric vector of interval midpoints (habitat suitability), aligned
#' with \code{F.ratio}. Duplicate handling does not shorten either vector.
#' Empty observations give empty vectors.}
#' @author Blaise Petitpierre \email{bpetitpierre@gmail.com} and Frank Breiner
#' \email{frank.breiner@unil.ch}, with updates by Flavien Collart and
#' Antoine Adde \email{antoine.adde@unil.ch}.
#' @references Boyce, M.S., P.R. Vernier, S.E. Nielsen and F.K.A. Schmiegelow. 2002.
#' Evaluating resource selection functions. \emph{Ecol. Model.},
#' \bold{157}, 281--300.
#' \url{https://doi.org/10.1016/S0304-3800(02)00200-4}.
#'
#' Hirzel, A.H., G. Le Lay, V. Helfer, C. Randin and A. Guisan. 2006.
#' Evaluating the ability of habitat suitability models to predict species
#' presences. \emph{Ecol. Model.}, \bold{199}, 142--152.
#' \url{https://doi.org/10.1016/j.ecolmodel.2006.05.017}.
#' @seealso \code{\link{esm_ensemble_evaluation}},
#' \code{\link{esm_threshold}}
#' @examples data("ecospat_test_data")
#' # Stored GLM predictions illustrate evaluation without refitting a model.
#' fit <- ecospat_test_data$glm_Saxifraga_oppositifolia
#' obs <- fit[ecospat_test_data$Saxifraga_oppositifolia == 1]
#'
#' # Moving windows reveal how presence representation changes with suitability.
#' # P/E > 1 indicates more presences than expected from this background.
#' boyce <- boyce(fit = fit, obs = obs)
#' boyce$cor
#' head(data.frame(HS = boyce$HS, PE = boyce$F.ratio))
#'
#' # Five disjoint classes provide a coarser view of the same relationship.
#' # A different score reflects a different grouping of the suitability values.
#' classes <- boyce(fit = fit, obs = obs, nclass = 5)
#' classes$cor
#' data.frame(HS = classes$HS, PE = classes$F.ratio)
#'
#' # Raster input: extract suitability at observed presence coordinates.
#' # The masked cell (NA) is excluded from the background.
#' suitability <- terra::rast(nrows = 2, ncols = 3, xmin = 0, xmax = 3,
#'   ymin = 0, ymax = 2, crs = "EPSG:4326", vals = c(0, 0.25, 0.5, 0.75, 1, NA))
#' xy <- terra::xyFromCell(suitability, c(3, 5))
#' raster_boyce <- boyce(fit = suitability, obs = xy,
#'   nclass = 2, PEplot = FALSE)
#' raster_boyce$cor
#' @export ecospat.boyce
ecospat.boyce <- function(fit, obs, nclass = 0, window.w = "default", res = 100, 
                          PEplot = TRUE, rm.duplicate = TRUE, method = 'spearman') {
  
  if (missing(fit)) stop("fit must be supplied")
  if (missing(obs)) stop("obs must be supplied")
  if (!inherits(fit, "SpatRaster")) {
    if (!is.numeric(fit) || is.complex(fit) || !is.null(dim(fit)) ||
        !length(fit) || any(!is.finite(fit)))
      stop("fit must be a nonempty finite numeric vector")
    if (!is.numeric(obs) || is.complex(obs) || !is.null(dim(obs)) || any(!is.finite(obs)))
      stop("obs must be a finite numeric vector (possibly empty)")
  }
  if (!is.numeric(nclass) || is.complex(nclass) || !is.null(dim(nclass)) ||
      !length(nclass) || any(!is.finite(nclass)))
    stop("nclass must be a nonempty finite numeric vector")
  flags <- list(PEplot = PEplot, rm.duplicate = rm.duplicate)
  for (flag in names(flags)) {
    value <- flags[[flag]]
    if (!(is.logical(value) || is.numeric(value)) || is.complex(value) ||
        !is.null(dim(value)) || length(value) != 1L || is.na(value) || !value %in% c(0, 1))
      stop(flag, " must be TRUE or FALSE (numeric 0 or 1 is also accepted)")
  }
  if (!is.character(method) || length(method) != 1L || is.na(method) || !is.null(dim(method)))
    stop("method must be a single correlation method")
  method <- match.arg(method, c("spearman", "pearson", "kendall"))

  #### internal function calculating predicted-to-expected ratio for each class-interval
  boycei <- function(interval, obs, fit) {
    if (moving || interval[2] == maxi) {
      pi <- sum(as.numeric(obs >= interval[1] & obs <= interval[2])) / length(obs)
      ei <- sum(as.numeric(fit >= interval[1] & fit <= interval[2])) / length(fit)
    } else {
      pi <- sum(as.numeric(obs >= interval[1] & obs < interval[2])) / length(obs)
      ei <- sum(as.numeric(fit >= interval[1] & fit < interval[2])) / length(fit)
    }
    return(round(pi/ei,10))
  }
  
  # if (inherits(fit,"RasterLayer")) {
#   if (is.data.frame(obs) || is.matrix(obs)) {
#     obs <- extract(fit, obs)
#   }
#   fit <- getValues(fit)
#   fit <- fit[!is.na(fit)]
# }
  if (inherits(fit, "SpatRaster")) {
    if (terra::nlyr(fit) != 1L) stop("fit SpatRaster must be single-layer")
    if (!terra::hasValues(fit)) stop("fit SpatRaster must contain values")
    background <- as.numeric(terra::values(fit, na.rm = TRUE))
    if (!length(background)) stop("fit SpatRaster has no usable background values")
    if (any(is.infinite(background))) stop("fit SpatRaster background must not contain infinite values")
    if (is.data.frame(obs) || is.matrix(obs)) {
      numeric.coordinates <- if (is.data.frame(obs)) {
        all(vapply(obs, function(x) is.numeric(x) && !is.complex(x) && is.null(dim(x)), logical(1)))
      } else is.numeric(obs) && !is.complex(obs)
      if (ncol(obs) != 2L || !numeric.coordinates)
        stop("obs coordinates must be a two-column numeric matrix or data.frame")
      xy <- as.matrix(obs)
      if (any(!is.finite(xy))) stop("obs coordinates must be finite")
      if (!nrow(xy)) {
        obs <- numeric()
      } else {
        if (anyNA(terra::cellFromXY(fit, xy)))
          stop("obs coordinates must lie inside the fit SpatRaster")
        obs <- terra::extract(fit, xy)
        if (ncol(obs) != 1L || nrow(obs) != nrow(xy))
          stop("obs coordinates must extract exactly one suitability value per record")
        obs <- as.numeric(obs[, 1])
        if (any(!is.finite(obs))) stop("obs coordinates must extract finite suitability values")
      }
    } else if (!is.numeric(obs) || is.complex(obs) || !is.null(dim(obs)) || any(!is.finite(obs))) {
      stop("obs must be a finite numeric vector (possibly empty)")
    }
    fit <- background
  }
  
  if (length(fit) && length(obs) && all(is.finite(fit)) && all(is.finite(obs)) &&
      any(obs < min(fit) | obs > max(fit))) {
    warning("Presence suitability values fall outside the background range; observations and the combined suitability domain are retained")
  }

  mini <- min(fit,obs)
  maxi <- max(fit,obs)
  moving <- length(nclass) == 1 && nclass == 0
  
  if(length(nclass)==1){
    if (nclass == 0) { #moving window
      if (!is.numeric(res) || is.complex(res) || !is.null(dim(res)) ||
          length(res) != 1L || !is.finite(res) || res <= 0 || res != floor(res))
        stop("res must be a finite positive integer scalar")
      default.width <- is.character(window.w) && is.null(dim(window.w)) &&
        length(window.w) == 1L && !is.na(window.w) && window.w == "default"
      if (!default.width && (!is.numeric(window.w) || is.complex(window.w) ||
          !is.null(dim(window.w)) || length(window.w) != 1L || !is.finite(window.w) ||
          window.w <= 0 || window.w > maxi - mini))
        stop('window.w must be "default" or a finite positive numeric scalar no greater than the combined suitability range')
      if (default.width) {window.w <- (max(fit) - min(fit))/10}
      if (default.width && window.w == 0 && maxi > mini)
        stop("The default window.w is zero on a nondegenerate combined suitability domain; supply a positive width")
      vec.mov <- seq(from = mini, to = maxi - window.w, by = (maxi - mini - window.w)/res)
      interval <- cbind(vec.mov, vec.mov + window.w)
      interval[nrow(interval), 2] <- maxi  # Include the upper suitability endpoint.
    } else{ #window based on nb of class
      if (!is.numeric(nclass) || !is.finite(nclass) || nclass < 1 || nclass != floor(nclass))
        stop("nclass must be a positive integer class count (or 0 for moving windows)")
      vec.mov <- seq(from = mini, to = maxi, length.out = nclass + 1)
      if (any(diff(vec.mov) <= 0))
        stop("The suitability domain cannot form the requested nondegenerate classes")
      interval <- cbind(vec.mov[-length(vec.mov)], vec.mov[-1])
    }
  } else{ #user defined window
    if (!is.numeric(nclass) || any(!is.finite(nclass)))
      stop("Manual thresholds must be finite numeric values")
    if (anyDuplicated(nclass))
      stop("Manual thresholds must not contain duplicate values")
    if (any(nclass <= mini | nclass >= maxi))
      stop("Manual thresholds must be strictly inside the suitability domain, excluding endpoints")
    vec.mov <- c(mini, sort(nclass), maxi)
    interval <- cbind(vec.mov[-length(vec.mov)], vec.mov[-1])
  }
  
  incomplete <- FALSE
  if (moving && nrow(interval) > 1L) {
    covered.ends <- cummax(interval[, 2])
    if (any(interval[-1, 1] > head(covered.ends, -1))) {
      count.uncovered <- function(x) {
        index <- findInterval(x, interval[, 1])
        sum(x > covered.ends[index])
      }
      omitted <- c(fit = count.uncovered(fit), obs = count.uncovered(obs))
      incomplete <- any(omitted > 0)
      if (incomplete) warning(sprintf(
        "Boyce index is undefined: moving windows leave %.0f fit and %.0f obs values uncovered; increase res or window.w",
        omitted[1], omitted[2]))
    }
  }

  f <- apply(interval, 1, boycei, obs, fit)
  to.keep <- which(f != "NaN")  # index to keep no NaN data
  f <- f[to.keep]
  HS <- apply(interval, 1, sum)/2  # mean habitat suitability in the moving window
  HS <- HS[to.keep]  #exclude the NaN
  undefined <- any(is.infinite(f))
  if (undefined) warning("Boyce index is undefined: positive presence frequency with zero expected frequency")
  if (undefined || incomplete) {
    b <- NA
  } else if (length(f) < 2) {
    b <- NA  #at least two points are necessary to draw a correlation
    r <- seq_along(f)
  } else {
    r<-1:length(f)
    if(rm.duplicate == TRUE){
      r <- c(which(f[-length(f)] != f[-1]), length(f))  # Keep each run's final value.
    }
    coordinates <- if (method == "pearson") HS else vec.mov[to.keep]
    b <- cor(f[r], coordinates[r], method = method)  # calculation of the correlation (i.e. Boyce index) after removing successive duplicated values
  }
  if (PEplot == TRUE && (undefined || incomplete)) {
    finite <- is.finite(f)
    if (any(finite)) {
      plot(HS[finite], f[finite], xlab = "Habitat suitability",
           ylab = "Predicted/Expected ratio", col = "grey", cex = 0.75)
    } else {
      plot(c(mini, maxi), c(0, 1), type = "n", xlab = "Habitat suitability",
           ylab = "Predicted/Expected ratio")
    }
    reason <- if (incomplete && undefined) "uncovered input values; zero expected frequency" else
      if (incomplete) "uncovered input values" else "zero expected frequency"
    graphics::mtext(paste0("Boyce index undefined (", reason, ")"), side = 3)
  } else if (PEplot == TRUE && !length(f)) {
    plot(c(mini, maxi), c(0, 1), type = "n", xlab = "Habitat suitability",
         ylab = "Predicted/Expected ratio")
    graphics::mtext("Boyce index undefined (no usable P/E ratios)", side = 3)
  } else if (PEplot == TRUE) {
    plot(HS, f, xlab = "Habitat suitability", ylab = "Predicted/Expected ratio", col = "grey", cex = 0.75)
    points(HS[r], f[r], pch = 19, cex = 0.75)
  }
  return(list(F.ratio = f, cor = round(b, 3), HS = HS))
}
