#' @name esm_threshold
#' @usage esm_threshold(ESM.EnsembleModeling.output, PEplot = FALSE)
#'
#' ecospat.ESM.threshold(ESM.EnsembleModeling.output, PEplot = FALSE)
#' @title Full-Data Evaluation and Binary Thresholds for Ensembles of Small Models
#' @description Calculates training-data evaluation scores and probability thresholds for
#' turning algorithm-level ESM projections into binary presence--absence
#' predictions.
#' @param ESM.EnsembleModeling.output An ensemble result list returned by \code{\link[ecospat]{esm_ensemble_modeling}}.
#' @param PEplot Logical indicating whether to plot the predicted-to-expected ratios used for the Boyce index. Defaults to \code{FALSE}; see \code{\link[ecospat]{boyce}}.
#' @details The function evaluates the Full-data predictions in \code{ESM.fit}, using
#' the observed binary response (\code{resp.var}). These are predictions at
#' the observations used to fit the Full models. The scores are training-data
#' diagnostics, not independent validation or pooled scores. For held-out
#' evaluation, see \code{\link{esm_ensemble_modeling}} and
#' \code{\link{esm_ensemble_evaluation}}.
#'
#' For multiple algorithms, one row is returned per Full algorithm prediction
#' column. No threshold is calculated for the final mixed \code{EF} ensemble,
#' because \code{ESM.fit} does not contain a Full combined-EF prediction.
#'
#' Predictions are divided by 1,000 before evaluation. All returned cutoffs
#' use the 0--1 scale, unlike the 0--1000 ensemble projections. Divide the
#' projections by 1,000 or multiply the threshold by 1,000 before applying it.
#' @section Thresholds and evaluation scores:
#'
#' \describe{
#'   \item{\code{TSS.th}}{The cutoff maximizing sensitivity plus specificity,
#'   calculated by \code{PresenceAbsence::optimal.thresholds} on a grid from
#'   0 to 1 in steps of 0.01, with the arithmetic mean of tied optimal
#'   cutoffs. Sensitivity, specificity, Kappa and TSS are evaluated at this
#'   cutoff. PresenceAbsence classifies predictions strictly greater than
#'   the cutoff as present, except at zero where equality is included.}
#'   \item{\code{MPA1.0}, \code{MPA0.95}, \code{MPA0.90}}{Minimum predicted
#'   area (MPA) cutoffs based only on predictions at observed presences:
#'   the minimum, 5th percentile and 10th percentile, respectively.
#'   Their intended retained fractions of observed presences are 1, 0.95
#'   and 0.90; these are probability cutoffs, not spatial area estimates.
#'   Default R quantile interpolation and rounding to three decimals mean
#'   that finite-sample retained fractions need not equal these values exactly.}
#'   \item{\code{Boyce.th.min}, \code{Boyce.th.max}}{Cutoffs derived from the
#'   predicted-to-expected (P/E) ratio curve described below.}
#' }
#' AUC is direction-preserving (half credit for ties and values below 0.5
#' retained); SomersD is signed (2 AUC minus 1). AUC standard errors use
#' the rank-based definition.
#' @section Boyce index and P/E thresholds:
#'
#' The Boyce index uses \code{\link{boyce}} with its default moving
#' windows, duplicate handling and Spearman correlation. All Full predictions
#' represent the available suitability values, and predictions at presences
#' represent the observed values. A P/E ratio greater than one indicates
#' that presences are more frequent than expected in that suitability window.
#'
#' Boyce thresholds are midpoints of adjacent window centers that bracket an
#' upward crossing of P/E = 1. If all finite ratios at most one precede all
#' finite ratios greater than one, both cutoffs use the last window at or below
#' one and the first above one. Otherwise, the minimum cutoff uses the first
#' window above one and its preceding window; the maximum cutoff uses the
#' last window at or below one and its following window. Each bracket must
#' contain adjacent, finite ratios and window centers, with an upward crossing.
#' An undefined Boyce correlation does not by itself invalidate a valid bracket.
#'
#' Set \code{PEplot = TRUE} to display the P/E plot when sufficient finite
#' windows are available. An unavailable plot is skipped with a warning.
#' @section Unavailable diagnostics:
#'
#' Accuracy metrics require complete finite predictions and both binary
#' response classes. MPA requires valid binary responses and finite
#' predictions at observed presences; missing absence predictions do not
#' invalidate MPA. Boyce additionally requires finite predictions at all
#' observations. Without presences, MPA and Boyce are undefined.
#'
#' Unavailable diagnostics return \code{NA} with model-specific warnings.
#' A missing Boyce crossing bracket invalidates only its corresponding
#' threshold. Constant predictions can yield valid accuracy and MPA results
#' even when Boyce is undefined.
#' @returns A data frame with one row per Full prediction column and the following fields:
#' \item{model}{The prediction-column identifier.}
#' \item{sensitivity, specificity, Kappa, TSS}{Accuracy measures at the
#' sensitivity-plus-specificity cutoff.}
#' \item{AUC, SomersD}{Direction-preserving AUC and signed SomersD.}
#' \item{sensitivity.sd, specificity.sd, Kappa.sd, AUC.sd}{Standard errors of
#' the corresponding measures.}
#' \item{Boyce}{The Boyce index.}
#' \item{TSS.th}{The sensitivity-plus-specificity cutoff.}
#' \item{MPA1.0, MPA0.95, MPA0.90}{Thresholds based on the minimum, 5th percentile
#' and 10th percentile of presence predictions.}
#' \item{Boyce.th.min, Boyce.th.max}{Thresholds based on predicted-to-expected
#' ratio crossings, as described above.}
#' All thresholds use the 0--1 scale. Undefined diagnostics are \code{NA};
#' with no Full prediction columns, the result is \code{NULL}.
#' @section Example workflow:
#'
#' After running the example in \code{\link{esm_modeling}}:
#' \preformatted{
#' cutoffs <- esm_threshold(ensemble)
#' cutoffs[, c("model", "TSS.th", "MPA0.95")]
#' }
#' For example, convert a GLM ensemble prediction to the 0--1 scale before
#' applying a cutoff from its Full GLM row. Do not apply a cutoff from one
#' algorithm to a different algorithm or directly to the mixed EF prediction.
#' @author Frank Breiner \email{frank.breiner@unil.ch},
#' with contributions from Antoine Adde \email{antoine.adde@unil.ch}.
#' @references Hirzel, Alexandre H., et al. Evaluating the ability of habitat suitability models to predict species presences. \emph{Ecological modelling}, \bold{199.2} (2006): 142-152.
#'
#' Engler, Robin, Antoine Guisan, and Luca Rechsteiner. An improved approach for predicting the distribution of rare and endangered species from occurrence and pseudo-absence data. \emph{Journal of applied ecology}, \bold{41.2} (2004): 263-274.
#'
#' Fielding, Alan H., and John F. Bell. A review of methods for the assessment of prediction errors in conservation presence/absence models. \emph{Environmental conservation}, \bold{24.1} (1997): 38-49.
#' @seealso \code{\link{esm_modeling}},
#' \code{\link{esm_ensemble_modeling}},
#' \code{\link{esm_ensemble_evaluation}},
#' \code{\link{esm_ensemble_projection}},
#' \code{\link{boyce}}, \code{\link{mpa}}
#' @export ecospat.ESM.threshold
ecospat.ESM.threshold <- function(ESM.EnsembleModeling.output, PEplot=FALSE){
  fit <- ESM.EnsembleModeling.output$ESM.fit
  Full.models <- grep("Full", colnames(fit), value = TRUE)
  response <- fit$resp.var
  if (is.null(response)) stop("ESM.fit must contain the named resp.var response column")
  valid.response <- is.numeric(response) && all(is.finite(response) & response %in% c(0, 1))
  EVAL <- NULL
  for (i in Full.models) {
    prediction <- fit[[i]] / 1000
    # Keep the historical accuracy fields and their order even when undefined.
    EVAL1 <- data.frame(model = i, sensitivity = NA_real_, specificity = NA_real_,
      Kappa = NA_real_, AUC = NA_real_, sensitivity.sd = NA_real_,
      specificity.sd = NA_real_, Kappa.sd = NA_real_, AUC.sd = NA_real_)
    TSS.th <- NA_real_
    if (valid.response && all(is.finite(prediction)) && length(unique(response)) == 2L) {
      DATA <- data.frame(id = seq_along(response), resp.var = response, prediction = prediction)
      TSS.th <- as.vector(PresenceAbsence::optimal.thresholds(DATA,
        opt.methods = "MaxSens+Spec")[-1], mode = "numeric")
      EVAL1 <- PresenceAbsence::presence.absence.accuracy(DATA, threshold = TSS.th)
      # Compute AUC from the original predictions; the rank-based SE is unchanged.
      EVAL1$AUC <- if (length(unique(prediction)) == 1L) 0.5 else
        .ecospat.evaluationScores(cbind(resp = response, prediction = prediction), "auc")[1, "AUC"]
      EVAL1 <- EVAL1[c(1, 4:7, 9:12)]
    } else warning(i, ": undefined accuracy scores and TSS threshold (incomplete inputs or missing response class)")
    EVAL1$SomersD <- EVAL1$AUC * 2 - 1
    EVAL1$Boyce <- NA_real_
    EVAL1$TSS <- EVAL1$sensitivity + EVAL1$specificity - 1
    EVAL1$TSS.th <- TSS.th
    EVAL1$Boyce.th.max <- EVAL1$Boyce.th.min <- EVAL1$MPA0.90 <- EVAL1$MPA0.95 <- EVAL1$MPA1.0 <- NA_real_

    presences <- if (valid.response) prediction[response == 1] else numeric()
    if (length(presences) && all(is.finite(presences))) {
      EVAL1$MPA1.0 <- ecospat.mpa(presences, perc = 1)
      EVAL1$MPA0.95 <- ecospat.mpa(presences, perc = .95)
      EVAL1$MPA0.90 <- ecospat.mpa(presences, perc = .9)
    } else warning(i, ": undefined MPA thresholds (incomplete presence inputs or no presences)")

    boyce <- NULL
    if (valid.response && length(presences) && all(is.finite(prediction))) {
      # Inspect the windows before invoking the helper's plotting branch.
      boyce <- ecospat.boyce(prediction, presences, PEplot = FALSE)
      if (length(boyce$cor) == 1L && is.finite(boyce$cor)) EVAL1$Boyce <- boyce$cor
    }
    if (!is.finite(EVAL1$Boyce)) warning(i, ": undefined Boyce score")
    if (!is.null(boyce)) {
      f <- boyce$F.ratio
      hs <- boyce$HS
      pos.F <- which(is.finite(f) & f > 1)
      neg.F <- which(is.finite(f) & f <= 1)
      if (length(f) == length(hs) && length(pos.F) && length(neg.F)) {
        if (max(neg.F) < min(pos.F)) {
          bracket.min <- bracket.max <- c(max(neg.F), min(pos.F))
        } else {
          bracket.min <- c(min(pos.F) - 1L, min(pos.F))
          bracket.max <- c(max(neg.F), max(neg.F) + 1L)
        }
        for (field in c("min", "max")) {
          bracket <- if (field == "min") bracket.min else bracket.max
          if (all(bracket >= 1L & bracket <= length(hs)) && diff(bracket) == 1L &&
              all(is.finite(hs[bracket])) && all(is.finite(f[bracket])) &&
              f[bracket[1]] <= 1 && f[bracket[2]] > 1) {
            EVAL1[[paste0("Boyce.th.", field)]] <- mean(hs[bracket])
          }
        }
      }
    }
    undefined <- c("Boyce.th.min", "Boyce.th.max")[!is.finite(unlist(EVAL1[c("Boyce.th.min", "Boyce.th.max")]))]
    if (length(undefined)) warning(i, ": undefined ", paste(undefined, collapse = ", "), " (missing finite crossing bracket)")
    if (PEplot) {
      if (!is.null(boyce) && length(boyce$F.ratio) >= 2L &&
          length(boyce$F.ratio) == length(boyce$HS) &&
          all(is.finite(c(boyce$F.ratio, boyce$HS)))) {
        ecospat.boyce(prediction, presences, PEplot = TRUE)
      } else warning(i, ": Boyce plot unavailable (insufficient finite windows)")
    }
    EVAL1$model <- i
    EVAL <- rbind(EVAL, EVAL1)
  }
  EVAL
}
