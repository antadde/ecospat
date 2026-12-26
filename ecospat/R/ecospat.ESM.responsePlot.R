#' @name esm_response_plot
#' @usage esm_response_plot(
#'   ESM.EnsembleModeling.output,
#'   ESM.modeling.output,
#'   fixed.var.metric = "median"
#' )
#'
#' ecospat.ESM.responsePlot(
#'   ESM.EnsembleModeling.output,
#'   ESM.modeling.output,
#'   fixed.var.metric = "median"
#' )
#' @title Plot Fixed-Reference Responses for Ensembles of Small Models
#' @description Plots how predicted suitability varies along each environmental predictor,
#' holding the other predictors at fixed reference values (evaluation strips).
#' @param ESM.EnsembleModeling.output The corresponding ensemble result list returned by \code{\link[ecospat]{esm_ensemble_modeling}}, including named member and algorithm weights.
#' @param ESM.modeling.output A modeling result list returned by \code{\link[ecospat]{esm_modeling}}.
#' @param fixed.var.metric Summary function or function name, such as \code{"median"} (the default), \code{"mean"}, \code{"min"} or \code{"max"}. It must return one finite numeric reference value per predictor.
#' @details For each predictor, an environmental table of 1,000 rows varies that
#' predictor from its observed minimum to maximum and holds all other
#' predictors at the values determined by \code{fixed.var.metric}
#' (default: medians of the complete modeling data). Constant predictors
#' retain their constant value.
#'
#' Full-data bivariate models are projected on the table and combined using
#' the stored member and algorithm weights. Pairs not containing the focal
#' predictor contribute a constant component; they are not removed.
#' The resulting curves describe the response of the full ensemble to a
#' fixed-reference environmental gradient, not a partial-dependence curve
#' averaged across observed environments. Correlated predictors can make
#' the constructed combinations unrepresentative even within the observed
#' ranges. These curves should not be interpreted as causal effects.
#'
#' The function supports the four native algorithms and uses only those
#' selected by ensemble modeling. Positive-weight members must have usable
#' Full models and stored predictor-pair identities. Ineligible zero or
#' nonfinite member weights are not used. If a required model is unavailable,
#' the function reports an error.
#'
#' Member predictions use the rounded 0--1000 scale of the projection
#' workflow. Weighted ensemble predictions may be fractional. Curves use
#' fitted response probabilities, including degenerate GLM/GAM fits.
#' Divide prediction columns by 1,000 for the 0--1 scale.
#'
#' One panel is drawn per predictor with the same prediction-axis limits
#' across panels. A sole algorithm or mixed \code{EF} ensemble is shown in
#' red; for multiple algorithms, the individual curves are shown in
#' different colors, with a legend and a rug of observed predictor values.
#' Nonfinite predictions are excluded from plotting limits; an entirely
#' nonfinite result causes an error. Graphical parameters are restored on exit.
#' @returns A list named by predictor. Each element is a data frame with 1,000 rows:
#' the first column (\code{data.fixed[, i]}) contains the environmental
#' gradient; the remaining columns contain algorithm predictions and, for
#' mixed ensembles, \code{EF}, on the 0--1000 scale. Nonfinite values are
#' retained in the returned data. Response curves are drawn on the current
#' graphics device.
#' @section Files and side effects:
#'
#' Draws on the current graphics device without saving a figure or member
#' prediction files, including when the modeling object has an export directory.
#' @section Example workflow:
#'
#' After running the example in \code{\link{esm_modeling}}:
#' \preformatted{
#' curves <- esm_response_plot(ensemble, modeling,
#'   fixed.var.metric = "median")
#' head(curves[[1]])
#' }
#' The returned tables can also be used to construct custom response plots.
#' @author Frank Breiner \email{frank.breiner@unil.ch},
#' with contributions from Antoine Adde \email{antoine.adde@unil.ch}.
#' @references Elith, J., Ferrier, S., Huettmann, F. & Leathwick, J. R. (2005). The evaluation strip: A new and robust method for plotting predicted responses from species distribution models. \emph{Ecological Modelling}, \bold{186}, 280--289. \doi{10.1016/j.ecolmodel.2004.12.007}
#' @seealso \code{\link{esm_modeling}},
#' \code{\link{esm_ensemble_modeling}},
#' \code{\link{esm_var_contrib}},
#' \code{\link{esm_ensemble_projection}}
#' @export ecospat.ESM.responsePlot
ecospat.ESM.responsePlot <- function(ESM.EnsembleModeling.output,
                                     ESM.modeling.output,
                                     fixed.var.metric = 'median') {
  if (!is.list(ESM.modeling.output) || isS4(ESM.modeling.output) ||
      !identical(ESM.modeling.output$backend, "native") ||
      !is.list(ESM.EnsembleModeling.output) || isS4(ESM.EnsembleModeling.output))
    stop("ecospat.ESM.responsePlot requires native modeling and ensemble output lists; legacy S4/biomod2 response plots are no longer supported")
  native <- identical(ESM.modeling.output$backend, "native")
  data <- ESM.modeling.output$data$predictors
  weights <- ESM.EnsembleModeling.output$weights
  selected <- ESM.EnsembleModeling.output$weights.EF
  selected <- if (!is.null(selected)) selected[, 1] else ESM.EnsembleModeling.output$ESM.evaluations$technique
  models <- ESM.modeling.output$models
  if (is.null(selected)) selected <- models[vapply(models, function(a)
    any(startsWith(names(weights), paste0(a, ".ESM.BIOMOD."))), logical(1))]
  models <- models[models %in% selected]
  if (!length(models)) stop("No selected ensemble algorithms found")
  if (!ncol(data) || !all(vapply(data, is.numeric, logical(1))) || any(!is.finite(as.matrix(data)))) {
    stop("Response curves require complete, finite numeric predictors")
  }
  reference <- apply(data, 2, fixed.var.metric)
  if (!is.numeric(reference) || length(reference) != ncol(data) ||
      !is.null(dim(reference)) || any(!is.finite(reference))) {
    stop("fixed.var.metric must return one finite numeric reference value per predictor")
  }
  min.data <- apply(data, 2, min)
  max.data <- apply(data, 2, max)
  data.fixed.all <- as.data.frame(t(reference))
  data.fixed.all <- data.fixed.all[rep(1, each = 1000), , drop = FALSE]
  var.names <- colnames(data)
  projection.models <- ESM.modeling.output
  eligible <- list()
  if (native) {
    pair.ids <- colnames(ESM.modeling.output$pairs)
  }
  if (anyDuplicated(pair.ids)) stop("Duplicate response-curve predictor-pair identities")
  for (algorithm in models) {
    keys <- paste0(algorithm, ".ESM.BIOMOD.", pair.ids)
    supplied <- names(weights)[startsWith(names(weights), paste0(algorithm, ".ESM.BIOMOD.")) & is.finite(weights) & weights > 0]
    unknown <- setdiff(supplied, keys)
    if (length(unknown)) stop(algorithm, " pair ", sub(paste0(algorithm, ".ESM.BIOMOD."), "", unknown[1], fixed = TRUE),
                              ": no stored predictor-pair mapping")
    w <- weights[match(keys, names(weights))]
    eligible[[algorithm]] <- pair.ids[is.finite(w) & w > 0]
    if (!length(eligible[[algorithm]])) stop("No eligible bivariate members for ", algorithm)
    for (pair in eligible[[algorithm]]) {
      if (native) {
        key <- if (length(ESM.modeling.output$models) == 1L) pair else paste(algorithm, pair, sep = ".")
        fit <- ESM.modeling.output$mymodels[[key]][["Full"]]
        expected <- c(GLM = "glm", GAM = "gam", RF = "randomForest", GBM = "gbm")[[algorithm]]
        if (!inherits(fit, expected)) stop(algorithm, " pair ", pair, ": missing or invalid Full-data model")
      }
    }
  }
  projection.models$wd <- NULL
  proj.fixed.list <- setNames(vector("list", ncol(data)), var.names)
  for (i in seq_len(ncol(data))) {
    data.fixed <- data.fixed.all
    data.fixed[, i] <- seq(min.data[i], max.data[i], (max.data[i] - min.data[i]) / 999)
    if (native) {
      files <- character()
      members <- list()
      for (algorithm in models) for (pair in eligible[[algorithm]]) {
        member <- projection.models
        member$pairs <- member$pairs[, pair, drop = FALSE]
        projected <- tryCatch(ecospat.ESM.Projection(member, data.fixed,
          name.env = paste0("data.fixed.", i), models = algorithm),
          error = function(e) stop(algorithm, " pair ", pair, ": Full-data response prediction failed: ", conditionMessage(e)))
        files <- c(files, projected$pred.biva)
        members <- c(members, projected$member.predictions)
      }
      proj.fixed <- projected
      proj.fixed$models <- models
      proj.fixed$pred.biva <- files
      proj.fixed$member.predictions <- members
    }
    curves <- ecospat.ESM.EnsembleProjection(proj.fixed, ESM.EnsembleModeling.output, chosen.models = models)
    if (is.null(curves) || !all(models %in% names(curves)) ||
        (length(models) > 1L && !"EF" %in% names(curves))) stop("Incomplete response-curve ensemble predictions")
    proj.fixed.list[[i]] <- cbind(data.fixed[, i], curves)
    rownames(proj.fixed.list[[i]]) <- NULL
  }
  values <- unlist(lapply(proj.fixed.list, function(x) as.matrix(x[, -1, drop = FALSE])), use.names = FALSE)
  if (!any(is.finite(values))) stop("No finite response-curve predictions available for plotting")
  limits <- range(values[is.finite(values)])

  old.par <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old.par), add = TRUE)
  
  xs <- floor(sqrt(length(var.names)))
  ys <- ceiling(length(var.names) / xs)
  graphics::par(mfrow = c(xs, ys))
  
  ColModels <- c("#222E50","#007991","#439A86","#BCD8C1",
                 "#E9D985","#FF6978","#6D435A","#352D39",
                 "#6E8894","#FA7921","#FE9920")
  
  for (i in 1:ncol(data)) {
    
    if (length(models) == 1) {
      
      plot(proj.fixed.list[[i]][, 2] ~ proj.fixed.list[[i]][, 1],
           xlab = "", main = names(proj.fixed.list)[i],
           ylab = "predicted value",
           ylim = limits,
           type = "n", las = TRUE)
      
      points(proj.fixed.list[[i]][, 2] ~ proj.fixed.list[[i]][, 1],
             col = "red", lwd = 2, type = "l")
      
    } else {
      
      plot(proj.fixed.list[[i]]$EF ~ proj.fixed.list[[i]][, 1],
           xlab = "", main = names(proj.fixed.list)[i],
           ylab = "predicted value",
           ylim = limits,
           type = "n", las = TRUE)
      
      legend("topleft", legend = c("ensemble", models),
             fill = c("red", ColModels[1:length(models)]),
             box.lty = 0)
      
      points(proj.fixed.list[[i]]$EF ~ proj.fixed.list[[i]][, 1],
             col = "red", lwd = 2, type = "l")
      
      for (mod.i in models) {
        points(proj.fixed.list[[i]][, mod.i] ~ proj.fixed.list[[i]][, 1],
               col = ColModels[which(models == mod.i)],
               lwd = 2, type = "l")
      }
      
      rug(data[, i], col = "black")
    }
  }
  
  return(proj.fixed.list = proj.fixed.list)
}
