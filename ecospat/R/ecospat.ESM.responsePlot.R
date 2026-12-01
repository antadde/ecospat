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
