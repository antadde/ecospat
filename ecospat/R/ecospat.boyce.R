#### Calculating Boyce index as in Hirzel et al. 2006
# fit: A vector or a SpatRaster containing the predicted suitability values 
# obs: A vector containing the predicted suitability values or xy-coordinates (if fit is a Raster-Layer) of the validation points (presence records)
# nclass : number of classes or vector with classes threshold. If nclass=0, Boyce index is calculated with a moving window (see next parameters)
# windows.w : width of the moving window (by default 1/10 of the suitability range)
# res : number of moving-window steps (100 steps give 101 windows by default)
# PEplot : if True, plot the predicted to expected ratio along the suitability class
# rm.duplicate : if TRUE, the correlation exclude successive duplicated values
# method : correlation method used to compute the boyce index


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
