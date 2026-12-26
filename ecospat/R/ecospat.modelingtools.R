#' @name maxent_var_importance
#' @usage maxent_var_importance(model, dfvar, nperm)
#'
#' ecospat.maxentvarimport(model, dfvar, nperm)
#' @title Maxent Variable Importance
#' @description Estimate Maxent variable importance by permuting each predictor independently and comparing the resulting predictions with the original predictions.
#' @param model The name of the maxent model.
#' @param dfvar A dataframe object with the environmental variables.
#' @param nperm The number of permutations for each predictor.
#' @details The calculation is made as biomod2 "variables_importance" function. It's more or less base on the same principle than randomForest variables importance algorithm. The principle is to shuffle a single variable of the given data. Make model prediction with this 'shuffled' data.set. Then we compute a simple correlation (Pearson's by default) between references predictions and the 'shuffled' one. The return score is 1-cor(pred_ref,pred_shuffled). The highest the value, the more influence the variable has on the model. A value of this 0 assumes no influence of that variable on the model. Note that this technique does not account for interactions between the variables.
#' @returns A named numeric vector with one score per predictor, the mean of the permutation scores rounded to three decimal places.
#' @author Blaise Petitpierre \email{bpetitpierre@gmail.com}
#' @examples \donttest{
#' library(dismo)
#' data('ecospat_test_data')
#'
#' # data for Soldanella alpina
#' data.Solalp<- ecospat_test_data[c("Soldanella_alpina","ddeg","mind","srad","slp","topo")]
#'
#' # path to maxent.jar file
#' path<- paste0(system.file(package="dismo"), "/java/maxent.jar")
#'
#' if (file.exists(path) & require(rJava)) {
#'   me <- maxent(data.Solalp[,-1],data.Solalp[,1])
#'   maxent_var_importance (model=me, dfvar=data.Solalp[,-1], nperm=5)
#'   }
#' }
#' @export ecospat.maxentvarimport
ecospat.maxentvarimport <- function(model, dfvar, nperm) {
  ref <- dismo::predict(model, dfvar)
  VarImp <- vector()
  for (i in 1:ncol(dfvar)) {
    print(names(dfvar)[i])
    refi <- vector()
    for (j in 1:nperm) {
      cali <- dfvar
      cali[, i] <- cali[sample(1:nrow(cali), nrow(cali)), i]
      refi <- c(refi, 1 - cor(ref, dismo::predict(model, cali)))
    }
    VarImp <- c(VarImp, round(mean(refi), 3))
  }
  names(VarImp) <- names(dfvar)
  return(VarImp)
}

##

#' @name epred
#' @usage epred(x, w = rep(1, ncol(x)), th = 0)
#'
#' ecospat.Epred(x, w = rep(1, ncol(x)), th = 0)
#' @title Prediction Mean
#' @description Calculate the mean (or weighted mean) of several predictions.
#' @param x A numeric matrix or data frame of SDM predictions, with models in columns.
#' @param w Weights supplied by the caller, one per prediction column. The default assigns equal weights.
#' @param th Threshold for binarization; zero disables binarization.
#' @details Combines the prediction columns supplied by the caller using the supplied weights.
#' Model selection and weight estimation are performed by the caller; the function
#' does not rank models or select a fixed number of them.
#'
#' With nonzero \code{th}, predictions below the threshold are set to zero and
#' predictions at or above it are set to one before aggregation. With \code{th = 0},
#' predictions are averaged without binarization. Missing values (\code{NA} or
#' \code{NaN}) are preserved by the binary transformation and are not omitted
#' when calculating the weighted mean.
#' @returns Returns the input-model columns followed by the ensemble column \code{E}.
#' With nonzero \code{th}, binary prediction columns and their weighted mean are
#' multiplied by 1,000 and rounded; the result is a matrix. With \code{th = 0},
#' the original prediction columns are preserved and only the weighted mean is
#' rounded. Matrix input then returns a matrix, while data-frame input returns
#' a data frame.
#' @author Blaise Petitpierre \email{bpetitpierre@gmail.com},
#' with contributions from Antoine Adde \email{antoine.adde@unil.ch}.
#' @references Boyce, M.S.,  P.R. Vernier, S.E. Nielsen and  F.K.A. Schmiegelow. 2002. Evaluating resource selection functions. \emph{Ecol. Model.}, \bold{157}, 281-300.
#'
#' Marmion, M., M. Parviainen, M. Luoto, R.K. Heikkinen andW.  Thuiller. 2009. Evaluation of consensus methods in predictive species distribution modelling.  \emph{Diversity and Distributions}, \bold{15}, 59-69.
#' @examples x <- ecospat_test_data[c(92,96)]
#' mean <- epred (x, w=rep(1,ncol(x)), th=0.5)
#' @export ecospat.Epred
ecospat.Epred <- function(x, w = rep(1, ncol(x)), th = 0) {

  wmean <- function(x, w) {
    a <- vector()
    for (i in 1:length(w)) {
      a <- c(a, x[i] * w[i])
    }
    return(sum(a)/sum(w))
  }

  Ebin <- function(vect2bin) {
    th <- vect2bin[1]
    vec <- vect2bin[-1]
    # Preserve the legacy numeric transformation, including NA/NaN and names.
    vec <- data.matrix(as.data.frame(vec))
    colnames(vec) <- "data"
    below <- vec < th
    vec[below] <- 0
    vec[!below] <- 1
    return(unlist(as.data.frame(vec)))
  }

  if (th != 0) {
    xi <- rbind(th, x)
    xi <- apply(xi, 2, Ebin)
    Ex <- apply(xi, 1, wmean, w)
    Ex <- round(cbind(xi, Ex) * 1000)
  } else {
    Ex <- round(apply(x, 1, wmean, w))
    Ex <- cbind(x, Ex)
  }
  colnames(Ex) <- c(colnames(x), "E")
  return(Ex)
}

dsg <- function(data.coor, mindist) {
  xy <- cbind(data.coor, 1:nrow(data.coor))
  sample.out <- sample(1:nrow(data.coor), nrow(data.coor))
  z <- xy[sample.out, ]
  i <- 1
  repeat {
    keep <- z[i, ]
    zx <- which(z[, 1] > (z[i, 1] - mindist) & z[, 1] < (z[i, 1] + mindist))
    zy <- which(z[, 2] > (z[i, 2] - mindist) & z[, 2] < (z[i, 2] + mindist))
    out <- zy[na.exclude(match(zx, zy))]
    if (length(out) > 1) {
      z <- rbind(keep, z[-out, ])
    }
    # print(i)
    i <- i + 1
    if (i >= nrow(z)) {
      break
    }
  }
  return(z[, 3])
}

specificity <- function(pred, obs) {
  return(length(which((obs + pred) == 0))/(length(which((obs + pred) == 0)) + length(which((pred - obs) == 1))))
}

sensitivity <- function(pred, obs) {
  return(length(which((obs + pred) == 2))/(length(which((obs + pred) == 2)) + length(which((obs - pred) == 1))))
}



#' @name caleval
#' @usage caleval(
#'   data,
#'   xy,
#'   row.num = 1:nrow(data),
#'   nrep = 1,
#'   ratio = 0.7,
#'   disaggregate = 0,
#'   pseudoabs = 0,
#'   npres = 0,
#'   replace = FALSE
#' )
#'
#' ecospat.caleval(
#'   data,
#'   xy,
#'   row.num = 1:nrow(data),
#'   nrep = 1,
#'   ratio = 0.7,
#'   disaggregate = 0,
#'   pseudoabs = 0,
#'   npres = 0,
#'   replace = FALSE
#' )
#' @title Calibration And Evaluation Dataset
#' @description Generate an evaluation and calibration dataset with a desired ratio of disaggregation.
#' @param data A vector with presence-absence (0-1) data for one species.
#' @param xy The x and y coordinates of the projection dataset.
#' @param row.num Row original number
#' @param nrep Number of repetitions
#' @param ratio Ratio of disaggregation
#' @param disaggregate Minimum distance of disaggregation (has to be in the same scale as xy)
#' @param pseudoabs Number of pseudoabsences
#' @param npres To select a smaller number of presences from the dataset to be subsetted. The maximum number is the total number of presences
#' @param replace F to replace de pseudoabsences
#' @details This functions generates two list, one with the calibration or training dataset and other list with the evaluation or testing dataset disaggregated with a minimum distance.
#' @returns list("eval"=eval,"cal"=cal))
#' @author Blaise Petitpierre \email{bpetitpierre@gmail.com}
#' @examples data <- ecospat_test_data
#' caleval <- caleval (data = ecospat_test_data[53], xy = data[2:3], row.num = 1:nrow(data),
#' nrep = 2, ratio = 0.7, disaggregate = 0.2, pseudoabs = 100, npres = 10, replace = FALSE)
#' caleval
#' @export ecospat.caleval
ecospat.caleval <- function(data, xy, row.num = 1:nrow(data), nrep = 1, ratio = 0.7, disaggregate = 0, pseudoabs = 0,
  npres = 0, replace = FALSE) {
  SampleMat2 <- function(ref, ratio) {
    ntot <- length(ref)
    npres <- sum(ref)
    ncal <- ceiling(ntot * ratio)
    pres <- sample(which(ref == 1), ceiling(npres * ratio))
    absc <- sample(which(ref == 0), ncal - length(pres))
    samprows <- list(calibration = c(pres, absc), evaluation = (1:ntot)[-c(pres, absc)])
    return(samprows)
  }

  pres <- row.num[sample(which(data == 1))]
  abs <- row.num[sample(which(data == 0))]

  presi <- 1:length(pres)
  pres.iter <- c()
  absi <- 1:length(abs)
  abs.iter <- c()
  for (i in 1:nrep) {
    if (disaggregate != 0) {
      pres <- row.num[sample(which(data == 1))]
      pres <- pres[dsg(xy, disaggregate)]
    }
    if (npres != 0 & npres < length(pres)) {
      if (length(presi) < npres) {
        a <- c(presi, sample((1:length(pres))[-presi], npres - length(presi)))
        pres.iter <- cbind(pres.iter, a)
        presi <- c(1:length(pres))[-a]
      } else {
        a <- sample(presi, npres)
        pres.iter <- cbind(pres.iter, a)
        presi <- presi[-a]
      }
    } else {
      pres.iter <- cbind(pres.iter, 1:length(pres))
    }

    if (pseudoabs != 0 & pseudoabs < length(abs)) {
      if (length(absi) < pseudoabs) {
        a <- c(absi, sample((1:length(abs))[-absi], pseudoabs - length(absi)))
        abs.iter <- cbind(abs.iter, a)
        absi <- c(1:length(abs))[-a]
      } else {
        a <- sample(absi, pseudoabs)
        abs.iter <- cbind(abs.iter, a)
        absi <- absi[-a]
      }
    } else {
      abs.iter <- cbind(abs.iter, 1:length(abs))
    }

    y <- rbind(cbind(rep(1, nrow(pres.iter)), pres[pres.iter[, i]]), cbind(rep(0, nrow(abs.iter)), abs[abs.iter[,
      i]]))

    cal.eval <- SampleMat2(y[, 1], ratio)
    yeval <- y[cal.eval$eval, 2]
    ycal <- y[cal.eval$cal, 2]
    if (i == 1) {
      eval <- data.frame(yeval)
      cal <- data.frame(ycal)
    }
    if (i != 1) {
      if (length(yeval) > nrow(eval)) {
        eval <- rbind(eval, matrix(nrow = length(yeval) - nrow(eval), ncol = ncol(eval), dimnames = list(c(),
          rep("yeval", ncol(eval)))))
      }
      if (length(yeval) < nrow(eval)) {
        yeval <- c(yeval, rep(NA, nrow(eval) - length(yeval)))
      }
      if (length(ycal) > nrow(cal)) {
        cal <- rbind(cal, matrix(nrow = length(ycal) - nrow(cal), ncol = ncol(cal), dimnames = list(c(),
          rep("ycal", ncol(cal)))))
      }
      if (length(ycal) < nrow(cal)) {
        ycal <- c(ycal, rep(NA, nrow(cal) - length(ycal)))
      }
      eval <- cbind(eval, yeval)
      cal <- cbind(cal, ycal)
    }
  }
  return(list(eval = eval, cal = cal))
}



#' @name npred
#' @usage npred(x, th)
#'
#' ecospat.npred(x, th)
#' @title Number Of Predictors
#' @description Calculate the maximum number of predictors to include in the model with a desired correlation between predictors.
#' @param x Correlation matrix of the predictors.
#' @param th Desired threshold of correlation between predictors.
#' @returns Returns the number of predictors to use.
#' @author Blaise Petitpierre \email{bpetitpierre@gmail.com}
#' @examples colvar <- ecospat_test_data[c(4:8)]
#' x <- cor(colvar, method="pearson")
#' npred (x, th=0.75)
#' @export ecospat.npred
ecospat.npred <- function(x, th) {
  x[abs(x) > th] <- NA
  count <- function(x) {
    length(which(is.na(x)))
  }
  xi <- x
  diag(xi) <- 1

  while (length(which(is.na(xi)) > 0)) {
    narank <- order(apply(xi, 1, count), decreasing = TRUE)[1]
    xi <- xi[-narank, ]
    xi <- xi[, -narank]
  }
  return(dim(xi)[1])
}
