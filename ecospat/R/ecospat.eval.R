################ MEVA.TABLE: Function originally from A. Guisan (Unil-ECOSPAT, Switzerland)
################ Modified from L. Maiorano, O. Broennimann and F. Collart (Unil-ECOSPAT, Switzerland)
#' @name meva_table
#' @usage meva_table(Pred, Sp.occ, th)
#'
#' ecospat.meva.table(Pred, Sp.occ, th)
#' @title Model Evaluation For A Given Threshold Value
#' @description Calculates values of a series of different evaluations metrics for a model and for a given threshold value
#' @param Pred A vector of predicted probabilities
#' @param Sp.occ A vector of binary observations of the species occurrence
#' @param th Threshold used to cut the probability to binary values
#' @returns A contingency table of observations and predicted probabilities of presence values, and a list of evaluation metrics for the selected threshold.
#' @author Antoine Guisan \email{antoine.guisan@unil.ch} with contributions of Luigi Maiorano \email{luigi.maiorano@gmail.com}
#' @references Pearce, J. and S. Ferrier. 2000. Evaluating the predictive performance of habitat models developed using logistic regression. \emph{Ecol. Model.}, \bold{133}, 225-245.
#' Wunderlich, R.F. et al. 2019. Two alternative evaluation metrics to replace the true skill statistic in the assessment of species distribution models. \emph{Nature Conservation}, \bold{35}, 97-116. \doi{10.3897/natureconservation.35.33918}
#' @seealso \code{\link[ecospat]{max_kappa}}, \code{\link[ecospat]{max_tss}}, \code{\link[ecospat]{plot_tss}}, \code{\link[ecospat]{cohen_kappa}}, \code{\link[ecospat]{plot_kappa}}
#' @examples Pred <- ecospat_test_data$glm_Agrostis_capillaris
#' Sp.occ <- ecospat_test_data$Agrostis_capillaris
#'
#' meva <- meva_table (Pred, Sp.occ, 0.39)
#' @keywords file
#' @export ecospat.meva.table
ecospat.meva.table <- function(Pred, Sp.occ, th) # Pred: vector of predicted probabilities Sp.occ: vector of binary observations
# th: threshold used to cut the probability to binary values
{
  # eva <- list()
  tab <- table(Pred >= th, Sp.occ, dnn = list("Predicted values", "Observed values"))
  a <- tab[4]
  b <- tab[2]
  c <- tab[3]
  d <- tab[1]
  N <- a + b + c + d
  prev <- (a + c)/N
  ccr <- (a + d)/N
  mcr <- (b + c)/N
  se <- a/(a + c)
  sp <- d/(b + d)
  fpr <- b/(b + d)
  fnr <- c/(a + c)
  ppp <- a/(a + b)
  npp <- d/(c + d)
  or <- (a * d)/(c * b)
  kappa <- ecospat.cohen.kappa(tab)$kap
  nmi <- (-(a * log(a)) - (b * log(b)) - (c * log(c)) - (d * log(d)) + ((a + b) *
    log(a + b)) + ((c + d) * log(c + d)))/((N * log(N)) - ((a + c) * log(a +
    c)) - ((b + d) * log(b + d)))
  tss <- se + sp - 1
  orss <- (a*d - b*c)/(a*d + b*c)
  sed <- ( log(fpr) - log(se) -  log(1-fpr) + log(1-se) ) /( log(fpr) + log(se) +  log(1-fpr) + log(1-se))
  
  mtrcNAME <- c("Prevalence", "Correct classification rate", "Mis-classification rate",
    "Sensitivity", "Specificity", "False positive rate", "False negative rate",
    "Positive predictive power", "Negative predictive power", "Odds Ratio", "Kappa", "Normalized mutual information",
    "True skill statistic","Odds Ratio Skill Score","Symmetric Extremal Dependence Index")
  mtrcVALUE <- c(round(prev, digits = 4), round(ccr, digits = 4), round(mcr, digits = 4),
    round(se, digits = 4), round(sp, digits = 4), round(fpr, digits = 4), round(fnr,
      digits = 4), round(ppp, digits = 4), round(npp, digits = 4), round(or,
      digits = 4), round(kappa, digits = 4), round(nmi, digits = 4), round(tss,
      digits = 4),round(orss, digits = 4),round(sed, digits = 4))
  mtrcMATR <- cbind.data.frame(Metric=mtrcNAME, Value =mtrcVALUE)
  return(list(CONTINGENCY_TABLE = tab, EVALUATION_METRICS = mtrcMATR))
}


############### MAX-KAPPA ## Function originally from A. Guisan (Unil-ECOSPAT, Switzerland)
############### Modified from L. Maiorano (Unil-ECOSPAT, Switzerland) and Olivier Broennimann
#' @name max_kappa
#' @usage max_kappa(Pred, Sp.occ)
#'
#' ecospat.max.kappa(Pred, Sp.occ)
#' @title Maximum Kappa
#' @description Calculates values for Cohen's Kappa along different thresholds, considering this time 0.01 increments (i.e. 99 thresholds).
#' @param Pred A vector of predicted probabilities
#' @param Sp.occ A vector of binary observations of the species occurrence
#' @returns Return values for Cohen's Kappa for 99 thresholds at 0.01 increments.
#' @author Antoine Guisan \email{antoine.guisan@unil.ch} with contributions of Luigi Maiorano \email{luigi.maiorano@gmail.com} and Valeria Di Cola \email{valeria.dicola@unil.ch}.
#' @references Liu, C., P.M. Berry, T.P. Dawson, and R.G. Pearson. 2005. Selecting thresholds of occurrence in the prediction of species distributions. \emph{Ecography}, \bold{28}, 385-393.
#' @seealso \code{\link[ecospat]{meva_table}}, \code{\link[ecospat]{max_tss}}, \code{\link[ecospat]{plot_tss}}, \code{\link[ecospat]{cohen_kappa}}, \code{\link[ecospat]{plot_kappa}}
#' @examples \donttest{
#' Pred <- ecospat_test_data$glm_Agrostis_capillaris
#' Sp.occ <- ecospat_test_data$Agrostis_capillaris
#' kappa100 <- max_kappa(Pred, Sp.occ)
#'    }
#' @export ecospat.max.kappa
ecospat.max.kappa <- function(Pred, Sp.occ) # Pred: vector of predicted probabilities Sp.occ: vector of binary observations
{
  FUN<-function(thresh){
    xtab<-table(Pred >= thresh, Sp.occ)
    return(ecospat.cohen.kappa(xtab)$kap )
  }
  
  threshold<-(1:100)/100
  k<-sapply(threshold,FUN)
  table<-data.frame(cbind(threshold,k))
  
  max.Kappa <- max(table$k,na.rm = TRUE)
  max.threshold <- table$threshold[which.max(table$k)][1]
  return(list(table=table,max.Kappa=max.Kappa,max.threshold=max.threshold))
}


############### MAX-TSS ## Function originally from L. Maiorano (Unil-ECOSPAT, Switzerland)
############### modyfying MAX-KAPPA from A. Guisan (Unil-ECOSPAT, Switzerland), modified by Olivier Broennimann and Flavien Collart
#' @name max_tss
#' @usage max_tss(Pred, Sp.occ)
#'
#' ecospat.max.tss(Pred, Sp.occ)
#' @title Maximum TSS
#' @description Calculates values for True skill statistic (TSS) along different thresholds, considering this time 0.01 increments (i.e. 99 thresholds).
#' @param Pred A vector of predicted probabilities
#' @param Sp.occ A vector of binary observations of the species occurrence
#' @returns Return values for TSS for 99 thresholds at 0.01 increments.
#' @author Luigi Maiorano \email{luigi.maiorano@gmail.com} with contributions of Antoine Guisan \email{antoine.guisan@unil.ch}
#' @references Liu, C., P.M. Berry, T.P. Dawson, and R.G. Pearson. 2005. Selecting thresholds of occurrence in the prediction of species distributions. \emph{Ecography}, \bold{28}, 385-393.
#' @seealso \code{\link[ecospat]{meva_table}}, \code{\link[ecospat]{max_kappa}}, \code{\link[ecospat]{plot_tss}}, \code{\link[ecospat]{cohen_kappa}}, \code{\link[ecospat]{plot_kappa}}
#' @examples data(ecospat_test_data)
#' Pred <- ecospat_test_data$glm_Agrostis_capillaris
#' Sp.occ <- ecospat_test_data$Agrostis_capillaris
#' TSS100 <- max_tss(Pred, Sp.occ)
#' @keywords file
#' @export ecospat.max.tss
ecospat.max.tss <- function(Pred, Sp.occ) # Pred: vector of predicted probabilities Sp.occ: vector of binary observations
{
  FUN<-function(thresh){
    xtab<-table(Pred >= thresh, Sp.occ)
    if(nrow(xtab)!=2){ ## if the model is bad the Pred values are not changing across the whole dataset
      return(0)
    }else{
      a <- xtab[4]
      b <- xtab[2]
      c <- xtab[3]
      d <- xtab[1]
      se <- a/(a + c)
      sp <- d/(b + d)
      return(se + sp - 1)
    }
  }
  threshold<-(1:100)/100
  tss<-sapply(threshold,FUN)
  table<-data.frame(cbind(threshold,tss))
  
  max.TSS <- max(table$tss,na.rm = TRUE)
  max.threshold <- table$threshold[which.max(table$tss)][1]
  return(list(table=table,max.TSS=max.TSS,max.threshold=max.threshold))
}

################## PLOT-K ## Function originally from L. Maiorano (Unil-ECOSPAT, Switzerland)
#' @name plot_kappa
#' @usage plot_kappa(Pred, Sp.occ)
#'
#' ecospat.plot.kappa(Pred, Sp.occ)
#' @title Plot Kappa
#' @description Plots the values for Cohen's Kappa along different thresholds.
#' @param Pred A vector of predicted probabilities
#' @param Sp.occ A vector of binary observations of the species occurrence
#' @returns A plot of the Cohen's Kappa values along different thresholds.
#' @author Luigi Maiorano \email{luigi.maiorano@gmail.com} with contributions of Valeria Di Cola \email{valeria.dicola@unil.ch}.
#' @references Liu, C., P.M. Berry, T.P. Dawson, and R.G. Pearson. 2005. Selecting thresholds of occurrence in the prediction of species distributions. \emph{Ecography}, \bold{28}, 385-393.
#'
#' Landis, J.R. and G.G. Koch. 1977. The measurement of observer agreement for categorical data. \emph{biometrics}, \bold{33},159-174.
#' @seealso \code{\link[ecospat]{meva_table}}, \code{\link[ecospat]{max_tss}}, \code{\link[ecospat]{plot_tss}}, \code{\link[ecospat]{cohen_kappa}}, \code{\link[ecospat]{max_kappa}}
#' @examples Pred <- ecospat_test_data$glm_Agrostis_capillaris
#' Sp.occ <- ecospat_test_data$Agrostis_capillaris
#' plot_kappa(Pred, Sp.occ)
#' @keywords file
#' @export ecospat.plot.kappa
ecospat.plot.kappa <- function(Pred, Sp.occ) # Pred: vector of predicted probabilities Sp.occ: vector of binary observations
{
  k <- 0.01
  i <- 1
  evak <- data.frame(k)
  while (k < 1) {
    a <- table(Pred >= k, Sp.occ)[4]
    b <- table(Pred >= k, Sp.occ)[2]
    c <- table(Pred >= k, Sp.occ)[3]
    d <- table(Pred >= k, Sp.occ)[1]
    N <- a + b + c + d
    tab <- table(Pred >= k, Sp.occ)
    evak[i, "THRESHOLD"] <- k
    evak[i, "k"] <- ecospat.cohen.kappa(tab)$kap
    # evak[i,'k'] <- ecospat.cohen.kappa(table(Pred >= k, Sp.occ))$kap
    k <- k + 0.01
    i <- i + 1
  }
  plot(evak$THRESHOLD, evak$k, type = "l", xlab = "THRESHOLD", ylab = "KAPPA")
}


################## PLOT-TSS ## Function originally from L. Maiorano (Unil-ECOSPAT, Switzerland)
#' @name plot_tss
#' @usage plot_tss(Pred, Sp.occ)
#'
#' ecospat.plot.tss(Pred, Sp.occ)
#' @title Plot True skill statistic (TSS)
#' @description Plots the values for True skill statistic (TSS) along different thresholds.
#' @param Pred A vector of predicted probabilities
#' @param Sp.occ A vector of binary observations of the species occurrence
#' @returns A plot of the TSS values along different thresholds.
#' @author Luigi Maiorano \email{luigi.maiorano@gmail.com}
#' @references Liu, C., P.M. Berry, T.P. Dawson, and R.G. Pearson. 2005. Selecting thresholds of occurrence in the prediction of species distributions. \emph{Ecography}, \bold{28}, 385-393.
#'
#' Liu, C., M. White and G. Newell. 2013. Selecting thresholds for the prediction of species occurrence with presence-only data. \emph{Journal of Biogeography}, \emph{40}, 778-789.
#' @seealso \code{\link[ecospat]{meva_table}}, \code{\link[ecospat]{max_tss}}, \code{\link[ecospat]{plot_kappa}}, \code{\link[ecospat]{cohen_kappa}}, \code{\link[ecospat]{max_kappa}}
#' @examples Pred <- ecospat_test_data$glm_Agrostis_capillaris
#' Sp.occ <- ecospat_test_data$Agrostis_capillaris
#' plot_tss(Pred, Sp.occ)
#' @keywords file
#' @export ecospat.plot.tss
ecospat.plot.tss <- function(Pred, Sp.occ) # Pred: vector of predicted probabilities Sp.occ: vector of binary observations
{
  tss <- 0.01
  i <- 1
  evatss <- data.frame(tss)
  while (tss < 1) {
    a <- table(Pred >= tss, Sp.occ)[4]
    b <- table(Pred >= tss, Sp.occ)[2]
    c <- table(Pred >= tss, Sp.occ)[3]
    d <- table(Pred >= tss, Sp.occ)[1]
    N <- a + b + c + d
    se <- a/(a + c)
    sp <- d/(b + d)
    evatss[i, "THRESHOLD"] <- tss
    evatss[i, "tss"] <- se + sp - 1
    tss <- tss + 0.01
    i <- i + 1
  }
  plot(evatss$THRESHOLD, evatss$tss, type = "l", xlab = "THRESHOLD", ylab = "TRUE SKILL STATISTIC")
}

############################################################################################################################


#' @name cohen_kappa
#' @usage cohen_kappa(xtab)
#'
#' ecospat.cohen.kappa(xtab)
#' @title Cohen's Kappa
#' @description Calculates Cohen's kappa and variance estimates, within a 95 percent confidence interval.
#' @param xtab A symmetric agreement table.
#' @details The argument xtab is a contingency table.
#' xtab <- table(Pred >= th, Sp.occ)
#' @returns A list with elements 'kap', 'vark', 'totn' and 'ci' is returned.
#' 'kap' is the cohen's kappa, 'vark' is the variance estimate within a 95 percent confidence interval, 'totn' is the number of plots and 'ci' is the confidence interval.
#' @author Christophe Randin \email{christophe.randin@wsl.ch} with contributions of Niklaus. E. Zimmermann \email{niklaus.zimmermann@wsl.ch} and Valeria Di Cola \email{valeria.dicola@unil.ch}
#' @references Bishop, Y.M.M., S.E. Fienberg and P.W. Holland. 1975. Discrete multivariate analysis: Theory and Practice. Cambridge, MA: MIT Press. pp. 395-397.
#'
#' Pearce, J. and S. Ferrier. 2000. Evaluating the predictive performance of habitat models developed using logistic regression. \emph{Ecol. Model.}, \bold{133}, 225-245.
#' @seealso \code{\link[ecospat]{meva_table}}, \code{\link[ecospat]{max_tss}}, \code{\link[ecospat]{plot_tss}}, \code{\link[ecospat]{plot_kappa}}, \code{\link[ecospat]{max_kappa}}
#' @examples Pred <- ecospat_test_data$glm_Agrostis_capillaris
#' Sp.occ <- ecospat_test_data$Agrostis_capillaris
#' th <- 0.39 # threshold
#' xtab <- table(Pred >= th, Sp.occ)
#'
#' cohen_kappa(xtab)
#' @export ecospat.cohen.kappa
ecospat.cohen.kappa <- function(xtab) {
  # computes Cohen's kappa and variance estimates, 95% CI from a symmetric
  # agreement table xtab return value is a list with elements kap and vark See
  # Bishop et al. Disc. Mult. Analysis pp. 395-397 1975

  # Originally coded by C. Randin, UNIL Adjusted by N.E.Zimmermann, WSL

  ci <- vector(length = 2)
  kap <- 0
  vark <- 0
  totn <- 0
  if (nrow(xtab) != ncol(xtab)) {
    # cat('\n freq. table not symmetric.\n')
    result = list(kap = kap, vark = vark, totn = totn)
    return(result)
  }
  # compute obs props:
  totn <- sum(xtab)
  # calc marginals, expected diag props.
  obs <- xtab/totn
  pi <- apply(xtab, 1, sum)/totn
  pj <- apply(xtab, 2, sum)/totn
  exp <- outer(pi, pj)
  theta.2 <- sum(diag(exp))
  theta.1 <- sum(diag(obs))
  kap <- (theta.1 - theta.2)/(1 - theta.2)
  theta.3 <- diag(obs) %*% (pi + pj)
  theta.4 <- sum(obs * outer(pi, pj, FUN = "+")^2)
  # cat('\n thetas 1,2,3,4 \n', theta.1, theta.2, theta.3, theta.4, '\n') calc
  # the var est
  vark <- (theta.1 * (1 - theta.1))/(1 - theta.2)^2
  vark <- vark + (2 * (1 - theta.1) * (2 * theta.1 * theta.2 - theta.3))/(1 - theta.2)^3
  vark <- vark + ((1 - theta.1)^2 * (theta.4 - 4 * theta.2^2))/(1 - theta.2)^4
  vark <- as.vector(vark/totn)
  ci[1] <- kap - 1.96 * sqrt(vark)
  ci[2] <- kap + 1.96 * sqrt(vark)
  result = list(kap = kap, vark = vark, totn = totn, ci = ci)
  return(result)
}
