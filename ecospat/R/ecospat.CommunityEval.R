#' @name community_eval
#' @usage community_eval(eval, pred, proba, ntir, verbose = FALSE)
#'
#' ecospat.CommunityEval(eval, pred, proba, ntir, verbose = FALSE)
#' @title Community Evaluation
#' @description Calculate several indices of accuracy of community predictions.
#' @param eval A matrix of observed presence-absence (ideally independent from the dataset used to fit species distribution models) of the species with n rows for the sites and s columns for the species.
#' @param pred A matrix of predictions for the s species in the n sites. Should have the same dimension as eval.
#' @param proba Logical variable indicating whether the prediction matrix contains presences-absences (FALSE) or probabilities (TRUE).
#' @param ntir Number of trials of presence-absence predictions if pred is a probability matrix.
#' @param verbose Boolean indicating whether to print progress output during calculation. Default is FALSE.
#' @details This function calculates several indices of accuracy of community predictions based on stacked predictions of species ditribution models. In case proba is set to FALSE the function returns one value per index and per site. In case proba is set to TRUE the function generates presences-absences based on the predicted probabilities and returns one value per index, per site and per trial.
#' @returns A list of evaluation metrics calculated for each site (+ each trial if proba is set to TRUE):
#'
#'   deviance.rich.pred: the deviation of the predicted species richness to the observed
#'
#'   overprediction: the proportion of species predicted as present but not observed among the species predicted as present
#'
#'   underprediction: the proportion of species predicted as absent but observed among the species observed as present
#'
#'   prediction.success: the proportion of species correctly predicted as present or absent
#'
#'   sensitivity: the proportion of species correctly predicted as present among the species observed as present
#'
#'   specificity : the proportion of species correctly predicted as absent among the species observed as absent
#'
#'   kappa: the proportion of specific agreement
#'
#'   TSS: sensitivity+specificity-1
#'
#'   similarity: the similarity of community composition between the observation and the prediction. The calculation is based on the Sorenses index.
#'
#'   Jaccard: this index is a widely used metric of community similarity.
#' @references Pottier, J., A. Dubuis, L. Pellissier, L. Maiorano, L. Rossier, C.F. Randin, P. Vittoz and A. Guisan. 2013. The accuracy of plant assemblage prediction from species distribution models varies along environmental gradients. \emph{Global Ecology and Biogeography}, \bold{22}, 52-63.
#' @author Julien Pottier \email{julien.pottier@clermont.inra.fr}
#'
#' with contribution of Daniel Scherrer \email{daniel.scherrer@unil.ch}, Anne Dubuis \email{anne.dubuis@gmail.com}
#' and Manuela D'Amen \email{manuela.damen@unil.ch}
#' @examples \donttest{
#'
#' data(ecospat_test_data)
#' eval <- ecospat_test_data[c(53,62,58,70,61,66,65,71,69,43,63,56,68,57,55,60,54,67,59,64)]
#' pred <- ecospat_test_data[c(73:92)]
#'
#' community_eval (eval, pred, proba=TRUE, ntir=10)
#' }
#' @export ecospat.CommunityEval
ecospat.CommunityEval <- function(eval, pred, proba, ntir, verbose = FALSE) {
  if (proba == FALSE) {
    ntir <- 1
    pred2 <- pred
  }
  
  Rdev <- over <- under <- succ <- sens <- spec <- kappa <- tss <- sim <- jac <- matrix(nrow = nrow(eval), 
    ncol = ntir, 
    dimnames = list(rownames(eval), c(1:ntir)))
  
  for (i in 1:ntir) {
    if (proba == TRUE) {
      pred2 <- matrix(nrow = nrow(pred), ncol = ncol(pred))
      for (k in 1:nrow(pred)) {
        pred2[k, ] <- rbinom(n = ncol(pred), size = 1, 
                             prob = as.numeric(pred[k, ]))
      }
    }
    errors <- 2 * pred2 + eval
          # if 0 true negative
          # if 1 false negative
          # if 2 false positive
          # if 3 true positive
    for (j in 1:nrow(errors)) {
      a <- length(which(errors[j, ] == 3))
      b <- length(which(errors[j, ] == 2))
      c <- length(which(errors[j, ] == 1))
      d <- length(which(errors[j, ] == 0))
      n <- ncol(errors)
      
      Rdev[j, i] <- sum(eval[j, ]) - sum(pred2[j, ])
      over[j, i] <- b/(b + d)
      under[j, i] <- c/(a + c)
      succ[j, i] <- (a + d)/n
      sens[j, i] <- a/(a + b)
      spec[j, i] <- d/(c + d)
      kappa[j, i] <- (((a+d)/n)-(((a+c)*(a+b)+(b+d)*(d+c))
                     /(n^2)))/(1-(((a+c)*(a+b)+(b+d)*(d+c))/(n^2)))  ## Kappa
      tss[j, i] <- sens[j, i] + spec[j, i] - 1
      sim[j, i] <- (2 * a)/(2 * a + b + c)
      jac[j, i] <- a/(a + b + c)
    }
    if(verbose) cat("trial", i, "on", ntir, "\n")
  }
  res <- list(Rdev, over, under, succ, sens, spec, kappa, tss, sim, jac)
  names(res) <- c("deviation.rich.pred", "overprediction", 
                  "underprediction", "prediction.success", 
                  "sensitivity", "specificity", "kappa", 
                  "TSS", "similarity", "Jaccard")
  return(res)
}









