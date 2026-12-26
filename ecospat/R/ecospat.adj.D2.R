#' @name adj_d2_glm
#' @usage adj_d2_glm(glm.obj)
#'
#' ecospat.adj.D2.glm(glm.obj)
#' @title Calculate An Adjusted D2
#' @description This function is used for calculating an adjusted D2 from a calibrated GLM object
#' @param glm.obj Any calibrated GLM object with a binomial error distribution
#' @details This function takes a calibrated GLM object with a binomial error distribution and returns an evaluation of the model fit.
#' The measure of the fit of the models is expressed as the percentage of explained deviance adjusted by the number of degrees
#' of freedom used (similar to the adjusted-R2 in the case of Least-Square regression; see Weisberg 1980) and is called the adjusted-D2
#'  (see guisan and Zimmermann 2000 for details on its calculation).
#' @returns Returns an adjusted D square value (proportion of deviance accounted for by the model).
#' @author Christophe Randin \email{christophe.randin@unibas.ch} and Antoine Guisan \email{antoine.guisan@unil.ch}
#' @references Weisberg, S. 1980. Applied linear regression. Wiley.
#'
#' Guisan, A., S.B. Weiss and A.D. Weiss. 1999. GLM versus CCA spatial modeling of plant species distribution. \emph{Plant Ecology}, \bold{143}, 107-122.
#'
#' Guisan, A. and N.E. Zimmermann. 2000. Predictive habitat distribution models in ecology. \emph{Ecol. Model.}, \bold{135}, 147-186.
#' @examples data(ecospat_test_data)
#' glm.obj<-glm(Achillea_millefolium~ddeg+mind+srad+slp+topo,
#' family = binomial, data=ecospat_test_data)
#'
#' adj_d2_glm(glm.obj)
#' @export ecospat.adj.D2.glm
ecospat.adj.D2.glm <- function(glm.obj)
############
## ADJ.D2 ##
############

# Function originally written by A. Guisan (UNIL-ECOSPAT,Switzerland) and modified by C. Randin
# (UNIL-ECOSPAT,Switzerland) S-Plus Function for calculating an adjusted D2 (see Weisberg, 1980) Takes any GLM
# object as argument

{
  go <- glm.obj
  D2 <- (go$null.deviance - go$deviance)/go$null.deviance
  p <- length(go$coefficients)
  n <- length(go$fitted)
  adj.D2 <- 1 - ((n - 1)/(n - p)) * (1 - D2)
  if (adj.D2 < 0) {
    adj.D2 <- 0
    return(adj.D2)
  } else {
    return(adj.D2)
  }
}