### Author: Ruben G Mateo & Flavien Collart
### Pred}{Predicted suitability values (from 0 to 1000). A SpatRaster object containing models predictions ( Output from biomod2 in SpatRaster format).}
### Sp.occ.xy}{Ocurrences of the species. A dataframe object with two columns: longitude and latitude. Coordinate systems other than longitude and latitude can be used, for example "x" and "y".}
### Percentage}{The percentage of omission error used to generate the binary model.}
#ecospat.binary.model <-function(Pred, Sp.occ.xy, Percentage)
#{
#  # Calculate threshold
#  #####################
#  Pres <- extract (Pred, Sp.occ.xy)
#  Pres.sort <- data.frame(sort(Pres))
#  Num.pres <- nrow(Sp.occ.xy)
#  Num <- as.integer(((Num.pres * Percentage)/100) + 0.5)
#  #ifelse (Num == 1, Num <- 2, Num)
#  Threshold <- sort(Pres) [Num]
#
#
#  # Generation of binary model
#  ############################
#  Threshold.Com <- c(0, Threshold, 0, Threshold, 1000, 1)
#  Threshold.Com.b <- matrix (Threshold.Com, ncol=3, byrow=TRUE)
#  Pred.binary <- reclassify (Pred,Threshold.Com.b)
#}


## Pred:{Predicted suitability values (from 0 to 1000 or 0 to 1). A SpatRaster object containing models predictions.}
## Threshold:{}


### New version with contributions of Frank Breiner and Flavien Collart

#' @name binary_model
#' @usage binary_model(Pred, Threshold)
#'
#' ecospat.binary.model(Pred, Threshold)
#' @title Generate Binary Models
#' @description Generate a binary map from a continuous model prediction.
#' @param Pred a \code{SpatRaster} object predicted suitabilities from a SDM prediction.
#' @param Threshold A threshold to convert continous maps into binary maps (e.g. the output of the function \code{mpa}() or use the \code{optimal.thresholds} from PresenceAbsence R package.
#' @details This function generates a binary model prediction (presence/absence) from an original model applying a threshold. The threshold could be arbitrary, or be based on the maximum acceptable error of false negatives (i.e. percentage of the presence predicted as absences, omission error).
#' @returns The binary model prediction (presence/absence).
#' @references Fielding, A.H. and J.F. Bell. 1997. A review of methods for the assessment of prediction errors in conservation presence/absence models. \emph{Environmental Conservation}, \bold{24}: 38-49.
#'
#' Engler, R., A Guisan and L. Rechsteiner. 2004. An improved approach for predicting the distribution of rare and endangered species from occurrence and pseudo-absence data. \emph{Journal of Applied Ecology}, \bold{41}, 263-274.
#'
#' Liu, C., Berry, P. M., Dawson, T. P. and R. G. Pearson. 2005. Selecting thresholds of occurrence in the prediction of species distributions. \emph{Ecography}, \bold{28}, 385-393.
#'
#' Jimenez-Valverde, A. and J.M.Lobo. 2007. Threshold criteria for conversion of probability of species presence to either-or presence-absence. \emph{Acta oecologica}, \bold{31}, 361-369.
#'
#' Liu, C., White, M. and G. Newell. 2013. Selecting thresholds for the prediction of species occurrence with presence-only data. \emph{J. Biogeogr.}, \bold{40}, 778-789.
#'
#' Freeman, E.A. and G.G. Moisen. 2008. A comparison of the performance of threshold criteria for binary classification in terms of predicted prevalence and kappa. \emph{Ecological Modelling}, \bold{217}, 48-58.
#' @seealso \code{\link{mpa}}, \code{\link[PresenceAbsence]{optimal.thresholds}}
#' @author Ruben G. Mateo \email{rubeng.mateo@gmail.com} with contributions of Frank Breiner \email{frank.breiner@wsl.ch} and Flavien Collart
#' @examples \donttest{
#' library(terra)
#' # coordinates of the plots
#' xy <- as.matrix(ecospat.testData[,2:3])
#'
#' # environmental data
#' predictors <- terra::rast(system.file("extdata","ecospat.testEnv.tif",package="ecospat"))
#'
#' env <- terra::extract(predictors,xy)
#' spData <- cbind.data.frame(occ=ecospat.testData$Veronica_alpina,env)
#' mod <- glm(occ~ddeg0+I(ddeg0^2)+srad68+I(srad68^2),data=spData,family = binomial())
#'
#' # predict to entire dataset
#' pred <- terra::predict(predictors,mod,type="response")
#'
#' ### make binary maps
#' # use MPA to convert suitability to binary map
#'
#' mpa.cutoff <- mpa(pred,xy[spData$occ==1,],perc = 0.9) # 90% presences encompassed
#' pred.bin.mpa <- binary_model(pred,mpa.cutoff)
#'
#' plot(pred.bin.mpa)
#' points(xy[spData$occ==1,])
#' }
#' @export ecospat.binary.model
ecospat.binary.model <- function (Pred, Threshold)
{
  Threshold.Com <- c(0, Threshold, 0, Threshold, Inf, 1)
  Threshold.Com.b <- matrix(Threshold.Com, ncol = 3, byrow = TRUE)
  Pred.binary <- terra::classify(Pred, Threshold.Com.b)
  names(Pred.binary) <- names(Pred)
  return(Pred.binary) 
}
