#######################################################################################################
## FUNCTION TO APPLY IN THE SESAM FRAMEWORK TO MODEL COMMUNITY COMPOSITION

##Probability Ranking Rule 

##Modified from M. D`Amen, Dept.of Ecology and Evolution, University of Lausanne    
# by V. Verdon, Dept.of Ecology and Evolution, University of Lausanne    
######################################################################################################
#
# Function to implement the SESAM framework with the `Probability Ranking` Rule as biotic rule.
# The community composition in each site is determined by ranking the species in decreasing order of their 
# predicted probability of presence from SDMs (other criteria to assign probabilities to the species 
# can be applied) up to a richness prediction.
# For further explanations see:  
# D`Amen et al., 2015. Using species richness and functional traits predictions to constrain assemblage 
# predictions from stacked species distribution models. J Biogeogr. doi:10.1111/jbi.12485

# proba: probabilities from SDMs (or other sources) for all species (need to have defined row names)
# sr: (optional) data frame with richness target value in the first column (output from richness models). 
# If not provided, the richness value will correspond to the sum of the predicted probabilities of all species (see D`Amen et al., 2015.)
# In the rare case when several species have the exact same predicted probabilites and the target richness does not allow all of them to be included 
# within the predicted community, selection between these species is done at random.

################################
####Probability Ranking Rule ###
################################


#' @name sesam_prr
#' @usage sesam_prr(proba, sr = NULL, verbose = FALSE)
#'
#' ecospat.SESAM.prr(proba, sr = NULL, verbose = FALSE)
#' @title SESAM Probability Ranking Rule
#' @description Implement the SESAM framework to predict community composition using a `probability ranking` rule.
#' @param proba A data frame object of SDMs probabilities (or other sources) for all species. Column names (species names SDM) and row name (sampling sites) (need to have defined row names).
#' @param sr A data frame object with species richness value in the first column. Sites should be arranged in the same order as in the `proba` argument.
#' @param verbose Boolean indicating whether to print progress output during calculation. Default is FALSE.
#' @details The SESAM framework implemented in ecospat is based on 1) probabilities of individual species presence for each site - these can be obtained for example by fitting SDMs. This step represents the application of an environmental filter to the community assembly, 2) richness predictions for each site - the richness prediction can be derived in different ways, for instance by summing probabilities from individual species presence for each site (default behaviour if 'sr' is not provided)  or by fitting direct richness models. This step represents the application of a macroecological constraint to the number of species that can coexist in the considered unit, 3) a biotic rule to decide which species potentially present in the site are retained in the final prediction to match the richness value predicted. The biotic rule applied here is called `probability ranking` rule: the community composition in each site is determined by ranking the species in decreasing order of their predicted probability of presence from SDMs up to a richness prediction.
#' @returns Returns a `.txt` file saved in the working directory that contains the community prediction by the SESAM framework, i.e. binary predictions for all species (columns) for each site (rows).
#' @author Valentin Verdon \email{valentin.verdon@unil.ch} from previous version by Manuela D`Amen \email{manuela.damen@unil.ch} and Anne Dubuis \email{anne.dubuis@gmail.com}
#' @references D`Amen, M., A. Dubuis, R.F. Fernandes, J. Pottier, L. Pellissier and A. Guisan. 2015. Using species richness and functional traits predictions to constrain assemblage predictions from stacked species distribution models. \emph{J. Biogeogr.}, \bold{42}, 1255-1266.
#'
#' Guisan, A. and C. Rahbek. 2011. SESAM - a new framework integrating macroecological and species distribution models for predicting spatio-temporal patterns of species assemblages. \emph{J. Biogeogr.}, \bold{38}, 1433-1444.
#' @examples proba <- ecospat_test_data[,73:92]
#' ppr<-sesam_prr(proba)
#' head(ppr)
#' # same as doing:
#' sr <- as.data.frame(rowSums(proba))
#' ppr<-sesam_prr(proba, sr)
#' head(ppr)
#' @export ecospat.SESAM.prr
ecospat.SESAM.prr <- function(proba,sr=NULL , verbose = FALSE) {
  # Get target richness per site, either use input richness, or calculate it using sum of probabilities
  if (is.null(sr)){
    row_sums <- round(round(as.vector(rowSums(proba))))
  } else{ 
    row_sums <-round(round(as.vector(sr[[1]])))
  }
  
  # Sort the probabilities within each row in decreasing order
  sorted_probs <- t(apply(as.matrix(proba), 1, function(x) sort(x, decreasing = TRUE)))
  
  # Get threshold probability at which max richness of each site is reached
  threshold<-sorted_probs[cbind(1:nrow(sorted_probs),row_sums)]
  
  #binarize probability matrix using site specific threshold
  binary_dtframe <- 1*data.frame(proba>=threshold)

  #correction when several species with same predicted probability have been kept within community exceeding input richness.
  new_rowsums<-rowSums(binary_dtframe)
  diff_rowsums<-new_rowsums-row_sums
  if (any(diff_rowsums!=0)){
    positions_potentially_removed<-1*data.frame(proba==threshold)
    positions_toremove <-   as.data.frame(t(mapply(function(row,diff_rowsums) {
      one_indices <- which(row == 1)
      if (diff_rowsums==0){
        row[] <- 0
      } else {
        random_index <- sample(one_indices, diff_rowsums,replace=FALSE)
        row[-random_index] <- 0
      }
      return(as.numeric(row))
    }
    , split(binary_dtframe, 1:nrow(binary_dtframe)), diff_rowsums)))
    

    binary_dtframe<-binary_dtframe*(!(positions_toremove))
  }
  
  return(binary_dtframe)
  
}

