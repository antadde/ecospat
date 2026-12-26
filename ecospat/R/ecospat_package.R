#' @name ecospat-package
#' @aliases ecospat
#' @rawRd \docType{package}
#' @title Spatial Ecology Miscellaneous Methods
#' @description Collection of methods, utilities and data sets for the support of spatial ecology analyses with a focus on pre-, core and post- modelling analyses of species distribution, niche quantification and community assembly. The \code{ecospat} package was written by current and former members and collaborators of the ecospat group of Antoine Guisan, Department of Ecology and Evolution (DEE) & Institute of Earth Surface Dynamics (IDYST), University of Lausanne, Switzerland.
#'
#' Public functions have lowercase names without the \code{ecospat.}
#' prefix, using underscores between words where needed. For example,
#' use \code{boyce()} for the Boyce index and \code{esm_modeling()} for
#' fitting ensembles of small models. Historical names such as
#' \code{ecospat.boyce()} remain available with the same arguments
#' and results. Both names share a help topic.
#'
#' \bold{Pre-modelling:}
#'
#' \itemize{
#'
#' \item Spatial autocorrelation:\code{\link{mantel_correlogram}}
#'
#' \item Variable selection: \code{\link{npred}}
#'
#' \item Climate Analalogy: \code{\link{climan}, \link{mess_map}, \link{plot_mess}}
#'
#' \item Phylogenetic diversity measures: \code{\link{calculate_pd}}
#'
#' \item Biotic Interactions: \code{\link{cons_c_score}, \link{c_score}, \link{co_occurrences}}
#'
#' \item Minimum Dispersal routes: \code{\link{mdr}}
#'
#' \item Niche Quantification: \code{\link{niche_density}, \link{niche_equivalency_test}, \link{niche_similarity_test}, \link{plot_niche_density}, \link{plot_niche_dynamics}, \link{plot_contrib}, \link{niche_overlap}, \link{plot_niche_test}, \link{niche_dynamics}, \link{shift_centroids}, \link{niche_dynamics_geo}, \link{niche_density_geo}, \link{niche_margin},\link{niche_breadth_position},\link{niche_breadth_mean}}
#'
#' \item Data Preparation: \code{\link{caleval}, \link{cor_plot}, \link{occ_desaggregation}, \link{rand_pseudoabsences}, \link{rcls_grd}, \link{recstrat_prop}, \link{recstrat_regl}, \link{sample_envar}}
#' }
#'
#' \bold{Core Niche Modelling:}
#'
#' \itemize{
#'
#' \item Model evaluation: \code{\link{cv_glm}, \link{permut_glm}, \link{cv_gbm}, \link{cv_me}, \link{cv_rf}, \link{boyce}, \link{community_eval}, \link{cohen_kappa}, \link{max_kappa}, \link{max_tss}, \link{meva_table}, \link{plot_kappa}, \link{plot_tss}, \link{adj_d2_glm} ,\link{esm_ensemble_evaluation},\link{pooling_evaluation}}
#'
#' \item Spatial predictions and projections: \code{\link{esm_modeling}, \link{esm_ensemble_modeling}, \link{esm_projection}, \link{esm_ensemble_projection}, \link{sesam_prr}, \link{binary_model}, \link{epred}, \link{mpa}}
#'
#' \item Variable Importance: \code{\link{maxent_var_importance}, \link{esm_var_contrib}}
#' }
#'
#' \bold{Post Modelling:}
#'
#' \itemize{
#' \item Variance Partition: \code{\link{model_varpart}}
#'
#' \item Spatial predictions of species assemblages: \code{\link{cons_c_score}}
#'
#' \item Range size quantification: \code{\link{range_size}, \link{occupied_patch}}
#' }
NULL
