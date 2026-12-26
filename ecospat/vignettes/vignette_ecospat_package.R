## ----setup, include=FALSE-----------------------------------------------------

local_tmp <- tempdir()

knitr::opts_knit$set(root.dir = local_tmp)

knitr::opts_chunk$set(
  fig.path = file.path(local_tmp, "figures/"),
  cache.path = file.path(local_tmp, "cache/"),
  fig.retina = 1,
  dev = "png",   
  warning = FALSE,
  message = FALSE
)

# Force pandoc to use local directory internally
options(rmarkdown.pandoc.cache = local_tmp)

set.seed(123)

options(rasterTmpDir = local_tmp)

# Load data


## ----load_library-------------------------------------------------------------
library(ecospat)
citation("ecospat")


## ----Test data for the ecospat library----------------------------------------
data(ecospat_test_data)
names(ecospat_test_data)


## ----Test data for the Niche Overlap Analysis---------------------------------
data(ecospat_test_niche_inv)
names(ecospat_test_niche_inv)
data(ecospat_test_niche_nat)
names(ecospat_test_niche_nat)


## ----Phylogenetic Diversity Analysis------------------------------------------
if(requireNamespace("ape")){
  data(ecospat_test_tree)
  tree <- ecospat_test_tree
  tree$tip.label
  plot(tree, cex=0.6)
}


## ----mantel_cor---------------------------------------------------------------
mantel_correlogram(dfvar=ecospat_test_data[c(2:16)],colxy=1:2, n=100,
                           colvar=3:7, max=1000, nclass=10, nperm=100)


## ----Predictor Variable Selection---------------------------------------------
colvar <- ecospat_test_data[c(4:8)]
x <- cor(colvar, method="pearson")
npred (x, th=0.75)


## ----Number of Predictors-----------------------------------------------------
x <- cor(colvar, method="spearman")
npred (x, th=0.75)


## ----Climate Analogy 1--------------------------------------------------------
x <- ecospat_test_data[c(4:8)]
p<- x[1:90,] #A projection dataset.
ref<- x[91:300,] # A reference dataset


## ----Climate Analogy 2--------------------------------------------------------
climan(ref,p)


## ----MESS---------------------------------------------------------------------
x <- ecospat_test_data[c(2,3,4:8)]
proj<- x[1:90,] #A projection dataset.
cal<- x[91:300,] #A calibration dataset
mess.object<-mess_map (proj, cal, w="default")
plot_mess (mess.object, cex=1, pch=15)


## ----Phylogenetic Diversity---------------------------------------------------
if(requireNamespace("ape")){
  data(ecospat_test_tree)
  tree <- ecospat_test_tree
  data <- ecospat_test_data[9:52]
  pd<- calculate_pd(tree, data, method = "spanning", type = "species", root = TRUE, average = FALSE, verbose = FALSE )
  plot(pd)
}


## ----data for Niche Quantification--------------------------------------------
library(ade4)
inv <- ecospat_test_niche_inv
nat <- ecospat_test_niche_nat
pca.env <- ade4::dudi.pca(rbind(nat,inv)[,3:10],scannf=F,nf=2) 
plot_contrib(contrib=pca.env$co, eigen=pca.env$eig)


## ----PCA----------------------------------------------------------------------
# PCA scores for the whole study area
scores.globclim <- pca.env$li

# PCA scores for the species native distribution
scores.sp.nat <- ade4::suprow(pca.env,nat[which(nat[,11]==1),3:10])$li

# PCA scores for the species invasive distribution
scores.sp.inv <- ade4::suprow(pca.env,inv[which(inv[,11]==1),3:10])$li

# PCA scores for the whole native study area
scores.clim.nat <- ade4::suprow(pca.env,nat[,3:10])$li

# PCA scores for the whole invaded study area
scores.clim.inv <- ade4::suprow(pca.env,inv[,3:10])$li


## ----gridding the native niche------------------------------------------------
# gridding the native niche
grid.clim.nat <- niche_density(glob=scores.globclim, 
                                       glob1=scores.clim.nat,
                                       sp=scores.sp.nat, R=100,
                                       th.sp=0) 


## ----gridding the invasive niche----------------------------------------------
# gridding the invasive niche
grid.clim.inv <- niche_density(glob=scores.globclim,
                                       glob1=scores.clim.inv,
                                       sp=scores.sp.inv, R=100,
                                       th.sp=0) 


## ----Schoeners D--------------------------------------------------------------
# Compute Schoener's D, index of niche overlap
D.overlap <- niche_overlap (grid.clim.nat, grid.clim.inv, cor = TRUE)$D 
D.overlap


## ----Niche Equivalency Test---------------------------------------------------
eq.test <- niche_equivalency_test(grid.clim.nat, grid.clim.inv,rep=10,
                                          intersection = 0.1,
                                          overlap.alternative =  "higher",
                                          expansion.alternative = "lower",
                                          stability.alternative = "higher",
                                          unfilling.alternative = "lower")


## ----Plot Equivalency test----------------------------------------------------
plot_niche_test(eq.test, "D", "Equivalency")


## ----Niche Similarity Test----------------------------------------------------
sim.test <- niche_similarity_test(grid.clim.nat, grid.clim.inv,rep=10,
                                          overlap.alternative =  "higher",
                                          expansion.alternative = "lower",
                                          stability.alternative = "higher",
                                          unfilling.alternative = "lower",
                                          intersection = 0.1,
                                          rand.type=1) 


## ----Plot Similarity test-----------------------------------------------------
plot_niche_test(sim.test, "D", "Similarity")


## ----niche.dyn----------------------------------------------------------------
niche.dyn <- niche_dynamics (grid.clim.nat, grid.clim.inv)


## ----Plot niche overlap-------------------------------------------------------
plot_niche_dynamics(grid.clim.nat, grid.clim.inv, quant=0.25, interest=2,
                       title= "Niche Overlap", name.axis1="PC1",
                       name.axis2="PC2")

shift_centroids(scores.sp.nat, scores.sp.inv, scores.clim.nat, scores.clim.inv)


## ----Plot Similarity test for niche expansion, stability and unfilling--------
plot_niche_test(sim.test, "expansion", "Similarity")
plot_niche_test(sim.test, "stability", "Similarity")
plot_niche_test(sim.test, "unfilling", "Similarity")


## ----Plot the niche dynamics along one gradient-------------------------------
# gridding the native niche
grid.clim.t.nat <- niche_density(glob=as.data.frame(rbind(nat,inv)[,10]), 
                                         glob1=as.data.frame(nat[,10]),
                                    sp=as.data.frame(nat[which(nat[,11]==1),10]),
                                    R=1000, th.sp=0) 
# gridding the invaded niche
grid.clim.t.inv <- niche_density(glob=as.data.frame(rbind(nat,inv)[,10]),
                                         glob1=as.data.frame(inv[,10]),
                                         sp=as.data.frame(inv[which(inv[,11]==1),10]), 
                                         R=1000, th.sp=0) 
t.dyn<-niche_dynamics (grid.clim.t.nat, grid.clim.t.inv)
plot_niche_dynamics(grid.clim.t.nat, grid.clim.t.inv, quant=0, 
                       interest=2, title= "Niche Overlap", 
                       name.axis1="Average temperature")


## ----co_occ 1-----------------------------------------------------------------
data <- ecospat_test_data[c(9:16,54:57)]


## ----co_occ 2-----------------------------------------------------------------
co_occurrences (data)


## ----Cscore-------------------------------------------------------------------
data<- ecospat_test_data[c(53,62,58,70,61,66,65,71,69,43,63,56,68,57,55,60,54,67,59,64)]
nperm <- 100
outpath <- getwd()
c_score(data, nperm, outpath)


## ----cor-plot-----------------------------------------------------------------
data <- ecospat_test_data[,4:8]
cor_plot(data)


## ----Calibration And Evaluation Dataset---------------------------------------
data <- ecospat_test_data
caleval <- caleval (data = ecospat_test_data[53], xy = data[2:3],
                            row.num = 1:nrow(data), nrep = 2, ratio = 0.7,
                            disaggregate = 0.2, pseudoabs = 100, npres = 10,
                            replace = FALSE)
head(caleval)


## ----fit----------------------------------------------------------------------
fit <- ecospat_test_data$glm_Saxifraga_oppositifolia


## ----obs----------------------------------------------------------------------
obs <- ecospat_test_data$glm_Saxifraga_oppositifolia[
  which(ecospat_test_data$Saxifraga_oppositifolia == 1)
]



## ----boyce--------------------------------------------------------------------
boyce (fit, obs, nclass = 0, window.w = "default", res = 100, 
               PEplot = TRUE)$cor


## ----Accuracy-----------------------------------------------------------------
eval<-ecospat_test_data[c(53,62,58,70,61,66,65,71,69,43,63,56,68,57,55,60,54,67,59,64)]
pred<-ecospat_test_data[c(73:92)]



## ----community_eval-----------------------------------------------------------
CommunityEval<-community_eval (eval, pred, proba = TRUE, ntir=5,verbose = T)



## ----esm-data, warning=TRUE---------------------------------------------------
data(ecospat_test_niche_inv)
esm_data <- list(
  response = ecospat_test_niche_inv[, 11],
  predictors = ecospat_test_niche_inv[, 3:7],
  species = names(ecospat_test_niche_inv)[11]
)


## ----esm-calibration, warning=TRUE--------------------------------------------
set.seed(4827)
esm_models <- esm_modeling(
  data = esm_data, models = "GLM", NbRunEval = 2, DataSplit = 70,
  weighting.score = "AUC", parallel = FALSE, modeling.id = "vignette"
)


## ----esm-ensemble, warning=TRUE-----------------------------------------------
esm_ensemble <- esm_ensemble_modeling(
  esm_models, weighting.score = "SomersD", threshold = 0
)
esm_ensemble$ESM.evaluations[,
  c("RUN", "AUC", "SomersD", "TSS", "Kappa", "Boyce")]


## ----esm-pooled, warning=TRUE-------------------------------------------------
esm_ensemble$pooled.evaluation$status
held_out <- rowSums(!esm_models$calib.lines[, c("RUN1", "RUN2")])
table(held_out_runs = held_out)
esm_pooled <- esm_ensemble$pooled.evaluation$result
esm_pooled$ESM.evaluations


## ----esm-contributions, warning=TRUE------------------------------------------
esm_contributions <- esm_var_contrib(esm_models, esm_ensemble)
esm_contributions


## ----esm-projection, warning=TRUE---------------------------------------------
esm_members <- esm_projection(
  esm_models, new.env = esm_data$predictors
)
esm_predictions <- esm_ensemble_projection(
  ESM.prediction.output = esm_members,
  ESM.EnsembleModeling.output = esm_ensemble
)
head(esm_predictions)
head(esm_predictions / 1000)


## ----esm-saving, eval=FALSE---------------------------------------------------
# # Optional: save the fitted models and ensemble weights
# # saveRDS(list(models = esm_models, ensemble = esm_ensemble),
# #         "esm_results.rds")


## ----ccv-data, warning=TRUE---------------------------------------------------
data(ecospat_test_data)
set.seed(42)
ccv_sites <- sample(seq_len(nrow(ecospat_test_data)), size = 96)
ccv_species <- ecospat_test_data[ccv_sites,
  c("Agrostis_capillaris", "Leontodon_hispidus_sl")]
ccv_predictors <- ecospat_test_data[ccv_sites, c("ddeg", "mind")]
ccv_coordinates <- ecospat_test_data[ccv_sites, c("long", "lat")]
table(observed_richness = rowSums(ccv_species))


## ----ccv-partitions, warning=TRUE---------------------------------------------
ccv_folds <- ccv_create_data_split_table(
  NbRunEval = 1, DataSplit = 75, validation.method = "split-sample",
  NbSites = nrow(ccv_species), sp.data = ccv_species,
  minNbPresences = 8, minNbAbsences = 8
)
# Name the run returned by the species-constrained partition search.
colnames(ccv_folds) <- "_allData_RUN1"
table(calibration = ccv_folds[, 1])


## ----ccv-models, warning=TRUE-------------------------------------------------
ccv_models <- ccv_modeling(
  sp.data = ccv_species, env.data = ccv_predictors, xy = ccv_coordinates,
  DataSplitTable = ccv_folds, minNbPredictors = 2,
  ESM = "NO", models.sdm = "GLM", VarImport = 0,
  modeling.id = "vignette-ccv"
)


## ----ccv-species-evaluation, warning=TRUE-------------------------------------
ccv_models$singleSpecies.ensembleEvaluationScore[, , 1]


## ----ccv-binary, warning=TRUE-------------------------------------------------
ccv_binary <- ccv_community_evaluation_bin(
  ccv_models, thresholds = "FIXED", fix.threshold = 0.5,
  community.metrics = c("SR.deviation", "Sorensen")
)
ccv_evaluation_sites <- !ccv_folds[, 1]
head(ccv_binary$CommunityEvaluationMetrics.EvaluationSites[
  ccv_evaluation_sites, "FIXED", , 1])


## ----ccv-probabilistic, warning=TRUE------------------------------------------
ccv_probabilistic <- ccv_community_evaluation_prob(
  ccv_models, community.metrics = c("SR.deviation", "community.AUC")
)
head(ccv_probabilistic$CommunityEvaluationMetrics.EvaluationSites[
  ccv_evaluation_sites,
  c("SR.obs", "SR.mean", "SR.dev", "Community.AUC"), 1])


## ----ccv-saving, eval=FALSE---------------------------------------------------
# # saveRDS(ccv_models, "ccv_models.rds")
# # saveRDS(ccv_binary, "ccv_binary.rds")
# # saveRDS(ccv_probabilistic, "ccv_probabilistic.rds")


## ----spatial pred data--------------------------------------------------------
proba <- ecospat_test_data[,73:92]


## ----species richness---------------------------------------------------------
sr <- as.data.frame(rowSums(proba))


## ----SESAM--------------------------------------------------------------------
prr<-sesam_prr(proba, sr)
head(prr)[,1:4]


## ----assemblage pred----------------------------------------------------------
presence<-ecospat_test_data[c(53,62,58,70,61,66,65,71,69,43,63,56,68,57,55,60,54,67,59,64)]
pred<-ecospat_test_data[c(73:92)]


## ----cons_Score---------------------------------------------------------------
nbpermut <- 100
outpath <- getwd()
cons_c_score(presence, pred, nbpermut, outpath)

