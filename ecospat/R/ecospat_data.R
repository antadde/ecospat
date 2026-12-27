#' @name ecospat_test_data
#' @aliases ecospat.testData
#' @docType data
#' @title Test Data For The Ecospat package
#' @description Data frame that contains vegetation plots data: presence records of 50 species, a set of environmental variables (topo-climatic) and SDM predictions for some species in the Western Swiss Alps (Canton de Vaud, Switzerland).
#' @usage data("ecospat_test_data")
#' @format A data frame with 300 observations on the following 96 variables.
#'   \describe{
#'     \item{\code{numplots}}{Number of the vegetation plot.}
#'     \item{\code{long}}{Longitude, in Swiss plane coordinate system of the vegetation plot.}
#'     \item{\code{lat}}{Latitude, in Swiss plane coordinate system of the vegetation plot.}
#'     \item{\code{ddeg}}{Growing degree days (with a 0 degrees Celsius threshold).}
#'     \item{\code{mind}}{Moisture index over the growing season (average values for June to August in mm day-1).}
#'     \item{\code{srad}}{The annual sum of radiation (in kJ m-2 year-1).}
#'     \item{\code{slp}}{Slope (in degrees) calculated from the DEM25.}
#'     \item{\code{topo}}{Topographic position (an integrated and unitless measure of topographic exposure.}
#'     \item{\code{Achillea_atrata}}{}
#'     \item{\code{Achillea_millefolium}}{}
#'     \item{\code{Acinos_alpinus}}{}
#'     \item{\code{Adenostyles_glabra}}{}
#'     \item{\code{Aposeris_foetida}}{}
#'     \item{\code{Arnica_montana}}{}
#'     \item{\code{Aster_bellidiastrum}}{}
#'     \item{\code{Bartsia_alpina}}{}
#'     \item{\code{Bellis_perennis}}{}
#'     \item{\code{Campanula_rotundifolia}}{}
#'     \item{\code{Centaurea_montana}}{}
#'     \item{\code{Cerastium_latifolium}}{}
#'     \item{\code{Cruciata_laevipes}}{}
#'     \item{\code{Doronicum_grandiflorum}}{}
#'     \item{\code{Galium_album}}{}
#'     \item{\code{Galium_anisophyllon}}{}
#'     \item{\code{Galium_megalospermum}}{}
#'     \item{\code{Gentiana_bavarica}}{}
#'     \item{\code{Gentiana_lutea}}{}
#'     \item{\code{Gentiana_purpurea}}{}
#'     \item{\code{Gentiana_verna}}{}
#'     \item{\code{Globularia_cordifolia}}{}
#'     \item{\code{Globularia_nudicaulis}}{}
#'     \item{\code{Gypsophila_repens}}{}
#'     \item{\code{Hieracium_lactucella}}{}
#'     \item{\code{Homogyne_alpina}}{}
#'     \item{\code{Hypochaeris_radicata}}{}
#'     \item{\code{Leontodon_autumnalis}}{}
#'     \item{\code{Leontodon_helveticus}}{}
#'     \item{\code{Myosotis_alpestris}}{}
#'     \item{\code{Myosotis_arvensis}}{}
#'     \item{\code{Phyteuma_orbiculare}}{}
#'     \item{\code{Phyteuma_spicatum}}{}
#'     \item{\code{Plantago_alpina}}{}
#'     \item{\code{Plantago_lanceolata}}{}
#'     \item{\code{Polygonum_bistorta}}{}
#'     \item{\code{Polygonum_viviparum}}{}
#'     \item{\code{Prunella_grandiflora}}{}
#'     \item{\code{Rhinanthus_alectorolophus}}{}
#'     \item{\code{Rumex_acetosa}}{}
#'     \item{\code{Rumex_crispus}}{}
#'     \item{\code{Vaccinium_gaultherioides}}{}
#'     \item{\code{Veronica_alpina}}{}
#'     \item{\code{Veronica_aphylla}}{}
#'     \item{\code{Agrostis_capillaris}}{}
#'     \item{\code{Bromus_erectus_sstr}}{}
#'     \item{\code{Campanula_scheuchzeri}}{}
#'     \item{\code{Carex_sempervirens}}{}
#'     \item{\code{Cynosurus_cristatus}}{}
#'     \item{\code{Dactylis_glomerata}}{}
#'     \item{\code{Daucus_carota}}{}
#'     \item{\code{Festuca_pratensis_sl}}{}
#'     \item{\code{Geranium_sylvaticum}}{}
#'     \item{\code{Leontodon_hispidus_sl}}{}
#'     \item{\code{Potentilla_erecta}}{}
#'     \item{\code{Pritzelago_alpina_sstr}}{}
#'     \item{\code{Prunella_vulgaris}}{}
#'     \item{\code{Ranunculus_acris_sl}}{}
#'     \item{\code{Saxifraga_oppositifolia}}{}
#'     \item{\code{Soldanella_alpina}}{}
#'     \item{\code{Taraxacum_officinale_aggr}}{}
#'     \item{\code{Trifolium_repens_sstr}}{}
#'     \item{\code{Veronica_chamaedrys}}{}
#'     \item{\code{Parnassia_palustris}}{}
#'     \item{\code{glm_Agrostis_capillaris}}{GLM model for the species Agrostis_capillaris.}
#'     \item{\code{glm_Leontodon_hispidus_sl}}{GLM model for the species Leontodon_hispidus_sl.}
#'     \item{\code{glm_Dactylis_glomerata}}{GLM model for the species Dactylis_glomerata.}
#'     \item{\code{glm_Trifolium_repens_sstr}}{GLM model for the species Trifolium_repens_sstr.}
#'     \item{\code{glm_Geranium_sylvaticum}}{GLM model for the species Geranium_sylvaticum.}
#'     \item{\code{glm_Ranunculus_acris_sl}}{GLM model for the species Ranunculus_acris_sl.}
#'     \item{\code{glm_Prunella_vulgaris}}{GLM model for the species Prunella_vulgaris.}
#'     \item{\code{glm_Veronica_chamaedrys}}{GLM model for the species Veronica_chamaedrys.}
#'     \item{\code{glm_Taraxacum_officinale_aggr}}{GLM model for the species Taraxacum_officinale_aggr.}
#'     \item{\code{glm_Plantago_lanceolata}}{GLM model for the species Plantago_lanceolata.}
#'     \item{\code{glm_Potentilla_erecta}}{GLM model for the species Potentilla_erecta.}
#'     \item{\code{glm_Carex_sempervirens}}{GLM model for the species Carex_sempervirens.}
#'     \item{\code{glm_Soldanella_alpina}}{GLM model for the species Soldanella_alpina.}
#'     \item{\code{glm_Cynosurus_cristatus}}{GLM model for the species Cynosurus_cristatus.}
#'     \item{\code{glm_Campanula_scheuchzeri}}{GLM model for the species Campanula_scheuchzeri.}
#'     \item{\code{glm_Festuca_pratensis_sl}}{GLM model for the species Festuca_pratensis_sl.}
#'     \item{\code{gbm_Bromus_erectus_sstr}}{GBM model for the species Bromus_erectus_sstr.}
#'     \item{\code{glm_Saxifraga_oppositifolia}}{GLM model for the species Saxifraga_oppositifolia.}
#'     \item{\code{glm_Daucus_carota}}{GLM model for the species Daucus_carota.}
#'     \item{\code{glm_Pritzelago_alpina_sstr}}{GLM model for the species Pritzelago_alpina_sstr.}
#'     \item{\code{glm_Bromus_erectus_sstr}}{GLM model for the species Bromus_erectus_sstr.}
#'     \item{\code{gbm_Saxifraga_oppositifolia}}{GBM model for the species Saxifraga_oppositifolia.}
#'     \item{\code{gbm_Daucus_carota}}{GBM model for the species Daucus_carota.}
#'     \item{\code{gbm_Pritzelago_alpina_sstr}}{GBM model for the species Pritzelago_alpina_sstr.}
#' }
#' @details The study area is the Western Swiss Alps of Canton de Vaud, Switzerland.
#'
#' Five topo-climatic explanatory variables to calibrate the SDMs: growing degree days (with a 0 degrees Celsius threshold); moisture index over the growing season (average values for June to August in mm day-1); slope (in degrees); topographic position (an integrated and unitless measure of topographic exposure; Zimmermann et al., 2007); and the annual sum of radiation (in kJ m-2 year-1). The spatial resolution of the predictor is 25 m x 25 m so that the models could capture most of the small-scale variations of the climatic factors in the mountainous areas.
#'
#' Two modelling techniques were used to produce the SDMs: generalized linear models (GLM; McCullagh & Nelder, 1989; R library 'glm') and generalized boosted models (GBM; Friedman, 2001; R library 'gbm'). The SDMs correpond to 20 species: Agrostis_capillaris, Leontodon_hispidus_sl, Dactylis_glomerata, Trifolium_repens_sstr, Geranium_sylvaticum, Ranunculus_acris_sl, Prunella_vulgaris, Veronica_chamaedrys, Taraxacum_officinale_aggr, Plantago_lanceolata, Potentilla_erecta, Carex_sempervirens, Soldanella_alpina, Cynosurus_cristatus, Campanula_scheuchzeri, Festuca_pratensis_sl, Daucus_carota, Pritzelago_alpina_sstr, Bromus_erectus_sstr and Saxifraga_oppositifolia.
#' @references Guisan, A. 1997. Distribution de taxons vegetaux dans un environnement alpin: Application de modelisations statistiques dans un systeme d'information geographique. PhD Thesis, University of Geneva, Switzerland.
#'
#' Guisan, A., J.P. Theurillat. and F. Kienast. 1998. Predicting the potential distribution of plant species in an alpine environment. \emph{Journal of Vegetation Science}, \bold{9}, 65-74.
#'
#' Guisan, A. and J.P. Theurillat. 2000. Assessing alpine plant vulnerability to climate change: A modeling perspective. \emph{Integrated Assessment}, \bold{1}, 307-320.
#'
#' Guisan, A. and J.P. Theurillat. 2000. Equilibrium modeling of alpine plant distribution and climate change : How far can we go? \emph{Phytocoenologia}, \bold{30}(3-4), 353-384.
#'
#' Dubuis A., J. Pottier, V. Rion, L. Pellissier, J.P. Theurillat and A. Guisan. 2011. Predicting spatial patterns of plant species richness: A comparison of direct macroecological and species stacking approaches. \emph{Diversity and Distributions}, \bold{17}, 1122-1131.
#'
#' Zimmermann, N.E., T.C. Edwards, G.G Moisen, T.S. Frescino and J.A. Blackard. 2007. Remote sensing-based predictors improve distribution models of rare, early successional and broadleaf tree species in Utah. \emph{Journal of Applied Ecology} \bold{44}, 1057-1067.
#' @author Antoine Guisan \email{antoine.guisan@unil.ch}, Anne Dubuis \email{anne.dubuis@gmail.com} and Valeria Di Cola \email{valeria.dicola@unil.ch}
#' @examples data(ecospat_test_data)
#' str(ecospat_test_data)
#' dim(ecospat_test_data)
#' names(ecospat_test_data)
NULL

#' @name ecospat_test_tree
#' @aliases ecospat.testTree
#' @docType data
#' @title Test Tree For The Ecospat package
#' @description The tree object is a phylogenetic tree of class 'phylo' (see read.tree) that contains data of 50 angiosperm species from the Western Swiss Alps.
#' @usage data(ecospat_test_tree)
#' @format The tree contains the following species:
#'
#'  [1] "Rumex_acetosa"
#'  [2] "Polygonum_bistorta"
#'  [3] "Polygonum_viviparum"
#'  [4] "Rumex_crispus"
#'  [5] "Cerastium_latifolium"
#'  [6] "Silene_acaulis"
#'  [7] "Gypsophila_repens"
#'  [8] "Vaccinium_gaultherioides"
#'  [9] "Soldanella_alpina"
#' [10] "Cruciata_laevipes"
#' [11] "Galium_album"
#' [12] "Galium_anisophyllon"
#' [13] "Galium_megalospermum"
#' [14] "Gentiana_verna"
#' [15] "Gentiana_bavarica"
#' [16] "Gentiana_purpurea"
#' [17] "Gentiana_lutea"
#' [18] "Bartsia_alpina"
#' [19] "Rhinanthus_alectorolophus"
#' [20] "Prunella_grandiflora"
#' [21] "Acinos_alpinus"
#' [22] "Plantago_alpina"
#' [23] "Plantago_lanceolata"
#' [24] "Veronica_officinalis"
#' [25] "Veronica_aphylla"
#' [26] "Veronica_alpina"
#' [27] "Veronica_chamaedrys"
#' [28] "Veronica_persica"
#' [29] "Globularia_cordifolia"
#' [30] "Globularia_nudicaulis"
#' [31] "Myosotis_alpestris"
#' [32] "Myosotis_arvensis"
#' [33] "Aposeris_foetida"
#' [34] "Centaurea_montana"
#' [35] "Hieracium_lactucella"
#' [36] "Leontodon_helveticus"
#' [37] "Leontodon_autumnalis"
#' [38] "Hypochaeris_radicata"
#' [39] "Achillea_atrata"
#' [40] "Achillea_millefolium"
#' [41] "Homogyne_alpina"
#' [42] "Senecio_doronicum"
#' [43] "Adenostyles_glabra"
#' [44] "Arnica_montana"
#' [45] "Aster_bellidiastrum"
#' [46] "Bellis_perennis"
#' [47] "Doronicum_grandiflorum"
#' [48] "Phyteuma_orbiculare"
#' [49] "Phyteuma_spicatum"
#' [50] "Campanula_rotundifolia"
#' @references Ndiribe, C., L. Pellissier, S. Antonelli, A. Dubuis, J. Pottier, P. Vittoz, A. Guisan and N. Salamin. 2013. Phylogenetic plant community structure along elevation is lineage specific. \emph{Ecology and Evolution}, \bold{3}, 4925-4939.
#' @author Charlotte Ndiribe \email{charlotte.ndiribe@unil.ch}, Nicolas Salamin \email{nicolas.salamin@unil.ch} and Antoine Guisan \email{antoine.guisan@unil.ch}
#' @examples if(require("ape",quietly=TRUE)){
#'   data(ecospat_test_tree)
#'   tree <- ecospat_test_tree
#'   plot(tree)
#' }
NULL

#' @name ecospat_test_env_raster
#' @aliases ecospat.testEnvRaster
#' @aliases ecospat.testEnv
#' @docType data
#' @title Test Environmental SpatRasters for The Ecospat package
#' @description A stack of 5 topoclimatic SpatRasters at 250m resolution for the Western Swiss Alps. It includes "ddeg0" (growing degree-days above 0C), "mind68" (moisture index for month June to August),  "srad68" (solar radiation for month June to August), "slope25" (average of slopes at 25m resolution) and "topos25" (average of topographic positions at 25m resolution)
#' @usage data(ecospat_test_env_raster)
#' @format A terra PackedSpatRaster containing five layers. Use
#'   \code{terra::unwrap(ecospat_test_env_raster)} to obtain a SpatRaster.
#'
#'  [1] "ddeg0"
#'  [2] "mind68"
#'  [3] "srad68"
#'  [4] "slope25"
#'  [5] "topos25"
#' @references Zimmermann, N.E., F. Kienast. 2009. Predictive mapping of alpine grasslands in Switzerland: Species versus community approach. \emph{Journal of Vegetation Science}, \bold{10}, 469-482.
#' @author Olivier Broennimann \email{olivier.broennimann@unil.ch}
#' @examples data(ecospat_test_env_raster)
#' env <- terra::unwrap(ecospat_test_env_raster)
#' terra::plot(env)
NULL

#' @name ecospat_test_mdr
#' @aliases ecospat.testMdr
#' @docType data
#' @title Test Data For The mdr function
#' @description Data frame that contains presence records the species \code{Centaurea stoebe} along years in North America.
#' @usage data("ecospat_test_mdr")
#' @format A data frame with 102 observations of \code{Centaurea stoebe}.
#'   \describe{
#'     \item{\code{latitude}}{Latitude, in WGS coordinate system.}
#'     \item{\code{longitude}}{Longitude, in WGS coordinate system.}
#'     \item{\code{date}}{Year of the presence record.}
#' }
#' @details Simplified dataset to exemplify the use of the mdr function to calculate minimum dispersal routes.
#' @references Broennimann, O., P. Mraz, B. Petitpierre, A. Guisan, and H. Muller-Scharer. 2014. Contrasting spatio-temporal climatic niche dynamics during the eastern and western invasions of spotted knapweed in North America.\emph{Journal of biogeography}, \bold{41}, 1126-1136.
#'
#' Hordijk, W. and O. Broennimann. 2012. Dispersal routes reconstruction and the minimum cost arborescence problem. \emph{Journal of theoretical biology}, \bold{308}, 115-122.
#' @author Olivier Broennimann \email{olivier.broennimann@unil.ch}
#' @examples data(ecospat_test_mdr)
#' str(ecospat_test_mdr)
#' dim(ecospat_test_mdr)
NULL

#' @name ecospat_test_niche_inv
#' @aliases ecospat.testNiche.inv
#' @docType data
#' @title Test Data For The Niche Dynamics Analysis In The Invaded Range Of A Hypothetical Species
#' @description Data frame that contains geographical coordinates, environmental variables, occurrence sites for the studied species and the prediction of its distribution in the invaded range. These predictions are provided by SDM calibrated on the native range.
#' @usage data(ecospat_test_niche_inv)
#' @format ecospat_test_niche_inv is a data frame with the following columns:
#'   \describe{
#'     \item{\code{x}}{Longitude, in WGS84 coordinate system of the species occurrence.}
#'     \item{\code{y}}{Latitude, in WGS84 coordinate system of the species occurrence.}
#'     \item{\code{aetpet}}{Ratio of actual to potential evapotranspiration.}
#'     \item{\code{gdd}}{Growing degree-days above 5 degrees C.}
#'     \item{\code{p}}{Annual amount of precipitations.}
#'     \item{\code{pet}}{Potential evapotranspiration.}
#'     \item{\code{stdp}}{Annual variation of precipitations.}
#'     \item{\code{tmax}}{Maximum temperature of the warmest month.}
#'     \item{\code{tmin}}{Minimum temperature of the coldest month.}
#'     \item{\code{tmp}}{Annual mean temperature.}
#'     \item{\code{species_occ}}{Presence records of the species occurrence.}
#'     \item{\code{predictions}}{Species Distribution Model predictions of the studied species.}
#' }
#' @details The study area is Australia, which is the invaded range of the hypothetical species.
#'
#' Eight topo-climatic explanatory variables to quantify niche differences: ratio of the actual potential evapotranspiration; growing degree days; precipitation; potential evapotranspiration; annual variation of precipitations; maximum temperature of the warmest month; minimum temperature of the coldest month; and annual mean temperature.
#' @references Petitpierre, B., C. Kueffer, O. Broennimann, C. Randin, C. Daehler and A. Guisan. 2012. Climatic niche shifts are rare among terrestrial plant invaders. \emph{Science}, \bold{335}, 1344-1348.
#' @author Blaise Petitpierre \email{bpetitpierre@gmail.com} and Valeria Di Cola \email{valeria.dicola@unil.ch}
#' @seealso \code{\link{ecospat_test_niche_nat}}
#' @examples data(ecospat_test_niche_inv)
#' str(ecospat_test_niche_inv)
#' dim(ecospat_test_niche_inv)
#' names(ecospat_test_niche_inv)
NULL

#' @name ecospat_test_niche_nat
#' @aliases ecospat.testNiche.nat
#' @docType data
#' @title Test Data For The Niche Dynamics Analysis In The Native Range Of A Hypothetical Species
#' @description Data frame that contains geographical coordinates, environmental variables, occurrence sites for the studied species and the prediction of its distribution in the native range. These predictions are provided by SDM calibrated on the native range.
#' @usage data(ecospat_test_niche_nat)
#' @format ecospat_test_niche_nat is a data frame with the following columns:
#'   \describe{
#'     \item{\code{x}}{Longitude, in WGS84 coordinate system of the species occurrence.}
#'     \item{\code{y}}{Latitude, in WGS84 coordinate system of the species occurrence.}
#'     \item{\code{aetpet}}{Ratio of actual to potential evapotranspiration.}
#'     \item{\code{gdd}}{Growing degree-days above 5 degrees C.}
#'     \item{\code{p}}{Annual amount of precipitations.}
#'     \item{\code{pet}}{Potential evapotranspiration.}
#'     \item{\code{stdp}}{Annual variation of precipitations.}
#'     \item{\code{tmax}}{Maximum temperature of the warmest month.}
#'     \item{\code{tmin}}{Minimum temperature of the coldest month.}
#'     \item{\code{tmp}}{Annual mean temperature.}
#'     \item{\code{species_occ}}{Presence records of the species occurrence.}
#'     \item{\code{predictions}}{Species Distribution Model predictions of the studied species.}
#' }
#' @details The study area is North America, which is the native range of the hypothetical species.
#'
#' Eight topo-climatic explanatory variables to quantify niche differences: ratio of the actual potential evapotranspiration; growing degree days; precipitation; potential evapotranspiration; annual variation of precipitations; maximum temperature of the warmest month; minimum temperature of the coldest month; and annual mean temperature.
#' @references Petitpierre, B., C. Kueffer, O. Broennimann, C. Randin, C. Daehler and A. Guisan. 2012. Climatic niche shifts are rare among terrestrial plant invaders. \emph{Science}, \bold{335}, 1344-1348.
#' @author Blaise Petitpierre \email{bpetitpierre@gmail.com} and Valeria Di Cola \email{valeria.dicola@unil.ch}
#' @seealso \code{\link{ecospat_test_niche_inv}}
#' @examples data(ecospat_test_niche_nat)
#' str(ecospat_test_niche_nat)
#' dim(ecospat_test_niche_nat)
#' names(ecospat_test_niche_nat)
NULL

#' @name ecospat_test_niche
#' @aliases ecospat.testNiche
#' @docType data
#' @title Test Data For The Niche Overlap Analysis
#' @description Data frame that contains occurrence sites for each species, long, lat and the name of the species at each site.
#' @usage data(ecospat_test_niche)
#' @format ecospat_test_niche is a data frame with the following columns:
#'   \describe{
#'     \item{\code{species}}{sp1, sp2, sp3 and sp4.}
#'     \item{\code{long}}{Longitude, in Swiss plane coordinate system of the vegetation plot.}
#'     \item{\code{lat}}{Latitude, in Swiss plane coordinate system of the vegetation plot.}
#'     \item{\code{Spp}}{Scientific name of the species used in the exmaple: Bromus_erectus_sstr, Saxifraga_oppositifolia, Daucus_carota and Pritzelago_alpina_sstr.}
#' }
#' @details List of occurence sites for the species.
#' @author Antoine Guisan \email{antoine.guisan@unil.ch}, Anne Dubuis \email{anne.dubuis@gmail.com} and Valeria Di Cola \email{valeria.dicola@unil.ch}
#' @seealso \code{\link{ecospat_test_data}}
#' @examples data(ecospat_test_niche)
#' dim(ecospat_test_niche)
#' names(ecospat_test_niche)
NULL

#' @name ecospat_test_niche_pos_nb
#' @aliases ecospat.testNichePOSNB
#' @docType data
#' @title Test AVS Dataset For The Ecospat package
#' @description The dataset is contains frequencies of 15 bacterial consortium AVS for 16s site in the Western Swiss Alps along with 4 PCA scores representing environmental axes.
#' @usage data(ecospat_test_niche_pos_nb)
#' @format A data frame with 16 rows (sites) and 18 columns (14 AVS and 4 PCA axes).
#' @references L.A. Malard, H.K. Mod, N. Guex, O. Broennimann, E. Yashiro, E. Lara, E.D.A. Mitchell, H. Niculita-Hirzel & A. Guisan. The ecological niche of soil bacterial, archaeal, fungal and protist communities along environmental gradients in the Alps. 2021. Accepted in Soil Biology and Biochemistry.
#' @author Lucie Malard \email{lucie.malard@unil.ch} and Olivier Broennimann \email{olivier.broennimann@unil.ch}
#' @examples data(ecospat_test_niche_pos_nb)
#' df<-ecospat_test_niche_pos_nb
#' niche_breadth_position(df,colvar=c(2),colfreq = 6:17) # 1 axes
#' niche_breadth_position(df,colvar=c(2:3),colfreq = 6:17) # 2 axes
#' niche_breadth_position(df,colvar=c(2:5),colfreq = 6:17) # 4 axes #
NULL
