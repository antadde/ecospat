
## Written by Olivier Broennimann. Departement of Ecology and Evolution
## (DEE) & Institude of Earth Surface Dynamics
## University of Lausanne. Switzerland. April 2018.
## 
## ecospat.niche.dynIndexProjGeo updated by Tyler Smith, April 2023 and Flavien Collart
##
## DESCRIPTION
##
## functions to project niche quantification (objets z calculated with
## ecospat.grid.clim.dyn) onto the geographical space
## 
## list of functions:
##
## ecospat.niche.zProjGeo(z,zproj=NULL,env,cor=FALSE)
## projects the density of occurrence in space 
## z and zproj are objects created by ecospat.grid.clim.dyn
## env is a SpatRaster of environmental variables corresponding to the
## background of z if zproj=NULL or zproj if not NULL (glob1 in ecospat.grid.clim.dyn)
## cor tells if the corrected or uncorrected occurrence density should be projected
##
## ecospat.niche.dynIndexProjGeo(z1,z2,proj=0,env)
## projects the dynamic indexes ("stability", "unfilling" and "expansion") in space
## z1 and z2 are objects created by ecospat.grid.clim.dyn
## proj indicate the type of projection: 0 for the global range, 1 for the range of z1, 2 for the range of z2
## env is a SpatRaster of environmental variables corresponding to the background (glob in ecospat.grid.clim.dyn
## if proj = 0, glob1 if proj = 1 or proj = 2)

#' @name niche_density_geo
#' @usage niche_density_geo(z, zproj = NULL, env, cor = FALSE)
#'
#' ecospat.niche.zProjGeo(z, zproj = NULL, env, cor = FALSE)
#' @title Projection of Occurrence Densities to the Geography
#' @description Creates a raster in geography with each pixel containing the occurrence densities extracted from a z object generated with \code{niche_density}.
#' @param z occurrence density grid created by \code{niche_density}.
#' @param zproj NULL or occurrence density grid created by \code{niche_density}.
#' @param env A SpatRaster of environmental variables corresponding to the background (\code{glob1} in \code{niche_density}).
#' @param cor FALSE by default. If TRUE corrects the occurrence densities of each species by the prevalence of the environments in their range
#' @details extracts the occurrence density of z and project them in geography. If zproj=NULL, the occurrence density of z is extracted for each point of the background of z (\code{glob1}) using \code{extract} (package terra). The values are binded to the geographic coordinates of \code{env} and a raster is then recreated using \code{rast} with the argument type="xyz".If zproj is a occurrence density object, the background \code{glob1} of this object is chosen and the projection is made on this background.\code{env} must then must be the same as used to create zproj.
#' @returns raster of class RasterLayer
#' @author Olivier Broennimann \email{olivier.broennimann@unil.ch}
#' @references Broennimann, O., M.C. Fitzpatrick, P.B. Pearman, B. Petitpierre, L. Pellissier, N.G. Yoccoz, W. Thuiller, M.J. Fortin, C. Randin, N.E. Zimmermann, C.H. Graham and A. Guisan. 2012. Measuring ecological niche overlap from occurrence and spatial environmental data. \emph{Global Ecology and Biogeography}, \bold{21}:481-497.
#'
#'
#' Petitpierre, B., C. Kueffer, O. Broennimann, C. Randin, C. Daehler and A. Guisan. 2012. Climatic niche shifts are rare among terrestrial plant invaders. \emph{Science}, \bold{335}:1344-1348.
#' @seealso \code{\link{plot_niche_dynamics}}, \code{\link{niche_dynamics_geo}}
#' @examples \donttest{
#'
#' library(ade4)
#' library(terra)
#'
#' data("ecospat_test_niche")
#' spp <- ecospat_test_niche
#' xy.sp1<-as.matrix(subset(spp,species=="sp1")[2:3]) #Bromus_erectus
#'
#' data(ecospat_test_env_raster)
#' env <- terra::unwrap(ecospat_test_env_raster)
#' #plot(env)
#'
#' env.sp1<-terra::extract(env,xy.sp1)
#' env.bkg<-na.exclude(terra::values(env))
#'
#' #################################### PCA-ENVIRONMENT ##################################
#'
#' pca.cal <- ade4::dudi.pca(env.bkg, center = TRUE, scale = TRUE, scannf = FALSE, nf = 2)
#'
#' # predict the scores on the axes
#' scores.bkg <- pca.cal$li  #scores for background climate
#' scores.sp1 <- ade4::suprow(pca.cal,env.sp1)$lisup				#scores for sp1
#'
#' # calculation of occurence density (niche z)
#'
#' z1 <- niche_density(scores.bkg, scores.bkg, scores.sp1,R=100)
#'
#' plot(z1$z.uncor)
#' points(scores.sp1)
#'
#' #################################### occurrence density in space ##################################
#'
#' # sp1
#' geoz1<-niche_density_geo(z1,zproj=NULL,env=env)
#' plot(geoz1,main="z1")
#' points(xy.sp1,col="white",pch=21)
#' }
#' @export ecospat.niche.zProjGeo
ecospat.niche.zProjGeo <- function(z,zproj=NULL,env,cor=FALSE){
  XY <- terra::crds(terra::as.points(env)) #geographical coordinates of each point of the background
  
  if(is.null(zproj)){
    if(cor==FALSE) Z<-terra::extract(z$z.uncor,z$glob1) # occurrence density (niche) for each point of the background
    if(cor==TRUE) Z<-terra::extract(z$z.cor,z$glob1)
  }else{
    if(cor==FALSE) Z<-terra::extract(z$z.uncor,zproj$glob1) # occurrence density (niche) for each point of the background
    if(cor==TRUE) Z<-terra::extract(z$z.cor,zproj$glob1)
  }
  XYZ<-cbind(XY,Z)
  geoz<-terra::rast(XYZ, type="xyz")
  
  return(geoz)
}

#########################

#' @name niche_dynamics_geo
#' @usage niche_dynamics_geo(z1, z2, proj = 0, env)
#'
#' ecospat.niche.dynIndexProjGeo(z1, z2, proj = 0, env)
#' @title Projection of niche dynamic indices to the Geography
#' @description Creates a SpatRaster in geography with each pixel containing a
#'   niche dynamic index (stability, expansion, or unfilling) extracted
#'   from 2 niches generated with \code{niche_density}.
#' @param z1 Species 1 occurrence density grid created
#'     by \code{niche_density}.
#' @param z2 Species 2 occurrence density grid created
#'     by \code{niche_density}.
#' @param proj type of projection (0,1 or 2)
#' @param env A SpatRaster of environmental variables
#'     corresponding to the background (\code{glob}
#'     in \code{niche_density}).
#' @details Extracts the niche dynamic index of objects created
#'   by \code{niche_dynamics} for each background point
#'   (\code{glob}) using \code{extract} from the terra package. The values
#'   are projected to the geographic coordinates of \code{env} and returned
#'   as a SpatRaster layer. If proj=0, the common background for z1 and z2 (\code{glob})
#'   is used. If proj=1, the background (\code{glob1}) of z1 is used. If proj=2,
#'   the background (\code{glob1}) of z2 is used.
#' @returns a SpatRaster with cell values 0-3. 1: unfilling
#'   (habitat occupied by species 1); 2: expansion (habitat occupied only
#'   by species 2); 3: stability (habitat occupied by both species); and 0
#'   (unoccupied habitat).
#' @author Olivier Broennimann \email{olivier.broennimann@unil.ch}, Tyler
#'   Smith \email{tyler@plantarum.ca}
#' @references Broennimann, O., M.C. Fitzpatrick, P.B. Pearman, B.
#'   Petitpierre, L. Pellissier, N.G. Yoccoz, W. Thuiller, M.J. Fortin, C.
#'   Randin, N.E. Zimmermann, C.H. Graham and A. Guisan. 2012. Measuring
#'   ecological niche overlap from occurrence and spatial environmental
#'   data. \emph{Global Ecology and Biogeography}, \bold{21}:481-497.
#'
#'
#'   Petitpierre, B., C. Kueffer, O. Broennimann, C. Randin, C. Daehler and
#'   A. Guisan. 2012. Climatic niche shifts are rare among terrestrial
#'   plant invaders. \emph{Science}, \bold{335}:1344-1348.
#' @seealso \code{\link{plot_niche_dynamics}},
#'   \code{\link{niche_dynamics}},
#'   \code{\link{niche_density_geo}}
#' @examples \donttest{
#'
#' library(ade4)
#' library(terra)
#'
#' data(ecospat_test_niche)
#' spp <- ecospat_test_niche
#' xy.sp1 <- as.matrix(subset(spp, species=="sp1")[2:3]) #Bromus_erectus
#' xy.sp2 <- as.matrix(subset(spp, species=="sp4")[2:3]) #Pritzelago_alpina
#'
#' data(ecospat_test_env_raster)
#' env <- terra::unwrap(ecospat_test_env_raster)
#'
#' env.sp1 <- terra::extract(env, xy.sp1)
#' env.sp2 <- terra::extract(env, xy.sp2)
#' env.bkg <- na.exclude(terra::values(env))
#'
#' #####################
#' ## PCA-ENVIRONMENT ##
#' #####################
#'
#' library(ade4)
#' pca.cal <- ade4::dudi.pca(env.bkg, center = TRUE, scale = TRUE,
#'                     scannf = FALSE, nf = 2)
#'
#' # predict the scores on the axes
#' scores.bkg <- pca.cal$li  #scores for background climate
#' scores.sp1 <- ade4::suprow(pca.cal,env.sp1)$lisup  #scores for sp1
#' scores.sp2 <- ade4::suprow(pca.cal,env.sp2)$lisup  #scores for sp2
#'
#' # calculation of occurence density (niche z)
#'
#' z1 <- niche_density(scores.bkg, scores.bkg,
#'                             scores.sp1, R = 100)
#' z2 <- niche_density(scores.bkg, scores.bkg,
#'                             scores.sp2, R = 100)
#'
#' plot(z1$z.uncor)
#' points(scores.sp1, pch = 21, bg = "green")
#'
#' plot(z2$z.uncor)
#' points(scores.sp2, pch = 21, bg = "red")
#'
#' plot_niche_dynamics(z1, z2)
#' points(scores.sp1, pch = 21, bg = "green")
#' points(scores.sp2, pch = 21, bg = "red")
#' niche_overlap(z1,z2 ,cor = TRUE)
#'
#' ##############################
#' ## dynamic indices in space ##
#' ##############################
#'
#' geozS <- niche_dynamics_geo(z1, z2, proj=0, env)
#'
#' plot(geozS, col = c("grey", "green", "red", "blue"),
#'      legend = FALSE)
#' points(xy.sp1, bg = "green", pch = 21)
#' points(xy.sp2, bg = "red", pch = 21)
#' }
#' @export ecospat.niche.dynIndexProjGeo
ecospat.niche.dynIndexProjGeo <- function(z1, z2, proj=0, env) {
  zRast <- z1$w + 2*z2$w
  #0: outside of both niches
  #1: only in z1 niche-> unfilling
  #2: only in z2 niche-> expansion
  #3: in both z1 and z2 niches -> stability

  ## We need **all** the cells from the env raster, even the NA ones. Those
  ## are not present in z1$glob or z2$glob, so we need the original env
  ## SpatRaster.

  ## all env cells:
  envVals <- terra::values(env)[,1]

  ## index values for the non-NA cells:
  if(proj==0){ zCats <- terra::extract(zRast, z1$glob)[,1]}
  if(proj==1){ zCats <- terra::extract(zRast, z1$glob1)[,1]}
  if(proj==2){ zCats <- terra::extract(zRast, z2$glob1)[,1]}

  ## add index values to the non-NA cells:
  envVals[!is.na(envVals)] <- zCats
  
  ## create grid (without using values() which triggers namespace conflicts)

  zCatRast<-terra::rast(matrix(envVals, nrow=nrow(env[[1]]), ncol=ncol(env[[1]]),byrow = TRUE),
                        extent = terra::ext(env))
  
  return(zCatRast)
}
