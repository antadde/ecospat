## Written by Olivier Broennimann and Blaise Petitpierre. Departement of Ecology and Evolution (DEE).
## University of Lausanne. Switzerland. April 2012.
##
## DESCRIPTION
##
## functions to perform measures of niche overlap and niche equivalency/similarity tests as described in Broennimann et al. (submitted)
##
## list of functions:
##
## ecospat.kd(x,ext,R = 100,th = 0 ,env.mask = c(),method = 'adehabitat')
## wrapper function to draw smoothed densities in the environmental space using different methods
## x = environmental  scores (along one or two dimension)
## ext = extent along the environmental score. Vector including corresponding to c(xmin, xmax, ymin, ymax). The y component is optional.
## th = percentile threshold used to delineate the niche. 0 means that all occurences are included within the niche. 0.05 means that 95 % of the distribution is included within the niche.
## env.mask = SpatRaster of vector containing the environmental background densities
## method = method used to draw the kernel density distribution. By default, 'adehabitat' uses kernelUD from the library adehabitatHR but you can set it to 'ks' to use the the algorithm from the ks library
## extend.extent = vector with extention values of the window size (see details)
##
## grid.clim.dyn(glob,glob1,sp,R,th.sp,th.env)
## use the scores of an ordination (or SDM predictions) and create a grid z of RxR pixels
## (or a vector of R pixels when using scores of dimension 1 or SDM predictions) with occurrence densities
## Only scores of one, or two dimensions can be used
## sp= scores for the occurrences of the species in the ordination, glob = scores for the whole studies areas, glob 1 = scores for the range of sp
## R= resolution of the grid, th.sp=quantile of species densitie at species occurences used as a threshold to exclude low species density values,
## th.env=The quantile used to delimit a threshold to exclude low environmental density values of the study area.
## geomask= a geographical mask to delimit the background extent if the analysis takes place in the geographical space. It can be a SpatialPolygon or a SpatRaster object. Note that the CRS should be the same as the one used for the points.
## kernel.method = method used to estimate the the kernel density. The initial and original method is 'adehabitat', while 'ks' has been recently implemented for future developments in multidimensional space
##
## dynamic.index(z1,z2,intersection=NA)
## calculate niche expansion, stability and unfilling
## z1 : gridclim object for the native distribution
## z2 : gridclim object for the invaded range
## intersection : quantile of the environmental density used to remove marginal climates.
## If intersection = NA, analysis is performed on the whole environmental extent (native and invaded)
## If intersection = 0, analysis is performed at the intersection between native and invaded range
## If intersection = 0.05, analysis is performed at the intersection of the 5th quantile of both native and invaded environmental densities
## etc...
##
## plot.niche.dyn(z1,z2,quant,title,interest,colz1,colz2,colinter,colZ1=,colZ2=)
## plot niche categories and species density
## z1 : gridclim object for the native distribution
## z2 : gridclim object for the invaded range
## quant : quantile of the environmental density used to delimit marginal climates.
## title : title of the figure
## interest : choose which density to plot. If interest = 0, plot no densitiy, if interest=1 plot native density, if interest=2 plot invasive density
## colz1 : color used to depict unfilling area
## colz2 : color used to depict expansion area
## colinter : color used to depict overlap area
## colZ1 : color used to delimit the native extent
## colZ2 : color used to delimit the invaded extent
##
## ecospat.shift.centroids(sp1,sp2,clim1,clim2)
## draw arrows linking the centroid of the native and inasive distribution (continuous line) and between native and invaded extent (dashed line)
## sp1 : scores of the species native distribution along the the 2 first axes of the PCA
## sp2 : scores of the species invasive distribution along the the 2 first axes of the PCA
## clim1 : scores of the entire native extent along the the 2 first axes of the PCA
## clim2 : scores of the entire invaded extent along the the 2 first axes of the PCA
##
## ecospat.margin
## Shows the limit of the niche in the environmental space
## z : object resulting form the ecospat.grid.clim.dyn function
## th : percentile threshold used to delineate the niche. 0 means that all occurrences are included within the niche. 0.05 means that 95 % of the distribution is included within the niche.
## kern.method : method used to draw the kernel density distribution. By default, 'adehabitat' uses kernelUD from the library adehabitatHR but you can set it to 'ks' to use the the algorithm from the ks library
## bootstrap : bootstrap approach to estimate the limite of the niche. The occurrences are resampled and the niche margin is drawn for each resampling
## bootstrap.rep : number of resamplings if the boostrap is selected. 100 is a minimum, 1000 would be better
## bootstrap.ncore = number of cores to use for parallelization if the boostrap estimation is selected
## it returns 3 objects
## niche.density : a SpatRaster of the niche density
## niche.envelope : a SpatRaster of the niche envelope in the environmental space. If boostrap is selected, it shows the percentages of confidence of the margin.
## niche.contour : a SpatialLine object delineating the contour of the niche. If bootstrap is selected, it represents the contour if the 95% confidence interval


##################################################################################################

ecospat.kd <- function(x, ext, R = 100, th = 0, env.mask = c(),
                       method = "adehabitat") {
  if (method == "adehabitat") {
    if (ncol(x) == 2) {
      xr <- data.frame(cbind(
        (x[, 1] - ext[1]) / abs(ext[2] - ext[1]),
        (x[, 2] - ext[3]) / abs(ext[4] - ext[3])
      )) # data preparation
      mask <- adehabitatMA::ascgen(sp::SpatialPoints(cbind((0:(R)) / R, (0:(R) / R))),
                                   nrcol = R - 2, count = FALSE
      ) # data preparation
      x.dens <- adehabitatHR::kernelUD(sp::SpatialPoints(xr[, 1:2]),
                                       h = "href", grid = mask,
                                       kern = "bivnorm"
      ) # calculate the density of occurrences in a grid of RxR pixels along the score gradients
      x.dens <- terra::rast(
        matrix(x.dens$ud,nrow = R)
      )
      terra::ext(x.dens)<-c(
        xmin = ext[1], 
        xmax = ext[2], 
        ymin = ext[3],
        ymax = ext[4]
      )
      if (!is.null(th)) {
        th.value <- quantile(terra::extract(x.dens, x)[,1], th)
        x.dens[x.dens < th.value] <- 0
      }
      if (!is.null(env.mask)) {
        x.dens <- x.dens * env.mask
      }
    } else if (ncol(x) == 1) {
      xr <- seq(from = min(ext), to = max(ext), length.out = R) # breaks on score gradient 1
      x.dens <- density(x[, 1],
                        kernel = "gaussian", from = min(xr), to = max(xr),
                        n = R, cut = 0
      ) # calculate the density of occurrences in a vector of R pixels along the score gradient
      # using a gaussian kernel density function, with R bins.
      if (!is.null(env.mask)) {
        x.dens$y <- x.dens$y * env.mask
      }
      if (!is.null(th)) {
        xr <- sapply(x, findInterval, x.dens$x)
        th.value <- quantile(x.dens$y[xr], th)
        sprm <- which(x.dens$y < th.value)
        x.dens$y[sprm] <- 0 # remove infinitesimally small number generated by kernel density function
      }
    }
  }
  
  if (method == "ks") {
    if (ncol(x) == 2) {
      x.dens <- ks::kde(x,
                        xmin = ext[c(1, 3)],
                        xmax = ext[c(2, 4)], gridsize = c(R, R)
      )
      x.dens <- terra::flip(terra::t(terra::rast(x.dens$estimate)), direction = "vertical")
      terra::ext(x.dens) <- c(
        xmin = ext[1], xmax = ext[2], ymin = ext[3],
        ymax = ext[4]
      )
      if (!is.null(th)) {
        th.value <- quantile(terra::extract(x.dens, x)[,1], th)
        x.dens[x.dens < th.value] <- 0
      }
      if (!is.null(env.mask)) {
        x.dens <- x.dens * env.mask
      }
    } else if (ncol(x) == 1) {
      x.dens <- ks::kde(x,
                        xmin = min(ext),
                        xmax = max(ext), gridsize = c(R, R)
      )
      x.dens$y <- x.dens$estimate
      x.dens$x <- x.dens$eval.points
      if (!is.null(env.mask)) {
        x.dens$y <- x.dens$y * env.mask
      }
      if (!is.null(th)) {
        xr <- sapply(x, findInterval, x.dens$x)
        th.value <- quantile(x.dens$y[xr], th)
        sprm <- which(x.dens$y < th.value)
        x.dens$y[sprm] <- 0 # remove infinitesimally small number generated by kernel density function
      }
    }
  }
  
  return(x.dens)
}


##################################################################################################
#' @name niche_density
#' @usage niche_density(
#'   glob,
#'   glob1,
#'   sp,
#'   R = 100,
#'   th.sp = 0,
#'   th.env = 0,
#'   geomask = NULL,
#'   kernel.method = "adehabitat",
#'   extend.extent = c(0, 0, 0, 0)
#' )
#'
#' ecospat.grid.clim.dyn(
#'   glob,
#'   glob1,
#'   sp,
#'   R = 100,
#'   th.sp = 0,
#'   th.env = 0,
#'   geomask = NULL,
#'   kernel.method = "adehabitat",
#'   extend.extent = c(0, 0, 0, 0)
#' )
#' @title Dynamic Occurrence Densities Grid
#' @description Create a grid with occurrence densities along one or two gridded environmental gradients.
#' @param glob A two-column dataframe (or a vector) of the environmental values (in column) for background pixels of the whole study area (in row).
#' @param glob1 A two-column dataframe (or a vector) of the environmental values (in column) for the background pixels of the species (in row).
#' @param sp A two-column dataframe (or a vector) of the environmental values (in column) for the occurrences of the species (in row).
#' @param R The resolution of the grid.
#' @param th.sp The quantile used to delimit a threshold to exclude low species density values.
#' @param th.env The quantile used to delimit a threshold to exclude low environmental density values of the study area.
#' @param geomask A geographical mask to delimit the background extent if the analysis takes place in the geographical space.It can be a SpatialPolygon or a SpatRaster object. Note that the CRS should be the same as the one used for the points.
#' @param kernel.method Method used to estimate the the kernel density. Currently, there are two methods: by default, it is the methode from 'adehabitat'. Method from the library 'ks' is also available.
#' @param extend.extent Vector with extention values of the window size (see details).
#' @details Using the scores of an ordination (or SDM prediction), create a grid z of RxR pixels (or a vector of R pixels when using scores of dimension 1 or SDM predictions) with occurrence densities. Only scores of one, or two dimensions can be used.
#' \code{th.sp} is the quantile of the distribution of species density at occurrence sites.
#' For example, if \code{th.sp} is set to 0.05, the species niche is drawn by including 95 percent of the species occurrences, removing the more marginal populations.
#' Similarly, \code{th.env} is the quantile of the distribution of the environmental density at all sites of the study area.
#' If \code{th.env} is set to 0.05, the delineation of the study area in the environmental space includes 95 percent  of the study area, removing the more marginal sites of the study area.
#' By default, these thresholds are set to 0 but can be modified, depending on the importance of some marginal sites in the delineation of the species niche and/or the study area in the environmnental space. It is recommended to check if the shape of the delineated niche and study area corresponds to the shape of the plot of the PCA scores (or any other ordination techniques used to set the environmental space).
#' Visualisation of the gridded environmental space can be done through the functions \code{\link[ecospat]{plot_niche_density}} or \code{\link[ecospat]{plot_niche_dynamics}}
#' If you encounter a problem during your analyses, please first read the FAQ section of "Niche overlap" in the "Tools"" tab of \url{https://www.unil.ch/ecospat/home/menuguid/ecospat-resources.html}
#' The argument \code{geomask} can be a SpatialPolygon or a SpatRaster object.
#' Note that the CRS should be the same as the one used for the points.
#'
#' The parameter \code{extend.extent} allows modifying the extent of the grid. By default, the window covers from the minimum to the maximum value of the environmental values present in the study area. The vector \code{extend.extent} indicates how much you want to shift the x-minimal, x-maximal, y-minimal and y-maximal values respectively.
#' @returns A grid z of RxR pixels (or a vector of R pixels) with z.uncor being the density of occurrence of the species, and z.cor the occupancy of the environment by the species (density of occurrences divided by the desinty of environment in the study area.
#' @author Olivier Broennimann \email{olivier.broennimann@unil.ch} and Blaise Petitpierre \email{bpetitpierre@gmail.com}
#' @references Broennimann, O., M.C. Fitzpatrick, P.B. Pearman, B. Petitpierre, L. Pellissier, N.G. Yoccoz, W. Thuiller, M.J. Fortin, C. Randin, N.E. Zimmermann, C.H. Graham and A. Guisan. 2012. Measuring ecological niche overlap from occurrence and spatial environmental data. \emph{Global Ecology and Biogeography}, \bold{21}:481-497.
#'
#'
#' Petitpierre, B., C. Kueffer, O. Broennimann, C. Randin, C. Daehler and A. Guisan. 2012. Climatic niche shifts are rare among terrestrial plant invaders. \emph{Science}, \bold{335}:1344-1348.
#' @seealso \code{\link{plot_niche_dynamics}}
#' @examples \donttest{
#'
#' library(ade4)
#' library(terra)
#'
#' data(ecospat_test_niche)
#' data(ecospat_test_data)
#'
#' spp <- ecospat_test_niche
#' clim <- ecospat_test_data[2:8]
#'
#' occ.sp_test <- na.exclude(sample_envar(
#'   dfsp = spp, colspxy = 2:3, colspkept = 1:3, dfvar = clim,
#'   colvarxy = 1:2, colvar = "all", resolution = 25
#' ))
#'
#' occ.sp <- cbind(occ.sp_test, spp[, 4]) # add species names
#'
#' # list of species
#' sp.list <- levels(occ.sp[, 1])
#' sp.nbocc <- c()
#'
#' for (i in 1:length(sp.list)) {
#'   sp.nbocc <- c(sp.nbocc, length(which(occ.sp[, 1] == sp.list[i])))
#' }
#' # calculate the nb of occurences per species
#'
#' sp.list <- sp.list[sp.nbocc > 4] # remove species with less than 5 occurences
#' nb.sp <- length(sp.list) # nb of species
#' ls()
#' # selection of variables to include in the analyses
#' # try with all and then try only worldclim Variables
#' Xvar <- c(3:7)
#' nvar <- length(Xvar)
#'
#' # number of interation for the tests of equivalency and similarity
#' iterations <- 100
#' # resolution of the gridding of the climate space
#' R <- 100
#' #################################### PCA-ENVIRONMENT ##################################
#' data <- rbind(occ.sp[, Xvar + 1], clim[, Xvar])
#' w <- c(rep(0, nrow(occ.sp)), rep(1, nrow(clim)))
#' library(ade4)
#' pca.cal <- ade4::dudi.pca(data, row.w = w, center = TRUE, scale = TRUE, scannf = FALSE, nf = 2)
#'
#' ####### selection of species ######
#' sp.list
#' sp.combn <- combn(1:2, 2)
#'
#' for (i in 1:ncol(sp.combn)) {
#'   row.sp1 <- which(occ.sp[, 1] == sp.list[sp.combn[1, i]]) # rows in data corresponding to sp1
#'   row.sp2 <- which(occ.sp[, 1] == sp.list[sp.combn[2, i]]) # rows in data corresponding to sp2
#'   name.sp1 <- sp.list[sp.combn[1, i]]
#'   name.sp2 <- sp.list[sp.combn[2, i]]
#'   # predict the scores on the axes
#'   scores.clim <- pca.cal$li[(nrow(occ.sp) + 1):nrow(data), ] # scores for global climate
#'   scores.sp1 <- pca.cal$li[row.sp1, ] # scores for sp1
#'   scores.sp2 <- pca.cal$li[row.sp2, ] # scores for sp2
#' }
#' # calculation of occurence density and test of niche equivalency and similarity
#' # with the default kernel method
#' z1 <- niche_density(scores.clim, scores.clim, scores.sp1, R = 100)
#' z2 <- niche_density(scores.clim, scores.clim, scores.sp2, R = 100)
#'
#' # calculation of occurence density and test of niche equivalency and similarity
#' # with the ks kernel method
#' z1.kde <- niche_density(scores.clim, scores.clim, scores.sp1, R = 100, kernel.method = "ks")
#' z2.kde <- niche_density(scores.clim, scores.clim, scores.sp2, R = 100, kernel.method = "ks")
#'
#' par(mfrow = c(2, 2))
#' plot(z1$z.uncor, main = "Sp1 with default kernel")
#' plot(z1.kde$z.uncor, main = "Sp1 with KS kernel")
#' plot(z2$z.uncor, main = "Sp2 with default kernel")
#' plot(z2.kde$z.uncor, main = "Sp2 with KS kernel")
#'
#' z1.ext <- niche_density(scores.clim, scores.clim, scores.sp1, R = 100,
#'   extend.extent = c(0,1,0,0))
#'
#' par(mfrow = c(1, 2))
#' plot(z1$z.uncor, main = "Sp1 with default extent")
#' plot(z1.ext$z.uncor, main = "Sp1 with extended extent")
#' }
#' @export ecospat.grid.clim.dyn
ecospat.grid.clim.dyn <- function(glob, glob1, sp, R = 100, th.sp = 0,
                                  th.env = 0, geomask = NULL,
                                  kernel.method = "adehabitat",
                                  extend.extent = c(0, 0, 0, 0)) {
  if (is.null(kernel.method) | (kernel.method != "ks" & kernel.method != "adehabitat")) {
    stop("supply a kernel method ('adehabitat' or 'ks')")
  }
  
  glob <- as.matrix(glob)
  glob1 <- as.matrix(glob1)
  sp <- as.matrix(sp)
  l <- list()
  
  if (ncol(glob) > 2) {
    stop("cannot calculate overlap with more than two axes")
  }
  
  if (ncol(glob) == 1) {
    # if scores in one dimension (e.g. LDA,SDM predictions,...)
    xmin <- min(glob[, 1]) + extend.extent[1]
    xmax <- max(glob[, 1]) + extend.extent[2]
    glob1.dens <- ecospat.kd(x = glob1, ext = c(xmin, xmax), method = kernel.method, th = th.env, R = R)
    sp.dens <- ecospat.kd(
      x = sp, ext = c(xmin, xmax), method = kernel.method, th = th.sp, R = R,
      env.mask = glob1.dens$y > 0
    )
    x <- sp.dens$x
    y <- sp.dens$y
    z <- sp.dens$y * nrow(sp) / sum(sp.dens$y) # rescale density to the number of occurrences in sp, ie. number of occurrence/pixel
    Z <- glob1.dens$y * nrow(glob) / sum(glob1.dens$y) # rescale density to the number of sites in glob1
    z.uncor <- z / max(z) # rescale between [0:1] for comparison with other species
    z.cor <- z / Z # correct for environment prevalence
    z.cor[is.na(z.cor)] <- 0 # remove n/0 situations
    z.cor[z.cor == "Inf"] <- 0 # remove 0/0 situations
    z.cor <- z.cor / max(z.cor) # rescale between [0:1] for comparison with other species
  }
  
  if (ncol(glob) == 2) {
    # if scores in two dimensions (e.g. PCA)
    xmin <- apply(glob, 2, min, na.rm = T)
    xmax <- apply(glob, 2, max, na.rm = T)
    ext <- c(xmin[1], xmax[1], xmin[2], xmax[2]) + extend.extent
    
    glob1.dens <- ecospat.kd(x = glob1, ext = ext, method = kernel.method, th = th.env, R = R)
    if (!is.null(geomask)) {
      terra::crs(geomask) <- NA
      glob1.dens <- terra::mask(glob1.dens, geomask, updatevalue = 0) # Geographical mask in the case if the analysis takes place in the geographical space
    }
    sp.dens <- ecospat.kd(
      x = sp, ext = ext, method = kernel.method, th = th.sp, R =R,
      env.mask = glob1.dens > 0
    )
    
    x <- seq(from = ext[1], to = ext[2], length.out = R)
    y <- seq(from = ext[3], to = ext[4], length.out = R)
    l$y <- y
    Z <- glob1.dens * nrow(glob1) / terra::global(glob1.dens, "sum")$sum # rescale density to the number of occurrences in sp, ie. number of occurrence/pixel
    z <- sp.dens * nrow(sp) / terra::global(sp.dens, "sum")$sum  # rescale density to the number of occurrences in sp, ie. number of occurrence/pixel
    z.uncor <- z / terra::global(z, "max")$max
    z.cor <- z / Z # correct for environment prevalence
    z.cor[is.na(z.cor)] <- 0 # remove n/0 situations
    z.cor <- z.cor / terra::global(z.cor, "max")$max
  }
  
  w <- z.uncor # niche envelope
  w[w > 0] <- 1
  l$x <- x
  l$z <- z
  l$z.uncor <- z.uncor
  l$z.cor <- z.cor
  l$Z <- Z
  l$glob <- glob
  l$glob1 <- glob1
  l$sp <- sp
  l$w <- w
  
  return(l)
}
##################################################################################################

#' @name plot_niche_dynamics
#' @usage plot_niche_dynamics(
#'   z1,
#'   z2,
#'   intersection = 0,
#'   title = "",
#'   name.axis1 = "Axis 1",
#'   name.axis2 = "Axis 2",
#'   interest = 1,
#'   col.abn = "lightgreen",
#'   col.unf = "green",
#'   col.exp = "red",
#'   col.stab = "blue",
#'   col.pio = "pink",
#'   col.NA = "grey",
#'   colZ1 = "green3",
#'   colZ2 = "red3",
#'   transparency = 70,
#'   ...
#' )
#'
#' ecospat.plot.niche.dyn(
#'   z1,
#'   z2,
#'   intersection = 0,
#'   title = "",
#'   name.axis1 = "Axis 1",
#'   name.axis2 = "Axis 2",
#'   interest = 1,
#'   col.abn = "lightgreen",
#'   col.unf = "green",
#'   col.exp = "red",
#'   col.stab = "blue",
#'   col.pio = "pink",
#'   col.NA = "grey",
#'   colZ1 = "green3",
#'   colZ2 = "red3",
#'   transparency = 70,
#'   ...
#' )
#' @title Plot of categories of Niche dynamics and Species Density
#' @description Plot niche categories of niche dynamics between two species densities created by \code{niche_density}.
#' @param z1 A gridclim object for the native distribution.
#' @param z2 A gridclim object for the invaded range.
#' @param intersection The quantile of the environmental density used to delimit marginal climates.
#'   If \code{intersection=0}, the analysis is performed at the intersection between native and invaded range.
#'   If \code{intersection=0.05}, the analysis is performed at the intersection of the 5th quantile of both native and invaded environmental densities
#' @param title The title of the plot.
#' @param name.axis1 A label for the first axis.
#' @param name.axis2 A label for the second axis
#' @param interest Choose which density to plot: if \code{interest=1}, plot native density, if \code{interest=2}, plot invasive density.
#' @param col.abn The color used to depict the abandonment niche.
#' @param col.unf The color used to depict the unfilling niche.
#' @param col.exp The color used to depict the expansion niche.
#' @param col.stab The color used to depict the stability niche.
#' @param col.pio The color used to depict the pioneering niche.
#' @param col.NA The color used to depict the environments outside of both niches.
#' @param colZ1 The color used to delimit the native extent.
#' @param colZ2 The color used to delimit the invaded extent.
#' @param transparency A value between 0 and 100 to set the transparency level of the niche categories
#' @param ... Additional arguments are ignored.
#' @details Using the default colors, the plot will show the niche stability in blue, niche expansion in red, and niche unfilling in green.
#' The solid contour line indicates the extent of environmental conditions that exists in the native and invaded ranges;
#' the dotted contour line indicates the quantile indicated by the \code{quant} argument.
#' The densities of occurrences are displayed using gray shading. This shading shows occurences in the native or
#' invaded range only, as determined by the value of the \code{interest} argument.
#' @author Blaise Petitpierre \email{bpetitpierre@gmail.com}
#' @export ecospat.plot.niche.dyn
ecospat.plot.niche.dyn <- function(z1, z2, intersection=0, title = "", name.axis1 = "Axis 1",
                                   name.axis2 = "Axis 2", interest = 1, 
                                   col.abn = "lightgreen", col.unf = "green",
                                   col.exp = "red", col.stab = "blue", 
                                   col.pio = "pink", col.NA = "grey",
                                   colZ1 = "green3", colZ2 = "red3", transparency = 70,...) {
  
  t_col <- function(color, percent = 50, name = NULL) {
    ## Get RGB values for named color
    rgb.val <- col2rgb(color)
    
    ## Make new color using input color as base and alpha set by transparency
    t.col <- rgb(rgb.val[1], rgb.val[2], rgb.val[3],
                 alpha = (100 - percent) * 255 / 100,
                 names = name,
                 maxColorValue = 255)
  }
  
  col.abn = t_col(col.abn,transparency)
  col.unf = t_col(col.unf,transparency)
  col.exp = t_col(col.exp,transparency)
  col.stab = t_col(col.stab,transparency)
  col.pio = t_col(col.pio,transparency)
  col.NA = t_col(col.NA,transparency)
  
  cat <- ecospat.niche.dyn.index(z1, z2, intersection)$dyn

  if (is.null(z1$y)) {
    R <- length(z1$x)
    x <- z1$x
    xx <- sort(rep(1:length(x), 2))
    
    y1 <- z1$z.uncor / max(z1$z.uncor)
    Y1 <- z1$Z / max(z1$Z)
    if (intersection > 0) {
      Y1.quant <- quantile(as.matrix(z1$Z)[which(as.matrix(z1$Z) > 0)], probs = seq(0, 1, intersection))[2] / max(as.matrix(z1$Z))
    } else {
      Y1.quant <- 0
    }
    Y1.quant <- Y1 - Y1.quant
    Y1.quant[Y1.quant < 0] <- 0
    yy1 <- sort(rep(1:length(y1), 2))[-c(1:2, length(y1) * 2)]
    YY1 <- sort(rep(1:length(Y1), 2))[-c(1:2, length(Y1) * 2)]
    
    y2 <- z2$z.uncor / max(z2$z.uncor)
    Y2 <- z2$Z / max(z2$Z)
    if (intersection > 0) {
      Y2.quant <- quantile(as.matrix(z2$Z)[which(as.matrix(z2$Z) > 0)], probs = seq(0, 1, intersection))[2] / max(as.matrix(z2$Z))
    } else {
      Y2.quant <- 0
    }
    Y2.quant <- Y2 - Y2.quant
    Y2.quant[Y2.quant < 0] <- 0
    yy2 <- sort(rep(1:length(y2), 2))[-c(1:2, length(y2) * 2)]
    YY2 <- sort(rep(1:length(Y2), 2))[-c(1:2, length(Y2) * 2)]
    
    plot(x, y1, type = "n", xlab = name.axis1, ylab = "density of occurrences",
         main = title)
    polygon(x[xx], c(0, y1[yy1], 0, 0), col = col.unf, border = 0)
    polygon(x[xx], c(0, y2[yy2], 0, 0), col = col.exp, border = 0)
    polygon(x[xx], c(
      0, apply(cbind(y2[yy2], y1[yy1]), 1, min, na.exclude = TRUE),
      0, 0
    ), col = col.stab, border = 0)
    lines(x[xx], c(0, Y2.quant[YY2], 0, 0), col = colZ2, lty = "dashed")
    lines(x[xx], c(0, Y1.quant[YY1], 0, 0), col = colZ1, lty = "dashed")
    lines(x[xx], c(0, Y2[YY2], 0, 0), col = colZ2)
    lines(x[xx], c(0, Y1[YY1], 0, 0), col = colZ1)
    segments(x0 = min(x[xx]), y0 = 0, x1 = max(x[xx]), y1 = 0, col = "white")

    seg.cat <- function(inter, cat, col.abn, col.unf, col.stab,
                        col.exp,col.pio, col.NA) {
      if (inter[3] == 0) {
        my.col <- 0
      }
      if (inter[3] == 1) {
        my.col <- col.abn
      }
      if (inter[3] == 2) {
        my.col <- col.unf
      }
      if (inter[3] == 3) {
        my.col <- col.stab
      }      
      if (inter[3] == 4) {
        my.col <- col.exp
      }
      if (inter[3] == 5) {
        my.col <- col.pio
      }
      if (inter[3] == 6) {
        my.col <- col.NA
      }
      segments(
        x0 = inter[1], y0 = -0.01, y1 = -0.01, x1 = inter[2],
        col = my.col, lwd = 4, lty = 2
      )
    }
    inter <- cbind(z1$x[-length(z1$x)], z1$x[-1], cat[-1][])
    apply(inter, 1, seg.cat, col.unf = col.unf, col.exp = col.exp, 
          col.stab= col.stab, col.pio = col.pio, col.abn = col.abn,
          col.NA = col.NA)
  }
  
  if (!is.null(z1$y)) {
    # assign the correct color to each category of the niche
    col_category<-c("#FFFFFF", col.abn, col.unf, 
                    col.stab,col.exp, col.pio, col.NA)[sort(1+(unique(terra::values(cat))))]
    
    if (interest == 1) {
      terra::plot(z1$z.uncor,col=gray(100:0 / 100),legend=FALSE, xlab = name.axis1, 
           ylab = name.axis2,mar = c(3.1,3.1,2.1,3.1))      
    }
    if (interest == 2) {
      terra::plot(z2$z.uncor,col=gray(100:0 / 100),legend=FALSE,xlab = name.axis1, 
           ylab = name.axis2,mar = c(3.1,3.1,2.1,3.1))
    }
    if (interest == 0){
      terra::plot(cat,col=col_category, 
                  legend=FALSE, box = TRUE,xlab = name.axis1, 
                  ylab = name.axis2,mar = c(3.1,3.1,2.1,3.1))
    }else{
      terra::plot(cat,col=col_category, 
                  add = TRUE,legend=FALSE, box = TRUE)
    }
    
    title(title)
    terra::contour(
      z1$Z, add = TRUE, levels = quantile(z1$Z[z1$Z > 0], c(0, intersection)),
      drawlabels = FALSE, lty = c(1, 2), col = colZ1
    )
    terra::contour(
      z2$Z, add = TRUE, levels = quantile(z2$Z[z2$Z > 0], c(0, intersection)),
      drawlabels = FALSE, lty = c(1, 2), col = colZ2
    )
  }
}

##################################################################################################

#' @name shift_centroids
#' @usage shift_centroids(sp1, sp2, clim1, clim2, col = "red")
#'
#' ecospat.shift.centroids(sp1, sp2, clim1, clim2, col = "red")
#' @title Draw Centroid Arrows
#' @description Draw arrows linking the centroid of the native and exotic (non-native) distribution (continuous line) and between native and invaded extent (dashed line).
#' @param sp1 The scores of the species native distribution along the the two first axes of the PCA.
#' @param sp2 The scores of the species invasive distribution along the the two first axes of the PCA.
#' @param clim1 The scores of the entire native extent along the the two first axes of the PCA.
#' @param clim2 The scores of the entire invaded extent along the the two first axes of the PCA.
#' @param col Colour of the arrow.
#' @details Allows to visualize the shift of the niche centroids of the species and the centroids of the climatic conditions in the study area. To compare invasive species niche, the arrow links the centroid of the native and inasive distribution (continuous line) and between native and invaded extent (dashed line).
#' @returns Arrow on the overlap test plot
#' @author Blaise Petitpierre \email{bpetitpierre@gmail.com}
#' @export ecospat.shift.centroids
ecospat.shift.centroids <- function(sp1, sp2, clim1, clim2, col = "red") {
  if (ncol(as.matrix(sp1)) == 2) {
    arrows(median(sp1[, 1]), median(sp1[, 2]), median(sp2[, 1]), median(sp2[
      ,
      2
    ]), col = col, lwd = 2, length = 0.1)
    arrows(median(clim1[, 1]), median(clim1[, 2]), median(clim2[, 1]),
           median(clim2[, 2]),
           lty = "11", col = col, lwd = 2, length = 0.1
    )
  } else {
    arrows(median(sp1), 0.025, median(sp2), 0.025,
           col = col, lwd = 2,
           length = 0.1
    )
    arrows(median(clim1), -0.025, median(clim2), -0.025,
           lty = "11", col = col,
           lwd = 2, length = 0.1
    )
  }
}

##################################################################################################

#' @name niche_dynamics
#' @usage niche_dynamics(z1, z2, intersection = 0)
#'
#' ecospat.niche.dyn.index(z1, z2, intersection = 0)
#' @title Niche Pioneering, Expansion, Stability, Unfilling and Abandonment
#' @description Calculate niche Pioneering, Expansion, Stability, Unfilling and Abandonment.
#' @param z1 A gridclim object for the native distribution.
#' @param z2 A gridclim object for the invaded range.
#' @param intersection The quantile of the environmental density used to remove marginal climates.
#'   If \code{intersection=0}, the analysis is performed at the intersection between native and invaded range.
#'   If \code{intersection=0.05}, the analysis is performed at the intersection of the 5th quantile of both native and invaded environmental densities.
#' @details The function allows to perform niche dynamics analyses between two species. Originally based on Expansion, Stability and Unfilling indices as proposed in Guisan et al. 2014, it now includes the quantification of categories of niche dynamics proposed by Atwater et al. 2018, where the Pioneering niche represents the part of the niche Expansion in the invaded range that corresponds to environments not present in the native range and the Abandonment niche the part of the Unfilling niche in the native range that corresponds to environments not present in the invaded range. If you encounter a problem during your analyses, please first read the FAQ section of "Niche overlap" in the "Tools"" tab of \url{https://www.unil.ch/ecospat/home/menuguid/ecospat-resources.html}
#' @returns A list of three objects: a rast object which classifies each pixels of the environmental space into Pioneering, Expansion, Stability, Unfilling or Abandonment Niche. A vector with the Expansion, Stability and Unfilling index values as proposed in Guisan et al. 2014. A vector with the count of pixels for each of the five niche dynamics categories.
#' @author Blaise Petitpierre \email{bpetitpierre@gmail.com}, Olivier Broennimann \email{olivier.broennimann@unil.ch}
#' @seealso \code{\link{niche_density}}
#' @references Guisan, A., Petitpierre, B., Broennimann, O., Daehler, C., Kueffer, C. 2014. Unifying niche shift studies: insights from biological invasions.
#' \emph{Trends in ecology and Ecolution}, \bold{29},260-269.
#'
#' Atwater, D.Z., Ervine, C. and Barney J.N. 2018. Climatic niche shifts are common in introduced plants. \emph{Nature ecology and Evolution}, \bold{2}, 34-43.
#' @export ecospat.niche.dyn.index
ecospat.niche.dyn.index <- function(z1, z2, intersection = 0) {
  w1.full <- as.matrix(z1$w) # native environmental distribution mask
  w2.full <- as.matrix(z2$w) # invaded environmental distribution mask
  glob1 <- as.matrix(z1$Z) # Native environmental extent densities
  glob2 <- as.matrix(z2$Z) # Invaded environmental extent densities
  
  if (intersection >0){
    quant.val.z1 <- quantile(glob1[glob1 > 0], probs = seq(0, 1, intersection))[2] # threshold do delimit native environmental mask
    quant.val.z2 <- quantile(glob2[glob2 > 0], probs = seq(0, 1, intersection))[2] # threshold do delimit native environmental mask
  }
  
  if (intersection == 0){
    quant.val.z1 <- 0
    quant.val.z2 <- 0
  }

  glob<- (glob1 > quant.val.z1) * (glob2 > quant.val.z2) # delimitation of the intersection between the native and invaded extents
  w1 <- w1.full * glob # Environmental native distribution at the intersection
  w2 <- w2.full * glob # Environmental invasive distribution at the intersection
  
  z.pio.cat <- (((glob2>quant.val.z2) - (glob1>quant.val.z1))==1) * (w2.full * (glob2 > quant.val.z2)) # categorizing pioneering pixels
  z.exp.cat <- 1*(((w1 + 2 * w2) / 2)==1)# categorizing expansion pixels ## replace as.numeric with 1* because error with niche similarity test
  z.stable.cat <- 1*((w1 + 2 * w2)==3) # categorizing stable pixels
  z.unf.cat <- 1*((w1 + 2 * w2) == 1)# categorizing unfilling pixels 
  z.abn.cat <- (((glob1>quant.val.z1) - (glob2>quant.val.z2))==1) * (w1.full * (glob1 > quant.val.z1))# categorizing abandonment pixels
  z.na.cat<- ((w1.full + w2.full)>0) - 
   ((z.pio.cat + z.exp.cat + z.stable.cat + z.unf.cat + z.abn.cat)>0)# categorizing pixels in non-analog environment

  obs.pio <- as.matrix(z2$z.uncor) * as.matrix(z.pio.cat) # density correction
  obs.exp <- as.matrix(z2$z.uncor) * as.matrix(z.exp.cat) # density correction
  obs.stab <- as.matrix(z2$z.uncor) * as.matrix(z.stable.cat) # density correction
  obs.unf <- as.matrix(z1$z.uncor) * as.matrix(z.unf.cat) # density correction
  obs.abn <- as.matrix(z1$z.uncor) * as.matrix(z.abn.cat) # density correction
  
  dyn <- z.abn.cat+ (2 * z.unf.cat) + (3 * z.stable.cat) + (4 * z.exp.cat) +
    (5 * z.pio.cat) 
  dyn[z.na.cat[]==1] <- 6
  
  if (!is.null(z1$y)) {
    dyn <- terra::rast(matrix(dyn,nrow = dim(z1$w)[1],ncol=dim(z1$w)[2],byrow = TRUE))
    terra::ext(dyn) <- terra::ext(c(
      min(z2$x),
      max(z2$x),
      min(z2$y),
      max(z2$y)
    ))
  } # draw matrix with 5 categories of niche dynamic
  expansion.index.w <- sum(obs.exp) / sum(obs.stab + obs.exp) # expansion
  stability.index.w <- sum(obs.stab) / sum(obs.stab + obs.exp) # stability
  unfilling.index.w <- sum(obs.unf) / sum(obs.unf + (z.stable.cat *as.matrix(z1$z.uncor))) # unfilling
  expansion.index.w[is.nan(expansion.index.w)]<-0 # correction for 0/0
  stability.index.w[is.nan(stability.index.w)]<-0 # correction for 0/0
  unfilling.index.w[is.nan(unfilling.index.w)]<-0 # correction for 0/0
  # quantify niche categories
  z2_only_NA<-sum(obs.pio)
  z2_only_A<-sum(obs.exp)
  z2_z1<-sum(obs.stab)
  z1_only_NA<-sum(obs.abn)
  z1_only_A<-sum(obs.unf)
  z1_z2<-sum(as.matrix(z1$z.uncor) * as.matrix(z.stable.cat))
  #fill the list of objects
  part <- list()
  part$dyn <- dyn
  part$dynamic.index.w <- c(expansion.index.w, stability.index.w, unfilling.index.w)
  names(part$dynamic.index.w) <- c("expansion", "stability", "unfilling")
  part$category_quantity <- c(z2_only_NA, z2_only_A, z2_z1,
                              z1_only_NA, z1_only_A, z1_z2)
  names(part$category_quantity) <- c("z2_only_NA", "z2_only_A", "z2_z1",
                                     "z1_only_NA", "z1_only_A","z1_z2")
  return(part)
}

##################################################################################################

#' @name niche_margin
#' @usage niche_margin(
#'   z,
#'   th.quant = 0,
#'   kern.method = "adehabitat",
#'   bootstrap = FALSE,
#'   bootstrap.rep = 100,
#'   bootstrap.ncore = 1
#' )
#'
#' ecospat.margin(
#'   z,
#'   th.quant = 0,
#'   kern.method = "adehabitat",
#'   bootstrap = FALSE,
#'   bootstrap.rep = 100,
#'   bootstrap.ncore = 1
#' )
#' @title Delineation of the distribution's margin and its uncertainty
#' @description Estimate the margin of the distribution in the bi-dimensional environmental space based on bootstrapped kernel density estimation the percentage of the distribution included within the margin.
#' @param z object (list) resulting from the function \code{niche_density}
#' @param th.quant The quantile (between 0 and 1) used to delimit a threshold to exclude low species density values (see details)
#' @param kern.method Method used to draw the kernel density estimation. it can be "adehabitat" (default) or "ks"
#' @param bootstrap Boolean. If \code{TRUE}, a confidence interval based on bootstrap is estimated for the margin of the distribution
#' @param bootstrap.rep Number of resamplings if the boostrap is selected.
#' @param bootstrap.ncore Number of cores to use for parallelization if the boostrap estimation is selected.
#' @details \code{th.quant} is the quantile of the distribution of species density at occurrence sites.
#' For example, if \code{th.quant} is set to 0.05, the margin of the distribution is drawn by including 95 percent of the species occurrences, removing the more marginal populations. If \code{th.quant} is set to 0, the margin of the distribution is the minimal envelope including 100 percent of the species occurrences.
#' The bootstrap estimation of the margin allows representing the uncertainty around this margin. By default it returns a contour covering a 95 percents confidence interval (CI), but you can easily choose a custom CI.
#' @returns a list with $niche.envelope = a SpatRaster of the niche envelope including the distribution, $niche.contour = a SpatiaLine object of the margin, $niche.density = a SpatRaster of the niche density within the niche envelope.
#' @author Blaise Petitpierre \email{bpetitpierre@gmail.com}
#' @seealso \code{\link{plot_niche_dynamics}}
#' @examples \donttest{
#'
#' library(ade4)
#' library(terra)
#'
#' data(ecospat_test_data)
#'
#' sp1 <- ecospat_test_data[ecospat_test_data$Bromus_erectus == 1, 1:8] # species occurences
#' clim <- ecospat_test_data[4:8] # environment of the study area
#'
#' #################################### PCA-ENVIRONMENT ##################################
#' library(ade4)
#' pca.cal <- ade4::dudi.pca(clim, center = TRUE, scale = TRUE, scannf = FALSE, nf = 2)
#'
#' ####### projection of the species distribution into the environmental space ######
#' # predict the scores on the axes
#' scores.clim <- pca.cal$li # scores for global climate
#' scores.sp1 <- ade4::suprow(pca.cal, sp1[, 4:8])$li # scores for sp1
#'
#' z1 <- niche_density(scores.clim, scores.clim, scores.sp1, R = 100,
#'   extend.extent = c(0, 1, 0, 0))
#'
#' ####### estimate the margin ######
#' z1.margin <- niche_margin(z1, th.quant = 0, bootstrap = FALSE) # including all occurrences
#' z1.95margin <- niche_margin(z1, th.quant = 0.05,
#'   bootstrap = FALSE) # including 95 percent of the occurrences
#' z1.bootstrap.margin <- niche_margin(z1,th.quant = 0,
#'   bootstrap = TRUE, bootstrap.rep = 100) # bootstrap estimation of the niche limit
#'
#' ####### plot the margin and its uncertainty ######
#' plot(z1.margin$niche.density) # plot of the niche density
#' points(z1$sp) # with species occurences
#' lines(z1.margin$niche.contour) # limit of the margin if you include all the distribution
#' lines(z1.95margin$niche.contour, col = 2) # limit of the margin if you exclude the
#'                                                   # 5 percents of the most marginal distribution
#' lines(z1.bootstrap.margin$niche.contour, col = 2, lty = "dotted")
#'       # limit of the niche based on the 95 percent CI of the bootstrap
#'
#' par(mfrow=c(1,2))
#' plot(z1.bootstrap.margin$niche.envelope, main = "Margin uncertainty",
#'   legend.args=list(text="CI", cex = 0.8)) # shows uncertainty of niche margin in SpatRaster mode
#' points(z1$sp) # with species occurences
#' # shows the uncertainty of the niche limit in vector mode
#' boot<-terra::as.contour(z1.bootstrap.margin$niche.envelope)
#' plot(boot, col = gray(10:1 / 10), main = "Margin uncertainty")
#' # select a customized confidence interval (here for example 80 percent)
#' confInt80 <- terra::as.polygons(z1.bootstrap.margin$niche.envelope >= 50, dissolve = TRUE)
#' lines(confInt80, lty = "dotted", col = 2)
#' }
#' @export ecospat.margin
ecospat.margin <- function(z, th.quant = 0, kern.method = "adehabitat",
                           bootstrap = FALSE, bootstrap.rep = 100, bootstrap.ncore = 1) {
  if (!requireNamespace("dplyr", quietly = TRUE)) {
    stop("Package \"dplyr\" needed for this function to work. Please install it.",
         call. = FALSE)
  }
  
  niche.dens <- ecospat.kd(
    x = z$sp, ext = c(min(z$x), max(z$x), min(z$y), max(z$y)), R = length(z$x),
    th = th.quant, env.mask = z$Z > 0, method = kern.method
  )
  niche.envelope <- (niche.dens > 0) / (niche.dens > 0)
  niche.contour <- terra::as.polygons(niche.envelope, dissolve = TRUE)
  
  if (bootstrap == T) {
    my.df <- dplyr::as_tibble(z$sp) # convert to tibble to do faster resampling
    bst <- list()
    bst <- vector(mode = "list", length = bootstrap.rep)
    
    if (bootstrap.ncore < 4 | bootstrap.rep <= 1000) { # resampled data
      bst <- lapply(bst, function(x) as.matrix(dplyr::sample_n(my.df, nrow(my.df), replace = T))) #
    } else {
      CL <- parallel::makeCluster(bootstrap.ncore)
      parallel::clusterExport(CL, varlist = c("my.df", "bst"), envir = environment())
      bst <- parallel::parLapply(CL, bst, function(x) as.matrix(dplyr::sample_n(my.df, nrow(my.df))))
      parallel::stopCluster(CL)
    }
    
    if (bootstrap.ncore == 1) {
      my.mask <- z$Z > 0
      cpoints <- lapply(bst, ecospat.kd,
                        ext = c(min(z$x), max(z$x), min(z$y), max(z$y)), R = length(z$x),
                        th = th.quant, env.mask = z$Z > 0, method = kern.method
      ) # compute kernel density on the resampled data
      bin.bst <- lapply(cpoints, function(x) x > 0) ## binarized kernel distribution
    } else {
      ext <- c(min(z$x), max(z$x), min(z$y), max(z$y))
      R <- length(z$x)
      env.mask <- z$Z > 0
      CL <- parallel::makeCluster(bootstrap.ncore)
      parallel::clusterExport(CL,
                              varlist = c(
                                "bst", "ecospat.kd", "ext", "R",
                                "th.quant", "env.mask", "kern.method"
                              ),
                              envir = environment()
      )
      cpoints <- parallel::parLapply(CL, bst, ecospat.kd,
                                     ext = c(min(z$x), max(z$x), min(z$y), max(z$y)),
                                     R = length(z$x), th = th.quant, env.mask = z$Z > 0,
                                     method = kern.method
      ) # compute kernel density on the resampled data
      bin.bst <- parallel::parLapply(CL, cpoints, function(x) x > 0) ## binarized kernel distribution
      parallel::stopCluster(CL)
    }
    
    sum.bst <- Reduce("+", bin.bst) ## sum of the binarized kernel distribution
    
    niche.envelope <- sum.bst / bootstrap.rep * 100 ## scaling in percentage
    niche.contour <- terra::as.polygons(niche.envelope >= 95, dissolve = TRUE)
  }
  return(list(
    niche.density = niche.dens, niche.envelope = niche.envelope,
    niche.contour = niche.contour
  ))
}
