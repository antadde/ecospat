## This function estimates the range size of a species using standard IUCN criteria (AOO, EOO)
## or binary predictions of Species Distribution Models 

## FUNCTION'S ARGUMENTS
## bin.map:             Binary map (SpatRaster) from a Species Distribution Model.
## ocp:                 logical. Calculate occupied patch models from the binary map (predicted area occupied by the species).
## buffer:              numeric. Calculate occupied patch models from the binary map using a buffer (predicted area occupied by the species or within a buffer around the species).  
## eoo.around.model:    logical. The EOO around all positive predicted values from the binary map
## eoo.around.modelocp: logical. EOO around all positive predicted values of occupied patches.
## xy:                  xy-coordinates of the species presence
## EOO:                 logical. Extent of Occurrence. Convex Polygon around occurrences.
## Model.within.eoo:    logical. Postitive predicted Area within EOO.
## AOO:                 logical. Area of Occurrences.
## resol:               Resolution of the grid frame at which AOO should be calculated.
## AOO.circles:         logical. AOO calculated by circles around the occurrences instead of using a grid frame.
## d:                   Radius of the AOO.circles around the occurrences.
## lonlat:              Are these longitude/latidue coordinates? (Default FALSE)
## alphahull:           logical. Calculates the alpha-hull for the occurrences
## alpha:               numeric.
## return.obj:          logical. should the objects created to estimate range size be returned (rasterfiles and spatial polygons)
## save.obj:            logical. should opjects be saved on hard drive?
## save.rangesize:      logical. should range size estimations be saved on hard drive 
## directory:           directory toin which objects should be saved (Default: getwd())

## Details:

## Value
# 

## Author(s)
# Frank Breiner with the contributions of Flavien Collart

## See Also
#   convHull, circles, ahull, ecospat.occupied.patch 


#' @name range_size
#' @usage range_size(
#'   bin.map = NULL,
#'   ocp = TRUE,
#'   buffer = 0,
#'   eoo.around.model = TRUE,
#'   eoo.around.modelocp = FALSE,
#'   xy = NULL,
#'   EOO = TRUE,
#'   Model.within.eoo = TRUE,
#'   AOO = TRUE,
#'   resol = c(2000, 2000),
#'   AOO.circles = FALSE,
#'   d = sqrt((2000 * 2)/pi),
#'   lonlat = FALSE,
#'   return.obj = TRUE,
#'   save.obj = FALSE,
#'   save.rangesize = FALSE,
#'   directory = getwd()
#' )
#'
#' ecospat.rangesize(
#'   bin.map = NULL,
#'   ocp = TRUE,
#'   buffer = 0,
#'   eoo.around.model = TRUE,
#'   eoo.around.modelocp = FALSE,
#'   xy = NULL,
#'   EOO = TRUE,
#'   Model.within.eoo = TRUE,
#'   AOO = TRUE,
#'   resol = c(2000, 2000),
#'   AOO.circles = FALSE,
#'   d = sqrt((2000 * 2)/pi),
#'   lonlat = FALSE,
#'   return.obj = TRUE,
#'   save.obj = FALSE,
#'   save.rangesize = FALSE,
#'   directory = getwd()
#' )
#' @title Quantification of the range size of a species using habitat suitability maps and IUCN criteria)
#' @description This function quantifies the range size of a species using standard IUCN criteria (Area of Occupancy AOO, Extent of Occurence EOO) or binary maps derived from Species Distribution Models.
#' @param bin.map Binary map (a SpatRaster) from a Species Distribution Model.
#' @param ocp logical. Calculate occupied patch models from the binary map (predicted area occupied by the species)
#' @param buffer numeric. Calculate occupied patch models from the binary map using a buffer (predicted area occupied by the species or within a buffer around the species, for details see ?extract).
#' @param eoo.around.model logical. The EOO around all positive predicted values from the binary map.
#' @param eoo.around.modelocp logical. EOO around all positive predicted values of occupied patches.
#' @param xy xy-coordinates of the species presence
#' @param EOO logical. Extent of Occurrence. Convex Polygon around occurrences.
#' @param Model.within.eoo logical. Area predicted as suitable by the model within EOO.
#' @param AOO logical. Area of Occupancy ddervied by the occurrences.
#' @param resol Resolution of the grid frame at which AOO should be calculated.
#' @param AOO.circles logical. AOO calculated by circles around the occurrences instead of using a grid frame.
#' @param d Radius of the AOO.circles around the occurrences.
#' @param lonlat Are these longitude/latidue coordinates? (Default = FALSE).
#' @param return.obj logical. should the objects created to estimate range size be returned (SpatRaster and spatial polygons). Default: TRUE
#' @param save.obj logical. should objects be saved on hard drive?
#' @param save.rangesize logical. should range size estimations be saved on hard drive .
#' @param directory directory in which objects should be saved (Default = getwd())
#' @details The range size of a species is important for many conservation purposes, e.g. to assess the status of threat for IUCN Red Lists. This function quantifies the range size using different IUCN measures, i.e. the Area Of Occupancy (AOO), the Extent Of Occurrence (EOO) and from binary maps derived from Species Distribution Models (SDMs). Different ways to extract range size from SDMs are available, e.g. using occupied patches, the suitable habitat within EOO or a convex hull around the suitable habitat.
#' @returns A list with the values of range size quantification and the stored objects used for quantification (of class SpatRaster, ahull, ConvexHull).
#' @author Frank Breiner \email{frank.breiner@wsl.ch} with the contributions of Flavien Collart
#' @references IUCN. 2012. IUCN Red List Categories and Criteria: Version 3.1. Second edition. Gland, Switzerland and Cambridge, UK: IUCN. iv + 32pp.
#'
#' IUCN Standards and Petitions Subcommittee. 2016. Guidelines for Using the IUCN Red List Categories and Criteria. Version 12. Prepared by the Standards and Petitions Subcommittee. Downloadable from http://www.iucnredlist.org/documents/RedListGuidelines.pdf
#'
#' Pateiro-Lopez, B., and A. Rodriguez-Casal. 2010. Generalizing the Convex Hull of a Sample: The R Package alphahull. \emph{Journal of Statistical software}, \bold{34}, 1-28.
#' @seealso \code{\link{occupied_patch}}, \code{\link{mpa}}, \code{\link{binary_model}}
#' @keywords file
#' @examples \donttest{
#' library(terra)
#' library(dismo)
#'
#' # coordinates of the plots
#' xy <- as.matrix(ecospat.testData[,2:3])
#'
#' # environmental data
#' predictors <- terra::rast(system.file("extdata","ecospat.testEnv.tif",package="ecospat"))
#' env <- terra::extract(predictors,xy)
#' spData <- cbind.data.frame(occ=ecospat.testData$Veronica_alpina,env)
#' mod <- glm(occ~ddeg0+I(ddeg0^2)+srad68+I(srad68^2),data=spData,family = binomial())
#'
#' # predict to entire dataset
#' pred <- terra::predict(predictors,mod,type="response")
#' plot(pred)
#' points(xy[spData$occ==1,])
#'
#' ### make binary maps
#' #arbitratry threshold
#' pred.bin.arbitrary <- binary_model(pred,0.3)
#' names(pred.bin.arbitrary) <- "me.arbitrary"
#' # use MPA to convert suitability to binary map
#' mpa.cutoff <- mpa(pred,xy[spData$occ==1,])
#' pred.bin.mpa <- binary_model(pred,mpa.cutoff)
#' names(pred.bin.mpa) <- "me.mpa"
#'
#' ### rangesize calculations
#'
#' if(require(alphahull,quietly=TRUE)){
#'
#'   rangesize2 <- range_size(c(pred.bin.mpa,pred.bin.arbitrary),
#'                                    xy=xy[spData$occ==1,],
#'                                    AOO.circles = TRUE,
#'                                    lonlat =FALSE)
#'   rangesize2$RangeSize
#'
#'   names(rangesize2$RangeObjects)
#'
#'   par(mfrow=c(1,3))
#'
#'   plot(binary_model(pred,0),legend=FALSE, main="IUCN criteria")
#'
#'   ### IUCN criteria & derivates
#'
#'   # plot AOO
#'   plot(rangesize2$RangeObjects$AOO,add=TRUE, col="red",legend=FALSE)
#'
#'   # plot EOO
#'   plot(rangesize2$RangeObjects$EOO@polygons,add=TRUE, border="red", lwd=2)
#'
#'   # plot circles around occurrences
#'   plot(rangesize2$RangeObjects$AOO.circle@polygons,add=TRUE,border="blue")
#'
#'   for(i in 1:2){
#'     ## plot the occupied patches of the model
#'     plot(rangesize2$RangeObjects$models.ocp[[i]],col=c("grey","blue","darkgreen"),
#'           main=names(rangesize2$RangeObjects$models.ocp[[i]]),legend=FALSE)
#'     points(xy[spData$occ==1,],col="red",cex=0.5,pch=19)
#'     ## plot EOO around model
#'     plot(rangesize2$RangeObjects$eoo.around.model[[i]]@polygons,add=TRUE,border="blue",lwd=2)
#'     ## plot the modeled area within EOO
#'     #plot(rangesize$RangeObjects$model.within.eoo[[i]],col=c("grey","blue","darkgreen"))
#'     #points(occ,col="red",cex=0.5,pch=19)
#'     #plot(rangesize$RangeObjects$EOO@polygons,add=TRUE, border="red", lwd=2)
#'     }
#'   par(mfrow=c(1,1))
#'
#'   ### Alpha-hulls are not included in the function yet because of Licence limitations.
#'   ### However, alpha-hulls can easily be included manually (see also the help file of
#'   ### the alpha hull package):
#'
#'   alpha = 2 # alpha value of 2 recommended by IUCN
#'
#'   del<-alphahull::delvor(xy[spData$occ==1,])
#'   dv<-del$mesh
#'   mn <- mean(sqrt(abs(del$mesh[,3]-del$mesh[,5])^2+abs(del$mesh[,4]-del$mesh[,6])^2))*alpha
#'   alpha.hull<-alphahull::ahull(del,alpha=mn)
#'
#'   #Size of alpha-hulls
#'   #areaahull(alpha.hull) #works but uses a deprecated function in alphahull 2.1
#'
#'   #plot alphahulls
#'   plot(rangesize2$RangeObjects$models.ocp[[1]],col=c("grey","blue","darkgreen"),
#'         main=names(rangesize2$RangeObjects$models.ocp[[1]]),legend=FALSE)
#'   plot(alpha.hull,add=TRUE,lwd=1)
#' }
#' }
#' @export ecospat.rangesize
ecospat.rangesize <- function(bin.map = NULL,
                              ocp = TRUE,
                              buffer = 0,
                              eoo.around.model = TRUE,
                              eoo.around.modelocp = FALSE,
                              xy = NULL,
                              EOO = TRUE,
                              Model.within.eoo = TRUE,
                              AOO = TRUE,
                              resol = c(2000, 2000),
                              AOO.circles = FALSE,
                              d = sqrt((2000*2)/pi),
                              lonlat = FALSE,
                              # alpha.hull= F,
                              # alpha = 2,
                              return.obj = TRUE,
                              save.obj = FALSE,
                              save.rangesize = FALSE,
                              directory = getwd()){

  #if(ocp | EOO | alphahull | AOO & is.null(xy)){stop("need xy-coordinates of species occurrence")}
  #if(!requireNamespace(dismo)){stop("dismo package required!")}

  
  ### IUCN methods:
  if(Model.within.eoo | EOO){
    xy.eoo<-dismo::convHull(xy)
    eoo <- round(xy.eoo@polygons@polygons[[1]]@area) #quadrat km  
  }else{xy.eoo <- eoo <- NULL}  
  
  if(AOO){
    aoo.obj <- bin.map[[1]]
    terra::res(aoo.obj) = resol
    aoo.obj[] <- 0
    
    aoo.obj <- terra::rasterize(x=as.matrix(xy), y=aoo.obj, values=1) 
    aoo.rs <- as.numeric(terra::freq( aoo.obj==1)[1,"count"]*prod(resol)) ### km2 AOO2
  }else{aoo.obj <- aoo.rs <- NULL}  
  
  if(AOO.circles){
    circ   <- dismo::circles(xy,d=d,lonlat=lonlat)
    circ.rs <- round(terra::expanse(terra::vect(circ@polygons))) 
  }else{circ.rs <- circ <- NULL}    
    
  # if(alpha.hull){
  #   
  #   #if(!requireNamespace(alphahull)){stop("alphahull package required!")}
  #   del<-delvor(xy)
  #   dv<-del$mesh
  #   mn <- mean(sqrt(abs(del$mesh[,3]-del$mesh[,5])^2+abs(del$mesh[,4]-del$mesh[,6])^2))*alpha
  #   h<-ahull(del,alpha=mn) 
  #   alpha.hull <- round(areaahull(h))
  # }else{h <- alpha.hull <- NULL}   

  
  ## Model range size estimation
  bin.map.rs <-NULL
  bin.map.ocp.rs <- bin.map.ocp <- NULL    
  eoo.around.mo <- list();eoo.around.mo.rs <- NULL    
  eoo.around.ocp <- NULL  
  eoo.around.mo.ocp <- list();eoo.around.mo.ocp.rs <- NULL    
  map.mo.within.eoo <- mo.within.eoo <- NULL
  
  if(!is.null(bin.map)){
  
    for(i in 1:terra::nlyr(bin.map)){
      bin.m <- bin.map[[i]]
      bin.map.rs <- c(bin.map.rs,sum(bin.m[bin.m==1])*prod(terra::res(bin.m)))
      names(bin.map.rs) <- names(bin.map[[1:i]])
      
      if(ocp | eoo.around.modelocp){
        if(i==1){
        bin.map.ocp  <- ecospat.occupied.patch(bin.map[[i]],xy, buffer=buffer)
        }else{
        bin.map.ocp  <- c(bin.map.ocp, ecospat.occupied.patch(bin.map[[i]],xy, buffer=buffer))
        }
        Val <- terra::values(bin.map.ocp[[i]],na.rm=T)
        Val <- Val[Val==2]
        bin.map.ocp.rs <- c(bin.map.ocp.rs,
        length(Val)*prod(terra::res(bin.map.ocp)))
        names(bin.map.ocp.rs) <- paste(names(bin.map[[1:i]]),"ocp",sep="_")      
      }

      if(eoo.around.model | eoo.around.modelocp){    
        ids <- terra::init(bin.map[[i]], fun='cell')
        # extract these
        cells <- terra::extract(ids, as.numeric(ids[bin.map[[i]]==1]))
        
        if(eoo.around.model){
        xy.model.eoo <- terra::xyFromCell(ids,as.numeric(ids[bin.map[[i]]==1]))
        eoo.around.mo[[i]] <- dismo::convHull(xy.model.eoo)
        eoo.around.mo.rs <- c(eoo.around.mo.rs,round(eoo.around.mo[[i]]@polygons@polygons[[1]]@area))
        names(eoo.around.mo.rs) <- paste(names(bin.map[[1:i]]),"eoo.around.model",sep="_")  
        names(eoo.around.mo) <- paste(names(bin.map[[1:i]]),"eoo.around.model",sep="_") 
        }       
      }
      if(eoo.around.modelocp){    
        xy.model.eoo.ocp <- terra::xyFromCell(ids,as.numeric(ids[bin.map.ocp[[i]]==2]))
        eoo.around.mo.ocp[[i]] <- dismo::convHull(xy.model.eoo.ocp)
        eoo.around.mo.ocp.rs <- c(eoo.around.mo.ocp.rs,round(eoo.around.mo.ocp[[i]]@polygons@polygons[[1]]@area))
        names(eoo.around.mo.ocp.rs) <- paste(names(bin.map[[1:i]]),"eoo.around.model.ocp",sep="_")  
        names(eoo.around.mo.ocp) <- paste(names(bin.map[[1:i]]),"eoo.around.model.ocp",sep="_") 
      }
        
      if(Model.within.eoo){
        d <- terra::extract(bin.map[[i]], terra::vect(xy.eoo@polygons), cells = TRUE, ID=FALSE)
        mo.within.eoo <- c(mo.within.eoo,round(sum(d[,1],na.rm = TRUE)*prod(terra::res(bin.map[[i]]))))
        
        cells <- d[d[,1]==1 & !is.na(d[,1]),2]
        
        if(return.obj){
        if(i==1){
          map.mo.within.eoo <- bin.map[[i]]
          map.mo.within.eoo[cells] <-2
        }else{
          map.mo.within.eoo1 <- bin.map[[i]]
          map.mo.within.eoo1[cells] <-2
          map.mo.within.eoo  <- c(map.mo.within.eoo, map.mo.within.eoo1)
        }
        }
        names(mo.within.eoo) <- paste(names(bin.map[[1:i]]),"mo.within.eoo",sep="_")
      }

    }
  }
  
  range.sizes <-list(AOO = aoo.rs, 
  AOO.circle = circ.rs, 
  # alpha.hull = alpha.hull, 
  EOO = eoo, model=bin.map.rs, 
  models.ocp= bin.map.ocp.rs, 
  eoo.around.model = eoo.around.mo.rs, 
  eoo.around.mo.ocp =eoo.around.mo.ocp.rs, 
  model.within.eoo = mo.within.eoo)
  objects <- list(AOO = aoo.obj, 
  AOO.circle = circ, 
  # alpha.hull = h, 
  EOO = xy.eoo, 
  models.ocp = bin.map.ocp,
  eoo.around.model = eoo.around.mo, 
  eoo.around.mo.ocp = eoo.around.mo.ocp, 
#  =model.within.eoo = map.mo.within.eoo)
  model.within.eoo = map.mo.within.eoo)
  

  if(return.obj){
    return(list(RangeSize= range.sizes, RangeObjects=objects))
  }else{
    return(list(RangeSize= range.sizes))   
  }
  
  
  if(save.obj){
    save(objects, file=paste(directory,"rangesize_objects",sep="/"))
  }
  if(save.obj){
    save(save.rangesize, file=paste(directory,"rangesize",sep="/"))
  }
}


### get occupied patches

## This function estimates the range.size of a species using standard IUCN criteria (AOO, EOO)
## or using Species Distribution Models 

## FUNCTION'S ARGUMENTS
## bin.map:             Binary map (SpatRaster) from a Species Distribution Model.
## Sp.occ.xy:           xy-coordinates of the species presence
## buffer:              numeric. Calculate occupied patch models from the binary map using a buffer (predicted area occupied by the species or within a buffer around the species, for details see ?extract).  

## Details:

## Value
# a SpatRaster with value 1 ()

## Author(s)
# Frank Breiner with the contributions of Flavien Collart



#' @name occupied_patch
#' @usage occupied_patch(bin.map, Sp.occ.xy, buffer = 0)
#'
#' ecospat.occupied.patch(bin.map, Sp.occ.xy, buffer = 0)
#' @title Extract occupied patches of a species in geographic space.)
#' @description This function determines the occupied patch of a species using standard IUCN criteria (AOO, EOO) or predictive binary maps from Species Distribution Models.
#' @param bin.map Binary map (a SpatRaster) from a Species Distribution Model.
#' @param Sp.occ.xy xy-coordinates of the species presence.
#' @param buffer numeric. Calculate occupied patch models from the binary map using a buffer (predicted area occupied by the species or within a buffer around the species, for details see ?extract).
#' @details Predictive maps derived from SDMs inform about the potential distribution (or habitat suitability) of a species. Often it is useful to get information about the area of the potential distribution which is occupied by a species, e.g. for Red List assessments.
#' @returns a SpatRaster with value 1.
#' @author Frank Breiner \email{frank.breiner@wsl.ch} with the contribution of Flavien Collart
#' @references IUCN Standards and Petitions Subcommittee. 2016. Guidelines for Using the IUCN Red List Categories and Criteria. Version 12. Prepared by the Standards and Petitions Subcommittee. Downloadable from http://www.iucnredlist.org/documents/RedListGuidelines.pdf
#' @seealso \code{\link{range_size}}, \code{\link{mpa}}, \code{\link{binary_model}}
#' @examples \donttest{
#' library(terra)
#' library(dismo)
#'
#' # coordinates of the plots
#' xy <- as.matrix(ecospat.testData[,2:3])
#'
#' # environmental data
#' predictors <- terra::rast(system.file("extdata","ecospat.testEnv.tif",package="ecospat"))
#' env <- terra::extract(predictors,xy)
#' spData <- cbind.data.frame(occ=ecospat.testData$Veronica_alpina,env)
#' mod <- glm(occ~ddeg0+I(ddeg0^2)+srad68+I(srad68^2),data=spData,family = binomial())
#'
#' # predict to entire dataset
#' pred <- terra::predict(predictors,mod,type="response")
#' plot(pred)
#' points(xy[spData$occ==1,])
#'
#' ### make binary maps
#' #arbitratry threshold
#' pred.bin.arbitrary <- binary_model(pred,0.3)
#' names(pred.bin.arbitrary) <- "me.arbitrary"
#' # use MPA to convert suitability to binary map
#' mpa.cutoff <- mpa(pred,xy[spData$occ==1,])
#' pred.bin.mpa <- binary_model(pred,mpa.cutoff)
#' names(pred.bin.mpa) <- "me.mpa"
#'
#' mpa.ocp  <- occupied_patch(pred.bin.mpa,xy[spData$occ==1,])
#' arbitrary.ocp  <- occupied_patch(pred.bin.arbitrary,xy[spData$occ==1,])
#' par(mfrow=c(1,2))
#' plot(mpa.ocp) ## occupied patches: green area
#' points(xy[spData$occ==1,],col="red",cex=0.5,pch=19)
#' plot(arbitrary.ocp)
#' points(xy[spData$occ==1,],col="red",cex=0.5,pch=19)
#'
#'
#' ## with buffer:
#' mpa.ocp  <- occupied_patch(pred.bin.mpa,xy[spData$occ==1,], buffer=5000)
#' arbitrary.ocp  <- occupied_patch(pred.bin.arbitrary,xy[spData$occ==1,], buffer=5000)
#'
#' plot(mpa.ocp) ## occupied patches: green area
#' points(xy[spData$occ==1,],col="red",cex=0.5,pch=19)
#' plot(arbitrary.ocp)
#' points(xy[spData$occ==1,],col="red",cex=0.5,pch=19)
#' }
#' @keywords file
#' @export ecospat.occupied.patch
ecospat.occupied.patch <- function(bin.map, Sp.occ.xy, buffer = 0){
   if(inherits(bin.map, "SpatRaster")){
    cl <- terra::patches(bin.map,directions=8, zeroAsNA=T) #8 was the default in raster
    coord <- terra::vect(as.matrix(Sp.occ.xy),type="points",crs=terra::crs(bin.map))
    if(buffer>0){
      coord <- terra::buffer(coord,width=buffer)
    }
    d <- terra::extract(cl,coord,ID=FALSE)
    d <- unique(na.omit(unlist(d)))
    b.map <- terra::match(cl,d) + bin.map
    names(b.map) <- names(bin.map)
    return(b.map)
  }else{
    stop("bin.map should be a SpatRaster")
  }
}

