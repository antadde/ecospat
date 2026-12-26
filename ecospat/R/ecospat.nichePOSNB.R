#' @name niche_breadth_position
#' @usage niche_breadth_position(df, colvar, colfreq)
#'
#' ecospat.nichePOSNB(df, colvar, colfreq)
#' @title Niche position and niche breadth)
#' @description niche_breadth_position calculates the niche breadth and niche position of taxa along environmental gradients from abundance data.
#' @param df dataframe with (relative) abundance data. Each row correspond to an abundance.
#' @param colvar The column(s) in df corresponding to environmental axe(s).
#' @param colfreq The columns in df corresponding to taxa frequencies.
#' @details The function calculates niche position and niche breadth of taxa along one or multiple environmental axes. Niche position is calculated as the mean of the variable, weighted by the relative abundance of the species. Niche breadth is calculated as the standard deviation of each variable, weighted by the relative abundance of the species at each sampling site.
#' @returns The function returns a matrix containing the average niche position and niche breadth of each taxa along each environmental axi.
#' @author Lucie Malard \email{lucie.malard@unil.ch} and Olivier Broennimann \email{olivier.broennimann@unil.ch}
#' @references L.A. Malard, H.K. Mod, N. Guex, O. Broennimann, E. Yashiro, E. Lara, E.D.A. Mitchell, H. Niculita-Hirzel & A. Guisan. The ecological niche of soil bacterial, archaeal, fungal and protist communities along environmental gradients in the Alps. 2021. Accepted in Soil Biology and Biochemistry.
#' @examples data(ecospat_test_niche_pos_nb)
#' df<-ecospat_test_niche_pos_nb
#'
#' # 1 axes
#' POSNB<-niche_breadth_position(df,colvar=c(2),colfreq = 6:17)
#'
#' # 2 axes
#' POSNB<-niche_breadth_position(df,colvar=c(2:3),colfreq = 6:17)
#' niche_breadth_mean(POSNB,w=c(2,1))
#'
#' # 4 axes
#' POSNB<-niche_breadth_position(df,colvar=c(2:5),colfreq = 6:17)
#' niche_breadth_mean(POSNB,w=c(1,0.8,0.2,0.1))
#' @export ecospat.nichePOSNB
ecospat.nichePOSNB<-function(df,colvar,colfreq){
  
  #require(Hmisc)
  
  if (any(!is.numeric(colvar),colvar==0,is.null(colvar),!colvar%in%1:ncol(df))) stop("colvar should point to relevant columns in df corresponding to environmental axes")
  if (any(!is.numeric(colfreq),colfreq==0,is.null(colfreq),!colfreq%in%1:ncol(df))) stop("colfreq should point to relevant columns in df corresponding to taxa frequencies")
  
  var<-data.frame(df[,colvar])
  freq<-data.frame(df[,colfreq])
  
  POSNB<-matrix(nrow=ncol(freq),ncol=(length(colvar)*2))
  row.names(POSNB)<-colnames(freq)
  colnames(POSNB)<- c(paste0(rep(colnames(df)[colvar],2),rep(c("_pos","_nb"),each=length(colvar))))
  
  for (i in 1:ncol(freq)){
    freq.i<-freq[,i]
    freq.i<-(freq.i-min(freq.i))/(max(freq.i)-min(freq.i))
    rangevar<-1:length(colvar)
    for (j in rangevar){
      POSNB[i,j]<- Hmisc::wtd.mean(var[,j],freq.i)
      POSNB[i,j+length(colvar)] <- sqrt(Hmisc::wtd.var(var[,j],freq.i))
    }
  }
  return(POSNB)
}

#' @name niche_breadth_mean
#' @usage niche_breadth_mean(POSNB, w = NULL)
#'
#' ecospat.nicheNBmean(POSNB, w = NULL)
#' @title Niche position and niche breadth)
#' @description niche_breadth_mean calculates the weighted mean niche breadth accross several axes from a nichePOSNB object.
#' @param POSNB an object created by the function niche_breadth_position
#' @param w a vector with a weight for each environmental axes.
#' @details The function calculates the weighted mean niche breadth. The weights w are rescaled so that their sum equals 1.
#' @returns The function returns a 1 column dataframe with the weighted mean niche breadth for each taxa.
#' @author Lucie Malard \email{lucie.malard@unil.ch} and Olivier Broennimann \email{olivier.broennimann@unil.ch}
#' @references L.A. Malard, H.K. Mod, N. Guex, O. Broennimann, E. Yashiro, E. Lara, E.D.A. Mitchell, H. Niculita-Hirzel & A. Guisan. The ecological niche of soil bacterial, archaeal, fungal and protist communities along environmental gradients in the Alps. 2021. Accepted in Soil Biology and Biochemistry.
#' @examples data(ecospat_test_niche_pos_nb)
#' df<-ecospat_test_niche_pos_nb
#'
#' # 1 axes
#' POSNB<-niche_breadth_position(df,colvar=c(2),colfreq = 6:17)
#'
#' # 2 axes
#' POSNB<-niche_breadth_position(df,colvar=c(2:3),colfreq = 6:17)
#' niche_breadth_mean(POSNB,w=c(2,1))
#'
#' # 4 axes
#' POSNB<-niche_breadth_position(df,colvar=c(2:5),colfreq = 6:17)
#' niche_breadth_mean(POSNB,w=c(1,0.8,0.2,0.1))
#' @export ecospat.nicheNBmean
ecospat.nicheNBmean<-function(POSNB,w=NULL){
  if(ncol(POSNB)==2) stop("POSNB should have more than one axis")
  NB<-POSNB[,(ncol(POSNB)/2+1):ncol(POSNB)]
  if(is.null(w)) w<-rep(1/ncol(NB),ncol(NB))
  if (!is.null(w)&length(w)!=ncol(NB)) stop("w should have the same length as the number of axes in POSNB")
  NBmean<-NB%*%w/sum(w)
  colnames(NBmean)<-"NBmean"
  return(NBmean)
  }


## test
#df <- read.delim("ecospat/data/ecospat.testNichePOSNB.txt")
#POSNB<-ecospat.nichePOSNB(df,colvar=c(2),colfreq = 4:15) # 1 axes
#POSNB<-ecospat.nichePOSNB(df,colvar=c(2:3),colfreq = 4:15) # 2 axes
#POSNB<-ecospat.nichePOSNB(df,colvar=c(2:5),colfreq = 4:15) # 4 axes
#ecospat.nicheNBmean(POSNB,w=c(2,2))

