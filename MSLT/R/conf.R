#' defConf
#' 
#' @param space_intensity_matern 0: do not include spatial effect in group abundance intensity 1: include spatial effect 
#' @param spaceTime_intensity_maternAR1 0: do not include space-time effect in group abundance intensity, 1: include space-time effect but no correlation across years 2: include space-time effect with correlation across years
#' @param mmpp  1: include MMPP in group abundance intensity, 0:not
#' @param detectionTrunc Distance at which detection is truncated
#' @param matern_size 1: include spatial effect in group size, 0: not
#' @param g_function 1: Half normal detection function, 2: Hazard detection function
#' @param covRate Covariates in group abundance intensity
#' @param covDetection Covariates in detection function
#' @param usePCpriors Use pc-priors (penalty) for spatial effect model parameters
#' @param pcPriorsRange_intensity pc-prior group abundance intensity range
#' @param pcPriorsSD_intensity pc-prior group abundance intensity marginal standard deviation
#' @param pcPriorsRange_size pc-prior group size intensity range
#' @param pcPriorsSD_size pc-prior group size intensity marginal standard deviation
#' @param penalizeMMPP Penalization on MMPP parameter c: First element 1/0:yes/no. The second element is the rate in the exponential penalization.
#' @param cutoff Details for constructing mesh with use of fmesher::fm_mesh_2d
#' @param max.edge Details for constructing mesh with use of fmesher::fm_mesh_2d
#' @param min.angle Details for constructing mesh with use of fmesher::fm_mesh_2d
#' @param offset Details for constructing mesh with use of fmesher::fm_mesh_2d
#' @param applyPodSize 1: Pod size is included, 0: Not included
#' @param podSizeDist 1:poisson, 2:negative binomial group size
#' @param independentPodSize 1: Size independent of intensity
#' @param dependentPodSize First if beta0 is included and second if beta_SPDE is included
#' @param cellsize Distance between spatial quadratic integration points for total abundance 
#' @param UTMproj CRS-UTM projection
#' @param LatLonProj CRS-latitude and longitude projection
#' @param buffer A buffer (in km) outside of the area of interest. The buffer is used when constructing the boundary input to fmesher::fm_mesh_2d
#' @param matern_intensity outdated configuration
#' @return Configurations 
#' @export
defConf = function(space_intensity_matern = 1,
                   spaceTime_intensity_maternAR1 = 0,
                   mmpp = 1,
                   detectionTrunc = -1,
                   matern_size = 1,
                   g_function = 1,
                   covRate =  "",
                   covDetection =  "",
                   usePCpriors = 0,
                   pcPriorsRange_intensity = c(300,0.1),
                   pcPriorsSD_intensity = c(1,0.1),
                   pcPriorsRange_size = c(300,0.1),
                   pcPriorsSD_size = c(1,0.1),
                   penalizeMMPP = c(1,0.1),
                   cutoff = 30,
                   max.edge = c(80,150),
                   min.angle = 18,
                   offset = c(1,-0.1),
                   applyPodSize = 1,
                   podSizeDist = 2,
                   independentPodSize = 1 ,
                   dependentPodSize = c(0,1),
                   cellsize = 50,
                   UTMproj = sf::st_crs("+proj=utm +zone=22 +units=km"),
                   LatLonProj =  sf::st_crs("+proj=longlat +datum=WGS84"),
                   buffer = 0,
                   matern_intensity = NULL){

  if (!is.null(matern_intensity)) {
    stop(
      paste0(
        "The option 'matern_intensity' is outdated. Please use 'space_intensity_matern' instead. 'matern_intensity' was removed when spatio-temporal structures were introduced in MSLT. Note that the corresponding spatial parameter names have also changed accordingly. ",
        "To install the older version used in ",
        "https://www.tandfonline.com/doi/full/10.1080/01621459.2025.2566422, ",
        "run:\n\n",
        "remotes::install_github('NorskRegnesentral/MSLT/MSLT', ",
        "ref = 'f2784e7462bd5dd48509610afc3def7ad709efa7')"
      )
    )
  }

  conf = list()
  conf$space_intensity_matern = space_intensity_matern 
  conf$spaceTime_intensity_maternAR1 = spaceTime_intensity_maternAR1 
  conf$mmpp = mmpp 
  conf$matern_size = matern_size 
  conf$g_function = g_function 
  conf$UTMproj = UTMproj
  conf$LatLonProj = LatLonProj
  conf$covRate =  covRate
  conf$covDetection =  covDetection
  conf$pcPriorsRange_intensity = pcPriorsRange_intensity
  conf$pcPriorsSD_intensity = pcPriorsSD_intensity
  conf$pcPriorsRange_size = pcPriorsRange_size
  conf$pcPriorsSD_size = pcPriorsSD_size
  conf$usePCpriors = usePCpriors
  conf$penalizeMMPP = penalizeMMPP
  spdeDetails = list(cutoff = cutoff,max.edge = max.edge,min.angle = min.angle,offset = offset)
  conf$spdeDetails = spdeDetails
  conf$applyPodSize = applyPodSize
  conf$podSizeDist = podSizeDist
  conf$independentPodSize = independentPodSize
  conf$dependentPodSize = dependentPodSize 
  conf$detectionTrunc = detectionTrunc 
  conf$cellsize = cellsize
  conf$buffer = buffer
  return(conf)
}



#' setMap
#' 
#' @param conf Model configurations returned by \code{\link{defConf}}
#' @param par Model parameters set by \code{\link{setPar}} 
#' @return map-variable used by TMB
#' @export
setMap = function(conf,par){
  map = list()
  
  if(conf$applyPodSize==1 & conf$independentPodSize ==0){
    map$beta_size = c(0,1)
    if(conf$dependentPodSize[1]==0){
      map$beta_size = map$beta_size-1
      map$beta_size[1] = as.factor(NA)
    }
    if(conf$dependentPodSize[2]==0){
      map$beta_size[2] = as.factor(NA)
    }
    map$beta_size = as.factor(map$beta_size)
  }
  if(conf$g_function==1){
    map$logB = as.factor(NA)
  }
  if(conf$space_intensity_matern==0 & conf$spaceTime_intensity_matern==0){ #Remove spatial and space-time effects.
    map$x_intensity_S = as.factor(rep(NA,length(par$x_intensity_S)))
    map$x_intensity_ST = as.factor(rep(NA,length(par$x_intensity_ST)))
    map$log_sigma_intensity = as.factor(c(NA,NA))
    map$log_kappa_intensity = as.factor(c(NA,NA))
    map$logit_rho_intensity = as.factor(NA)
    
  }else if(conf$space_intensity_matern==0){
    map$x_intensity_S = as.factor(rep(NA,length(par$x_intensity_S)))
    map$log_sigma_intensity = as.factor(c(NA,0))
    map$log_kappa_intensity = as.factor(c(NA,0))
  }else if(conf$spaceTime_intensity_matern==0){
    map$x_intensity_ST = as.factor(rep(NA,length(par$x_intensity_ST)))    
    map$log_sigma_intensity = as.factor(c(0,NA))
    map$log_kappa_intensity = as.factor(c(0,NA))
    map$logit_rho_intensity = as.factor(NA)
  }else{
    map$log_kappa_intensity = as.factor(c(0,0))
  }
  if(conf$mmpp==0){
    map$log_c_mmpp = as.factor(NA)
    map$log_mu = as.factor(c(NA,NA))
  }
  if(conf$applyPodSize == 0 | conf$independentPodSize == 0 | conf$matern_size==0){
    map$x_size = as.factor(rep(NA,length(par$x_size)))
    map$log_sigma_size = as.factor(NA)
    map$log_kappa_size = as.factor(NA)
  }
  
  if(conf$spaceTime_intensity_maternAR1 != 2){
    map$logit_rho_intensity = as.factor(NA)
  }
  
  return(map)
}
