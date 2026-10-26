
library(cointReg)
library(changepoint)
library(harmonicmeanp)
library(CPAT)
library(RandPro)



#' An analytical p-value combination method using the Cauchy distribution
#'
#' The \code{CCT} function takes in a numeric vector of p-values, a numeric
#' vector of non-negative weights, and return the aggregated p-value using Cauchy method.
#' @param pvals a numeric vector of p-values, where each of the element is
#' between 0 to 1, to be combined.
#' @param weights a numeric vector of non-negative weights. If \code{NULL}, the
#' equal weights are assumed (default = NULL).
#' @return the aggregated p-value combining p-values from the vector \code{pvals}.
#' @examples pvalues <- c(2e-02, 4e-04, 0.2, 0.1, 0.8)
#' @examples CCT(pvals = pvalues)
#' @references Liu, Y., & Xie, J. (2020). Cauchy combination test: a powerful test
#' with analytic p-value calculation under arbitrary dependency structures.
#' \emph{Journal of the American Statistical Association}, \emph{115}(529), 393-402.
#' (\href{https://doi.org/10.1080/01621459.2018.1554485}{pub})
#' @references Liu, Y., et al. (2019). Acat: A fast and powerful p value combination
#' method for rare-variant analysis in sequencing studies.
#' \emph{The American Journal of Human Genetics}, \emph{104}(3), 410-421.
#' (\href{https://doi.org/10.1016/j.ajhg.2019.01.002}{pub})
#' @export

CCT <- function(pvals, weights=NULL){
  #### check if there is NA
  if(sum(is.na(pvals)) > 0){
    stop("Cannot have NAs in the p-values!")
  }
  
  #### check if all p-values are between 0 and 1
  if((sum(pvals<0) + sum(pvals>1)) > 0){
    stop("All p-values must be between 0 and 1!")
  }
  
  #### check if there are p-values that are either exactly 0 or 1.
  is.zero <- (sum(pvals==0)>=1)
  is.one <- (sum(pvals==1)>=1)
  if(is.zero && is.one){
    stop("Cannot have both 0 and 1 p-values!")
  }
  if(is.zero){
    return(0)
  }
  if(is.one){
    warning("There are p-values that are exactly 1!")
    return(1)
  }
  
  #### check the validity of weights (default: equal weights) and standardize them.
  if(is.null(weights)){
    weights <- rep(1/length(pvals),length(pvals))
  }else if(length(weights)!=length(pvals)){
    stop("The length of weights should be the same as that of the p-values!")
  }else if(sum(weights < 0) > 0){
    stop("All the weights must be positive!")
  }else{
    weights <- weights/sum(weights)
  }
  
  #### check if there are very small non-zero p-values
  is.small <- (pvals < 1e-16)
  if (sum(is.small) == 0){
    cct.stat <- sum(weights*tan((0.5-pvals)*pi))
  }else{
    cct.stat <- sum((weights[is.small]/pvals[is.small])/pi)
    cct.stat <- cct.stat + sum(weights[!is.small]*tan((0.5-pvals[!is.small])*pi))
  }
  
  #### check if the test statistic is very large.
  if(cct.stat > 1e+15){
    pval <- (1/cct.stat)/pi
  }else{
    pval <- 1-pcauchy(cct.stat)
  }
  return(pval)
}



# DE from the CPAT package, formula is revised 
stat_de_new <- function(dat, a = log, b = log, kn, estimate = FALSE,
                        use_kernel_var = FALSE, custom_var = NULL, kernel = "ba",
                        bandwidth = "and", get_all_vals = FALSE) {
  
  # Formerly known as statDE()
  n <- length(dat)
  l <- function(x) {sqrt(2*log(x))}
  u <- function(x) {2*log(x) + 1/2*log(log(x)) - 1/2*log(pi)}
  
  res <- CPAT:::stat_Vn(dat, kn = kn, tau = 1/2, estimate = TRUE,
                        use_kernel_var = use_kernel_var, kernel = kernel,
                        bandwidth = bandwidth, get_all_vals = get_all_vals,
                        custom_var = custom_var)
  res[[2]] <- as.integer(res[[2]])
  #res[[1]] <- l(a(n)) + res[[1]] - u(b(n))
  res[[1]] <- l(a(n)) * res[[1]] - u(b(n))
  if (get_all_vals) {
    #res[[3]] <- l(a(n)) + res[[3]] - u(b(n))
    res[[3]] <- l(a(n)) * res[[3]] - u(b(n))
  }
  if (!estimate & !get_all_vals) {
    return(res[[1]])
  } else {
    return(res[c(TRUE, estimate, get_all_vals)])
  }
}


#' Random projection code adapted from:
#' this code is a mix of the sklearn code `random_projection.py` and also here:
#' http://www.cs.ucsc.edu/~optas/papers/jl.pdf
#' # https://github.com/NoRaincheck/randomProjection/blob/master/R/randomProjection.R
#' 
#' random projections
#' starting with a matrix A, with n records, and m features
#' we want to reduce it to E, which is nxk features
#'
#' what we need to do is produce a matrix R which is m by k
#' and fill it with eps, -1, 1 with probability 2/3, 1/6, 1/6
#'
#' Then we will just go ahead and multy AxR to find E, there are
#' various shortcuts to make it really fast! but lets not worry about that
#'


johnson_loindenstrauss_min_dim <- function(n_samples, eps=0.1) {
  denominator = (eps ** 2 / 2) - (eps ** 3 / 3)
  # the min function is required in this case, due to the theorem
  # which says that we require k0 to be less than k.
  return (min(floor(4 * log(n_samples) / denominator),n_samples))
}
#sqrt(3)*c(-1, 1, 0) with prob=c(1/6, 1/6, 2/3) "sparse"
generate_random_matrix <- function(eps=0.1, n=1, rows=NULL, cols=NULL) {
  if(is.null(rows) | is.null(cols)) {
    return(sample(sqrt(3)*c(-1, 1, 0), n, replace=TRUE, prob=c(1/6, 1/6, 2/3)))
  } else {
    R <- sample(sqrt(3)*c(-1, 1, 0), rows*cols, replace=TRUE, prob=c(1/6, 1/6, 2/3))
    dim(R) <- c(rows, cols)
    return(R)
  }
}
#c(-1, 1) with prob=c(1/2, 1/2) "uniform"
generate_random_matrix_uniform <- function(eps=0.1, n=1, rows=NULL, cols=NULL) {
  if(is.null(rows) | is.null(cols)) {
    return(sample(c(-1, 1), n, replace=TRUE, prob=c(1/2, 1/2)))
  } else {
    R <- sample(c(-1, 1), rows*cols, replace=TRUE, prob=c(1/2, 1/2))
    dim(R) <- c(rows, cols)
    return(R)
  }
}
#rnorm(0,1) "normal"
generate_random_matrix_normal <- function(eps=0.1, n=1, rows=NULL, cols=NULL) {
  if(is.null(rows) | is.null(cols)) {
    return(rnorm(n,0,1))
  } else {
    R <- rnorm(rows*cols,0,1)
    dim(R) <- c(rows, cols)
    return(R)
  }
}

#' generate the projection as required, if the dimensions are not
#' specified we will use the dimensions generated by
#' `johnson_liondenstrauss_min_dim` as defined above..
random_projection <- function(A, n_features=NULL, eps=0.1) {
  # convert to matrix if the format is a dataframe.
  if (is.data.frame(A)) {
    #check_numeric types
    if (sum(sapply(A, is.numeric)) != length(names(A))){
      warning("Not all columns are numeric. Non-numeric columns will be ignored.")
    }
    A <- as.matrix(A[, sapply(A, is.numeric)])
  }
  
  get_dim <- dim(A)
  if (is.null(n_features)){
    n_features = johnson_loindenstrauss_min_dim(get_dim[2]) # we want to reduce the number of features!
  }
  R = (1/sqrt(n_features))*generate_random_matrix(eps, cols=n_features, rows=get_dim[2])
  
  return(A %*% R)
}
random_projection_uniform <- function(A, n_features=NULL, eps=0.1) {
  # convert to matrix if the format is a dataframe.
  if (is.data.frame(A)) {
    #check_numeric types
    if (sum(sapply(A, is.numeric)) != length(names(A))){
      warning("Not all columns are numeric. Non-numeric columns will be ignored.")
    }
    A <- as.matrix(A[, sapply(A, is.numeric)])
  }
  
  get_dim <- dim(A)
  if (is.null(n_features)){
    n_features = johnson_loindenstrauss_min_dim(get_dim[2]) # we want to reduce the number of features!
  }
  R = (1/sqrt(n_features))*generate_random_matrix_uniform(eps, cols=n_features, rows=get_dim[2])
  
  return(A %*% R)
}
random_projection_normal <- function(A, n_features=NULL, eps=0.1) {
  # convert to matrix if the format is a dataframe.
  if (is.data.frame(A)) {
    #check_numeric types
    if (sum(sapply(A, is.numeric)) != length(names(A))){
      warning("Not all columns are numeric. Non-numeric columns will be ignored.")
    }
    A <- as.matrix(A[, sapply(A, is.numeric)])
  }
  
  get_dim <- dim(A)
  if (is.null(n_features)){
    n_features = johnson_loindenstrauss_min_dim(get_dim[2]) # we want to reduce the number of features!
  }
  R = (1/sqrt(n_features))*generate_random_matrix_normal(eps, cols=n_features, rows=get_dim[2])
  
  return(A %*% R)
}



# generate limiting distribution for weighted CUSUM
# N=10000 #increments of weighted BB
# reps=100000
weighted_lim=function(N,reps){
  
  values=matrix(rnorm(N*reps),ncol=reps)
  
  weighted_B=matrix(nrow=N, ncol=reps)
  weighted_B[1,]=0
  sup_weighted_B=c()
  sup_weighted_trim0.25_B=c()
  sup_weighted_trim0.5_B=c()
  sup_weighted_trimlogT_B=c()
  
  tt =(1:(N-1))/N
  for (j in 1:reps) {
   
     weighted_B[2:N,j] = (cumsum(values[,j])[1:(N-1)] - tt*cumsum(values[,j])[N]) / sqrt(tt*(1-tt))  
    
    sup_weighted_B[j]=max(abs(weighted_B[,j]))
    sup_weighted_trim0.25_B[j]=max(abs((weighted_B[,j])[floor(N^0.25):floor(N-N^0.25)]))
    sup_weighted_trim0.5_B[j]=max(abs((weighted_B[,j])[floor(N^0.5):floor(N-N^0.5)]))
    sup_weighted_trimlogT_B[j]=max(abs((weighted_B[,j])[floor(log(N)):floor(N-log(N))]))
  }
  
  weighted_asymp=list()
  weighted_asymp$weighted_lim_T_0=sup_weighted_B/sqrt(N)
  weighted_asymp$weighted_lim_T_0.25=sup_weighted_trim0.25_B/sqrt(N)
  weighted_asymp$weighted_lim_T_0.5=sup_weighted_trim0.5_B/sqrt(N)
  weighted_asymp$weighted_lim_logT=sup_weighted_trimlogT_B/sqrt(N)
  
  weighted_asymp
}

#data: a matrix with dim n x p, ex: univariate time series has dim n x 1.
#RPtype:"sparse","uniform","normal"
#RPnum_rp:number of random projections
#CPtest:"CUSUM","DE","HR","HS", 
#       "WeightedCUSUM_T0", "WeightedCUSUM_T_0.25", "WeightedCUSUM_T_0.5", "WeightedCUSUM_T_logT"
#use_kernel_var: TRUE (HAC estimator) or FALSE (assuming uncorrelated)
#pv_comb_method: "BH","Bonf","HMP","CCT","BY"
#weightedCUSUM_asymp: a list including 4 limiting distributions:
# no trimming:  kn = function(n) {1}, asymp_distr is weighted_lim(N=10000,reps=100000)$weighted_lim_T_0
# trim floor(n^0.25):   kn = function(n) {floor(n^0.25)}, asymp_distr is weighted_lim(N=10000,reps=100000)$weighted_lim_T_0.25
# trim floor(n^0.5):   kn = function(n) {floor(n^0.5)}, asymp_distr is weighted_lim(N=10000,reps=100000)$weighted_lim_T_0.5
# trim floor(log(T)):   kn = function(n) {floor(log(n))}, asymp_distr is weighted_lim(N=10000,reps=100000)$weighted_lim_logT
RPCPmethod_YR1=function(data, RPtype, RPnum_rp){
  
  #data is a matrix with dim n x p
  #proj_data is a matrix with dim n x RPnum_rp
  switch( RPtype,
          sparse={proj_data=random_projection(data,RPnum_rp) }, 
          uniform={proj_data=random_projection_uniform(data,RPnum_rp) },
          normal={proj_data=random_projection_normal(data,RPnum_rp) } )
  
  testfdobj = list()
  testfdobj$method = paste("RP_",RPtype,"_", as.character(RPnum_rp),sep = "")
  testfdobj$proj_data=proj_data
  testfdobj$RPnum_rp=RPnum_rp
  testfdobj$n=dim(data)[1]
  
  testfdobj
}

RPCPmethod_YR2=function(testfdobj0, CPtest, use_kernel_var, weightedCUSUM_asymp){ 
  
  proj_data=testfdobj0$proj_data
  RPnum_rp=testfdobj0$RPnum_rp
  
  proj_data_pvalues=c()
  proj_data_stats=c()
  proj_data_locations=c()
  
  for (j in 1:RPnum_rp){
    
    switch(CPtest,
           
           CUSUM={CP_res=CUSUM.test(proj_data[,j],use_kernel_var = use_kernel_var, stat_plot = FALSE, 
                                    kernel = "ba", bandwidth = "and");
           proj_data_pvalues[j]=CP_res$p.value;
           proj_data_stats[j]=CP_res$statistic;
           proj_data_locations[j]=CP_res$estimate;
           },
           
           DE={CP_res=stat_de_new(proj_data[,j],a = log, b = log, kn = function(n) {1},
                                  estimate = TRUE, use_kernel_var = use_kernel_var, custom_var = NULL, kernel = "ba",
                                  bandwidth = "and", get_all_vals = TRUE);
           proj_data_pvalues[j]=1 - CPAT:::pdarling_erdos(CP_res$statistic)
           proj_data_stats[j]=CP_res$statistic;
           proj_data_locations[j]=CP_res$estimate;
           },
           
           HR={CP_res=CPAT:::stat_Zn(proj_data[,j], kn = function(n) {floor(log(n))}, estimate = TRUE,
                                     use_kernel_var = use_kernel_var, custom_var = NULL, kernel = "ba",
                                     bandwidth = "and", get_all_vals = TRUE);
           proj_data_pvalues[j]=1 - CPAT:::pZn(CP_res$statistic)
           proj_data_stats[j]=CP_res$statistic;
           proj_data_locations[j]=CP_res$estimate;
           },
           
           HS={CP_res=CPAT:::stat_hs(proj_data[,j], estimate = TRUE, corr = FALSE,
                                     use_kernel_var = use_kernel_var, custom_var = NULL, kernel = "ba",
                                     bandwidth = "and", get_all_vals = TRUE);
           proj_data_pvalues[j]=1 - CPAT:::phidalgo_seo(CP_res$statistic)
           proj_data_stats[j]=CP_res$statistic;
           proj_data_locations[j]=CP_res$estimate;
           },
           
           WeightedCUSUM_T0={CP_res=CPAT:::stat_Vn(proj_data[,j], kn = function(n) {1}, tau = 1/2, 
                                                   estimate = TRUE, use_kernel_var = use_kernel_var, custom_var = NULL, kernel =  "ba",
                                                   bandwidth = "and", get_all_vals = TRUE) 
           p = CP_res$statistic<=weightedCUSUM_asymp$weighted_lim_T_0
           proj_data_pvalues[j] = length(p[p==TRUE])/length(p) # p-value
           proj_data_stats[j] = CP_res$statistic
           proj_data_locations[j]=CP_res$estimate
           },
           
           WeightedCUSUM_T_0.25={CP_res=CPAT:::stat_Vn(proj_data[,j], kn =  function(n) {floor(n^0.25)}, tau = 1/2, 
                                                       estimate = TRUE, use_kernel_var = use_kernel_var, custom_var = NULL, kernel =  "ba",
                                                       bandwidth = "and", get_all_vals = TRUE) 
           p = CP_res$statistic<=weightedCUSUM_asymp$weighted_lim_T_0.25
           proj_data_pvalues[j] = length(p[p==TRUE])/length(p) 
           proj_data_stats[j] = CP_res$statistic
           proj_data_locations[j]=CP_res$estimate},
           
           WeightedCUSUM_T_0.5={CP_res=CPAT:::stat_Vn(proj_data[,j], kn =  function(n) {floor(n^0.5)}, tau = 1/2, 
                                                      estimate = TRUE, use_kernel_var = use_kernel_var, custom_var = NULL, kernel =  "ba",
                                                      bandwidth = "and", get_all_vals = TRUE) 
           p = CP_res$statistic<=weightedCUSUM_asymp$weighted_lim_T_0.5
           proj_data_pvalues[j] = length(p[p==TRUE])/length(p)
           proj_data_stats[j] = CP_res$statistic
           proj_data_locations[j]=CP_res$estimate},
           
           WeightedCUSUM_T_logT={CP_res=CPAT:::stat_Vn(proj_data[,j], kn =  function(n) {floor(log(n))}, tau = 1/2, 
                                                       estimate = TRUE, use_kernel_var = use_kernel_var, custom_var = NULL, kernel =  "ba",
                                                       bandwidth = "and", get_all_vals = TRUE) 
           p = CP_res$statistic<=weightedCUSUM_asymp$weighted_lim_logT
           proj_data_pvalues[j] = length(p[p==TRUE])/length(p) 
           proj_data_stats[j] = CP_res$statistic
           proj_data_locations[j]=CP_res$estimate}
           
    )
  }
  
  testfdobj = list()
  testfdobj$method = paste(testfdobj0$method, "-", CPtest,sep = "")
  testfdobj$proj_data_pvalues=proj_data_pvalues
  testfdobj$proj_data_stats=proj_data_stats
  testfdobj$proj_data_locations=proj_data_locations
  testfdobj$n=testfdobj0$n
  
  
  testfdobj
}  

RPCPmethod_YR3=function(testfdobj1, pv_comb_method){ 
  
  proj_data_pvalues=testfdobj1$proj_data_pvalues
  proj_data_stats=testfdobj1$proj_data_stats
  proj_data_locations=testfdobj1$proj_data_locations
  n=testfdobj1$n
  
  switch(pv_comb_method,
         
         BH = { pv=min(p.adjust(proj_data_pvalues,method="BH"))
         c=which(p.adjust(proj_data_pvalues,method="BH")==pv)
         location=proj_data_locations[c[1]]/n
         stat=proj_data_stats[c[1]]
         },
         HMP= { proj_data_pvalues=replace(proj_data_pvalues,proj_data_pvalues<=0,10^(-6));
         proj_data_pvalues=replace(proj_data_pvalues,proj_data_pvalues>=1,1-10^(-6));
         pv=p.hmp(proj_data_pvalues,w = NULL, L=length(proj_data_pvalues))
         stat="."
         location="."},
         HMP_raw = { proj_data_pvalues=replace(proj_data_pvalues,proj_data_pvalues<=0,10^(-6));
         proj_data_pvalues=replace(proj_data_pvalues,proj_data_pvalues>=1,1-10^(-6));
         pv=hmp.stat(proj_data_pvalues,w = NULL)
         stat="."
         location="."},
         CCT= { proj_data_pvalues=replace(proj_data_pvalues,proj_data_pvalues<=0,10^(-6));
         proj_data_pvalues=replace(proj_data_pvalues,proj_data_pvalues>=1,1-10^(-6));
         pv=CCT(as.numeric(proj_data_pvalues),weights=NULL)
         stat="."
         location="." },
         Bonf={pv=min(p.adjust(proj_data_pvalues,method="bonferroni"))
         c=which(p.adjust(proj_data_pvalues,method="bonferroni")==pv)
         location=proj_data_locations[c[1]]/n
         stat=proj_data_stats[c[1]]
         },
         BY={pv=min(p.adjust(proj_data_pvalues,method="BY"))
         c=which(p.adjust(proj_data_pvalues,method="BY")==pv)
         location=proj_data_locations[c[1]]/n
         stat=proj_data_stats[c[1]]
         })
  
  
  testfdobj = list()
  testfdobj$method = paste(testfdobj1$method, "_",pv_comb_method,sep = "")
  testfdobj$p.value=pv
  testfdobj$location=location
  testfdobj$statistic=stat
  
  testfdobj
}




sim_calcStats=function(nsim,simdatalist,RPtype, RPnum_rp, CPtest, use_kernel_var, weightedCUSUM_asymp, pv_comb_method){
  sim_result_mat=matrix(nrow=nsim,ncol=3)
  
  for (i in 1:nsim){
    
    data=simdatalist[[i]] #a matrix with dim n x p
    
    RP_res=RPCPmethod_YR1(data=data, RPtype =RPtype, RPnum_rp = RPnum_rp)
    test_res=RPCPmethod_YR2(testfdobj0=RP_res, CPtest=CPtest, use_kernel_var=use_kernel_var, weightedCUSUM_asymp=weightedCUSUM_asymp)
    sim_res=RPCPmethod_YR3(testfdobj1=test_res, pv_comb_method=pv_comb_method)

    sim_result_mat[i,1]=sim_res$statistic 
    sim_result_mat[i,2]=sim_res$location
    sim_result_mat[i,3]=sim_res$p.value
    
  }
  sim_result_mat
}

