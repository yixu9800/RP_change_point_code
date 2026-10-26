rm(list=ls())

source('data_gen_function.R')
source('RP_method.R')

weightedCUSUM_asymp=readRDS("weightedcusum_asymp_distr_N10000_reps100000.rds")

dataname="Data0"
snr=c(0,0.1,0.2,0.3,0.5,1,1.5)
nbasis=21
Sigma1=c(1,1,1,rep(0,18))
Sigma2=3^-(1:nbasis)
Sigma3=(1:nbasis)^(-1)

Sigma_list = list(sigma1 = Sigma1,sigma2 = Sigma2,sigma3 = Sigma3)

m_list = c(1, 5, 20)

AuesimInfo=list(n=50, nsim=1000, nbasis=21, Sigma=NULL, basis=NULL, m=NULL, theta=0.25)


## Generate the datasets and save ##

for (sigma_name in names(Sigma_list)) {
  AuesimInfo$Sigma <- Sigma_list[[sigma_name]]
  for (m_value in m_list) {
    AuesimInfo$m <- m_value
    
    path=dataname
    
    dir.create(path, showWarnings = FALSE)
    
    set.seed(111)
    for(l in 1:length(snr)) {
      AuesimInfo$SNR=snr[l]
      datalist =  AuegenDataList(AuesimInfo)
      
      #transform fda to discrete matrix
      simdatalist=list()
      for (i in 1:AuesimInfo$nsim){
        simdatalist[[i]]=t(eval.fd(seq(0,1,0.01),datalist[[i]]$fdata))
      }
      
      file = paste(path, "/",dataname,'_',sigma_name,"_m",AuesimInfo$m,"_theta",AuesimInfo$theta, "snr_", as.character(l),".RData", sep = "", collapse = NULL)
      save(datalist,simdatalist,AuesimInfo, file = file)
    }
  }}



## run simulations ##

CPtest_names=c("CUSUM","DE","HR","HS","WeightedCUSUM_T0","WeightedCUSUM_T_0.5","WeightedCUSUM_T_0.25","WeightedCUSUM_T_logT")
Combmethod_names=c("Bonf","BH","HMP","CCT")
use_kernel_var_vals=c(FALSE,TRUE)
rp_c=c(200)

for (use_kernel_var in use_kernel_var_vals){for (Combmethodname in Combmethod_names){for (rp in rp_c){
  for (sigma_name in names(Sigma_list)) {
    for (m_value in m_list) {
      
      num_rp=c(rp)
      path=paste("RP_method_tuning_results",
                 "/use_kernel_var_",as.character(use_kernel_var),
                 "/",sigma_name,"_m",m_value,"_theta",AuesimInfo$theta,"/",Combmethodname,"_numrp",as.character(num_rp),
                 sep = "", collapse = NULL)
      
      dir.create(path, showWarnings = FALSE,recursive = TRUE)
      
      for (CPtestname in CPtest_names){
        dir.create(paste(path,"/",CPtestname,"/", sep = "", collapse = NULL), showWarnings = FALSE,
                   recursive = TRUE)
      }
      
      set.seed(1234)
      for(l in 1:length(snr)) {
        print(l)
        
        pathdata=dataname
        file = paste(dataname, "/", dataname,'_',sigma_name,"_m",m_value,"_theta",AuesimInfo$theta, "snr_", as.character(l),".RData", sep = "", collapse = NULL)
        load(file = file)
        nsim=AuesimInfo$nsim
        
        res_stat=res_loc=res_pval=matrix(NA,nsim,length(CPtest_names))
        for (cn in 1:length(CPtest_names)){
          CPtestname = CPtest_names[cn]
          res=sim_calcStats(nsim, simdatalist, RPtype="sparse", RPnum_rp=num_rp, CPtest=CPtestname, use_kernel_var, weightedCUSUM_asymp, pv_comb_method=Combmethodname)
          res_stat[,cn] = res[,1]
          res_loc[,cn] = res[,2]
          res_pval[,cn] = res[,3]
          file = paste(path,"/",CPtestname,"/", "snr_", as.character(l),".csv", sep = "", collapse = NULL)
          write.table(res, file = file, row.names = FALSE, col.names = FALSE)
        }
        
        filename = paste(path,"_ALL_RESULTS_snr_", as.character(l),".RData", sep = "", collapse = NULL)
        
        save(res_stat,res_loc,res_pval,file=filename)
      }
    }}}}}





########################################################################
######## repeat RP methods #############################################
########################################################################

CPtest_names=c("CUSUM")
Combmethod_names=c("Bonf","BH")
use_kernel_var_vals=c(FALSE)
rp_c=c(200)


pathdata=dataname

nrep=1000 # number of repetitions to get the RP histogram for one dataset
ii=1 # dataset number
l=5 # snr=0.5
CPtestname = CPtest_names[1] # CUSUM
use_kernel_var=use_kernel_var_vals[1]
num_rp=rp_c[1]


dir.create(paste0("RP_method_repeat_results/RPhist"), showWarnings = FALSE,recursive = TRUE)


for (sigma_name in names(Sigma_list)) {
  for (m_value in m_list) {
    
    datafile = paste(dataname, "/",dataname,'_',sigma_name,"_m",m_value,"_theta",AuesimInfo$theta, "snr_", as.character(l),".RData", sep = "", collapse = NULL)
    load(file = datafile)
    nsim=AuesimInfo$nsim
    
    set.seed(1234)  
    
    for (ii in 1:5){
      data=simdatalist[[ii]]
      
      locs=matrix(NA,nrep,length(Combmethod_names))
      for (jj in 1:nrep){
        RPs=RPCPmethod_YR1(data, RPtype = "sparse", RPnum_rp = num_rp)
        tests=RPCPmethod_YR2(RPs, CPtest=CPtestname, use_kernel_var=use_kernel_var, weightedCUSUM_asymp=weightedCUSUM_asymp)
        
        for (cc in 1:length(Combmethod_names)){
          pv_comb_method=Combmethod_names[cc]
          locs[jj,cc]=RPCPmethod_YR3(tests, pv_comb_method=pv_comb_method)$location
        }
      }
      res_path=paste("RP_method_repeat_results","/RPhist",
                     "/",sigma_name,"_m",m_value,"_theta",AuesimInfo$theta,"_l",l,"_ii",ii,".RData",
                     sep = "", collapse = NULL)
      save(locs,file=res_path)        
    }
  }
}

