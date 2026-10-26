source('RP_method.R')

#temp_matrix： data matrix with dimensions n x p
#ex:for daily temperature data, each row corresponds to one year, each column corresponds to one day of the year

rp_results=list()
rp_results_locations=list()
for (i in 1:1000){
  print(paste(i))
  
  set.seed(i+100)
  
  RPs=RPCPmethod_YR1(temp_matrix, RPtype = "sparse", RPnum_rp = 200)
  tests=RPCPmethod_YR2(RPs, CPtest="CUSUM", use_kernel_var=TRUE, weightedCUSUM_asymp=weightedCUSUM_asymp)
  result=RPCPmethod_YR3(tests, pv_comb_method="Bonf")
  
  rp_results[[i]]=result
  
  rp_results_locations[[i]]=result$location
}




