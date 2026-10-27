source('RP_method.R')

weightedCUSUM_asymp=readRDS("weightedcusum_asymp_distr_N10000_reps100000.rds")

station_name="BOULIA"

load(
  paste0("temp_data/",
    station_name, "_temp_data.RData"
  )
)


#### first-differenced #########

diff_temp_matrix=apply(temp_matrix, 2, diff)

temp_matrix=diff_temp_matrix

#### detrended ###########
#temp_matrix_detrend = apply(
#  temp_matrix,
#  2,
#  function(x) residuals(lm(x ~ years))
#)
#temp_matrix=temp_matrix_detrend

#######################
## Repeat RP methods ##
#######################

#temp_matrix： data matrix with dimensions n x p
#ex:for daily temperature data, each row corresponds to one year, each column corresponds to one day of the year

rp_results=list()
rp_results_locations=list()
for (i in 1:100){
  print(paste(i))
  
  set.seed(i+100)
  
  RPs=RPCPmethod_YR1(temp_matrix, RPtype = "sparse", RPnum_rp = 200)
  tests=RPCPmethod_YR2(RPs, CPtest="CUSUM", use_kernel_var=TRUE, weightedCUSUM_asymp=weightedCUSUM_asymp)
  result=RPCPmethod_YR3(tests, pv_comb_method="Bonf")
  
  rp_results[[i]]=result
  
  rp_results_locations[[i]]=result$location
}

###############
## plot hist ##
###############

par(
  mar = c(3.8, 5.0, 2.5, 3.0),
  oma = c(0, 0, 0, 0)
)
hist(unlist(rp_results_locations),breaks=100, main=as.character(station_name),
     xaxt='n', xlab="",xlim = c(0, 1), ylab="",
     cex.lab = 2,      
     cex.axis = 2,     
     cex.main = 2.5)   
axis(side=1, 
     at=seq(0,1,0.25), 
     labels = c(as.character(floor(quantile(years,0))), 
                as.character(floor(quantile(years,0.25))), 
                as.character(floor(quantile(years,0.5))),
                as.character(floor(quantile(years,0.75))),
                as.character(floor(quantile(years,1)))),
     cex.axis = 2
)



