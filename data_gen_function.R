library(fda)

########################################################################
# Functional data generation
# The data-generation codes are adapted from the fChange package:
# Ozan Sonmez, Alexander Aue, and Gregory Rice
# https://github.com/SonmezOzan/fChange_0.2.0
# Modifications made for the simulation study in this manuscript are indicated in the code below.
########################################################################


fun_IID <- function(n, nbasis, Sigma = NULL, basis=NULL, rangeval=c(0,1), ...){
  if (is.null(Sigma)){
    Sigma = (1:nbasis)^-1}
  if (length(Sigma)!=nbasis){
    stop("Length of Sigma must be equal to nbasis")
  } else {
    if (is.null(basis)){
      basis = create.fourier.basis(rangeval = rangeval, nbasis=nbasis)
    }
    mdata = matrix(0, nbasis, n)
    for (j in 1:n){
      mdata[,j] = rnorm(nbasis, 0, Sigma)
    }
    fd(mdata, basis)
  }
}



# Insert A Change In the Mean Function Of Functional Data

insert_change = function(fdobj, change_fun=NULL, k=NULL, change_location, SNR, plot=TRUE, ...){
  if (class(fdobj)!="fd"){stop("Data is not a 'fd' class ")}
  n = ncol(fdobj$coefs)
  nbasis = nrow(fdobj$coefs)
  basis = fdobj$basis
  #fun_mu = center.fd(fdobj) #original code: residuals 
  fun_mu = mean.fd(fdobj) # revised code
  
  cdata = center.fd(fdobj)
  dat = cdata$coefs
  tr = sum(diag(cov(t(dat))))
  theta = change_location
  c = SNR*tr/(theta*(1-theta)*sqrt(nbasis)) 
  #c = SNR*tr/(theta*(1-theta))  # not consistent with Aue et al's paper.
  
  if (is.null(k) & is.null(change_fun)){
    stop("Define the change function")
  }
  if (is.null(change_fun) & is.null(k)==FALSE){
    change_coef = c(rep(1, k), rep(0, nbasis-k))
    v_hat = fd(change_coef, fdobj$basis)
    Change = v_hat$coefs*sqrt(c/k)
  }else{
    v_hat = change_fun
    kk = inprod(v_hat, v_hat)[1,1]
    Change = v_hat$coefs*sqrt(c/kk)
  }
  newdata = dat
  if (theta>1 || theta<0){stop("Change location must be in [0,1]")}
  x = theta*n
  for (i in (x+1):n){
    newdata[ ,i] = dat[ ,i] + Change
  }
  #fdata = fd(newdata, basis) + fun_mu #add residuals back to each curve - more difficult to detect change (reduce power)
  fdata=fd(newdata + matrix(fun_mu$coefs,nbasis,n),basis)
  if (plot==FALSE){
    list(fundata = fdata, change_fun = v_hat)
  }else{
    plot(fdata, col="grey")
    lines(fdata[(x+1):n], col="red")
    lines(fdata[1:x], col="blue")
    list(fundata = fdata, change_fun = v_hat)
  }
}



# Create a list of lists which contains all the data for the simulation
# Input:
#   nsim: Number which specifies the number of simulation runs, i.e. in this
#         case the number of samples that are generated
#   AuesimInfo: A list containing the info for the data generation. 

AuegenDataList = function(AuesimInfo) {
  nsim=AuesimInfo$nsim
  
  Auedatalist = list()
  for(i in 1:nsim) {
    L = list()
    
    funiid=fun_IID(n=AuesimInfo$n, nbasis=AuesimInfo$nbasis, Sigma = AuesimInfo$Sigma, 
                   basis=AuesimInfo$basis, rangeval = c(0,1))
    
    L$fdata = insert_change(fdobj=funiid, k=AuesimInfo$m, 
                            change_location = AuesimInfo$theta,
                            SNR=AuesimInfo$SNR, plot=FALSE)$fundata
    
    Auedatalist[[i]] = L
  }
  return(Auedatalist)
}
