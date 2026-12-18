
########## R function: NegBinRegMFVB_MixedModel #########

# For carrying out mean field variational Bayesian
# inference, via the Murru-Wand approach, for
# Bayesian Negative Binomial regression.
#CALL TO THE CPP FUNCTION

# Last changed: 06/03/2025

NegBinRegMFVB_MixedModel <-function(y,X,Z,sigmaBetaHYP,kappaAtoms,s_square_sigma, kappa_l,
                         maxIter=100,toler=0.00000001)
{
  
  innerObj <- StructuredVarBayes_MixedModel(y,X,Z,kappaAtoms,sigmaBetaHYP,
  s_square_sigma,kappa_l,maxIter,toler)
 
  # Convert the "logMLpaths" object to list form:
  loglik_constant_values<-sapply(kappaAtoms, function(kappa) sum(lgamma(y+kappa)) + length(y)*(0.5*kappa*log(kappa)-log(2)*kappa-lgamma(kappa)) - 0.5*log(kappa)*sum(y))
  
  logMLpathsMat <- innerObj$logMLpaths
  numKappaAtoms <- length(kappaAtoms)
  logMLpathsList <- vector("list",numKappaAtoms)
  for (ikappa in 1:numKappaAtoms)
  {    
    pathCurr <- logMLpathsMat[,ikappa]
    indsToOmit <- which(pathCurr==999.999)
    if (length(indsToOmit)>0)
      pathCurr <- pathCurr[-indsToOmit]
    logMLpathsList[[ikappa]] <- pathCurr +loglik_constant_values[ikappa]
  }
  
  approxmargLogML=as.vector(innerObj$approx.marg.loglik) +loglik_constant_values
  
  # Return the finalised object:
  
  return(list(mu.q.beta.u           =innerObj$mu.q.beta.u,
              sigma.q.beta.u        =innerObj$sigma.q.beta.u,
              approxLogML           =approxmargLogML,
              stopTypes             =as.vector(innerObj$stopTypes),
              logMLpaths            =logMLpathsList,
              mu.q.alpha            =innerObj$mu.q.alpha,
              c.q.alpha             =innerObj$c.q.alpha,
              mu.q.one.over.sigma   =innerObj$mu.q.one.over.sigma,
              mu.q.one.over.a       =innerObj$mu.q.one.over.a,
              B.q.sigma             =innerObj$B.q.sigma,
              B.q.a                 =innerObj$B.q.a
              ))
}

############ End of NegBinRegMFVB_MixedModel ###########
