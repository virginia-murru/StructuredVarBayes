
########## R function: NegBinRegMFVB_FixedEffect #########

# For carrying out mean field variational Bayesian
# inference, via the Murru-Wand approach, for
# Bayesian Negative Binomial regression.
#CALL TO THE CPP FUNCTION

# Last changed: 24 MAR 2025

NegBinRegMFVB_FixedEffect <-function(y,X,sigmaBetaHYP,kappaAtoms,
                         maxIter=100,toler=0.00000001)
{
  
  innerObj <- StructuredVarBayes_FixedEffect(y,X,kappaAtoms,sigmaBetaHYP,maxIter,toler)
 
  # Convert the "logMLpaths" object to list form:
  
  logMLpathsMat <- innerObj$logMLpaths
  numKappaAtoms <- length(kappaAtoms)
  logMLpathsList <- vector("list",numKappaAtoms)
  for (ikappa in 1:numKappaAtoms)
  {    
    pathCurr <- logMLpathsMat[,ikappa]
    indsToOmit <- which(pathCurr==999.999)
    if (length(indsToOmit)>0)
      pathCurr <- pathCurr[-indsToOmit]
    logMLpathsList[[ikappa]] <- pathCurr
  }    
  
  # Return the finalised object:
  
  return(list(mu.q.beta=innerObj$mu.q.beta,
              sigma.q.beta=innerObj$sigma.q.beta,
              approxLogML=as.vector(innerObj$approx.marg.loglik),
              stopTypes=as.vector(innerObj$stopTypes),
              logMLpaths=logMLpathsList,
              mu.q.alpha=innerObj$mu.q.alpha,
             c.q.alpha=innerObj$c.q.alpha
             # mu.q.beta.u.path=innerObj$mu.q.beta.u.path,
             # sigma.q.beta.u.path=innerObj$sigma.q.beta.u.path,
              ))
}

############ End of NegBinRegMFVB_FixedEffect ###########
