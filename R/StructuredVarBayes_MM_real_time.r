########## R function: StructuredVarBayes_MM_real_time #########

#### R function suitable to call for real time updates
#CALL TO THE CPP FUNCTION

# Last changed: 17/12/2026

StructuredVarBayes_MM_real_time_call<-function(y_stream,X,Z,n_warm,kappaAtoms,sigmaBetaHYP,
                                          a_prior, kappa_l, maxiter, toler){
  

 
  numKappaAtoms<-length(kappaAtoms)
  
  WarmObj<-NegBinRegMFVB_MM(y_stream[1:n_warm],X[1:n_warm,],
                                         Z[1:n_warm,],sigmaBetaHYP,kappaAtoms,
                                         a_prior, kappa_l,maxiter,toler)
  
  
  mu.q.beta.u<-WarmObj$mu.q.beta.u
  sigma.q.beta.u<-WarmObj$sigma.q.beta.u
  B.q.sigma<-WarmObj$B.q.sigma
  B.q.a<-WarmObj$B.q.a
  approx.marg.loglik<-WarmObj$approxLogML
  mu.q.alpha<-WarmObj$mu.q.alpha
  c.q.alpha<-WarmObj$c.q.alpha
  mu.q.one.over.sigma<-WarmObj$mu.q.one.over.sigma
  mu.q.one.over.a<-WarmObj$mu.q.one.over.a
  C <- cbind(X[1:n_warm,],Z[1:n_warm,])
  CTalphaC <- array(NA, dim=c(ncol(C),ncol(C),numKappaAtoms))
  
  Cty <- t(C) %*% (y_stream[1:n_warm])
  
  Ct1<- matrix(colSums(C),ncZ+p,1)
  
  y_log_cosh<-sapply(1:numKappaAtoms, function(ikappa) y_stream[1:n_warm] %*% log(cosh(0.5*c.q.alpha[,ikappa])))
  
  sum_log_cosh<-sapply(1:numKappaAtoms, function(ikappa) sum(log(cosh(0.5*c.q.alpha[,ikappa]))))
  
  for(i in 1:numKappaAtoms) CTalphaC[,,i]<- t(C) %*% diag(as.vector(mu.q.alpha[1:n_warm,i])) %*% C
  CTalpha<- sapply(1:numKappaAtoms, function(ikappa) t(C) %*% mu.q.alpha[1:n_warm,ikappa])
  
  c_square_mu<-sapply(1:numKappaAtoms, function(ikappa)
      sum(c.q.alpha[1:n_warm,ikappa]^2*mu.q.alpha[1:n_warm,ikappa]))

  sum.alpha<-sapply(1:numKappaAtoms, function(ikappa) sum(mu.q.alpha[1:n_warm,ikappa]))
    
  sum.lgamma.y.kappa<-sapply(kappaAtoms, function(kappa) sum(lgamma(y_stream[1:n_warm]+kappa)))
    
  InnerObj<-StructuredVarBayes_MM_real_time_inner(y_stream[(n_warm+1):length(y_stream)],
      cbind(X,Z)[(n_warm+1):length(y_stream),],
      n_warm,
      Cty,
      Ct1,
      y_log_cosh,
      sum_log_cosh,
      sum(y_stream[1:n_warm]),
      sum.lgamma.y.kappa,
      c.q.alpha[n_warm,],
      CTalphaC,
      CTalpha,
      mu.q.one.over.sigma,
      mu.q.one.over.a,
      kappaAtoms,
      sigma.q.beta.u,
      mu.q.beta.u,
      sigmaBetaHYP,
      s_square_sigma,
      kappa_l,
      c_square_mu, 
      sum.alpha)
      
  
  return(list(approx.marg.loglik                =as.vector(InnerObj$approx.marg.loglik),
              approx.marg.loglik.stream         =InnerObj$approx.marg.loglik.stream,
              mu.q.beta.u.stream                =InnerObj$mu.q.beta.u.stream,
              sigma.q.beta.u.stream             =InnerObj$sigma.q.beta.u.stream,
              mu.q.beta.u                       =InnerObj$mu.q.beta.u,
              sigma.q.beta.u                    =InnerObj$sigma.q.beta.u,
              B.q.sigma                         =InnerObj$B.q.sigma,
              B.q.a                             =InnerObj$B.q.a,
              mu.q.alpha                        =t(InnerObj$mu.q.alpha),
              mu.q.alphaWarm                    =(WarmObj$mu.q.alpha),
              c.q.alpha                         =t(InnerObj$c.q.alpha[,-ncol(InnerObj$c.q.alpha)]),
              mu.q.one.over.sigma               =InnerObj$mu.q.one.over.sigma,
              mu.q.one.over.a                   =InnerObj$mu.q.one.over.a,
              CTy                               =InnerObj$CTy,
              CT1                               =InnerObj$CT1,
              CTalphaC                          =InnerObj$CTalphaC,
              CTalpha                           =InnerObj$CTalpha,
              y_log_cosh                        =InnerObj$y_log_cosh,
              sum_log_cosh                      =InnerObj$sum_log_cosh,
              sum_lgamma_y_kappa                =InnerObj$sum_lgamma_y_kappa,
              sum_y                             =InnerObj$sum_y,
              stopTypes                         =WarmObj$stopTypes
              ))
    ################## end of StructuredVarBayes_MM_real_time #######################
         
  
}



