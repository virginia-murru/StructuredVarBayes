
logMLkappaMixedModel<-function(y,X,Z, kappaCurr, sigmasqHYP,  mu.q.beta, mu.q.u,
                            sigma.q.beta, sigma.q.u, sigma.q.beta.u, c.q.alpha, B.q.sigma,B.q.a, mu.q.one.over.sigma, mu.q.one.over.a, a.prior,kappa_l){
  n<-length(y)
  
  piece_1<-sum(lgamma(y+kappaCurr))-
    log(2)*sum(y+kappaCurr)-
    n*lgamma(kappaCurr)+
    0.5*t(y-kappaCurr) %*% (Z %*% mu.q.u+ X %*% mu.q.beta -log(kappaCurr)) -
    (y+kappaCurr) %*%log(cosh(0.5*c.q.alpha))
  
  
  piece_2<- -0.5*sum(mu.q.beta^2/sigmasqHYP) +
    -0.5*psych::tr(sigma.q.beta)/sigmasqHYP +0.5 * log(det(sigma.q.beta.u))
  
  piece_3 <-
    mu.q.one.over.a%*%mu.q.one.over.sigma +sum(-0.5*(kappa_l+1)*log(B.q.sigma)-log(B.q.a))
  
  ll<-piece_1+piece_2+piece_3
  
  
  return(ll)
}


mu.q.beta_marg1<-function(x,numKappaAtoms, kappaProbs,
                          mu.q.beta, sigma.q.beta){
  
  x<-as.vector(x)
  if(length(x)==1){
    sum(sapply(1:numKappaAtoms, function(y) kappaProbs[y] * dnorm(x, mu.q.beta[y,1],sqrt(sigma.q.beta[y,1]))))
    
  }else{
    x<-matrix(x,length(x),1)
    rowSums(sapply(1:numKappaAtoms, function(y) apply(x,1, function(x) kappaProbs[y] * dnorm(x, mu.q.beta[y,1],
                                                                                             sqrt(sigma.q.beta[y,1])))))
  }
}



mu.q.beta_marg2<-function(x,numKappaAtoms, kappaProbs,
                          mu.q.beta, sigma.q.beta){
  
  x<-as.vector(x)
  if(length(x)==1){
    sum(sapply(1:numKappaAtoms, function(y) kappaProbs[y] * dnorm(x, mu.q.beta[y,2],sqrt(sigma.q.beta[y,3]))))
    
  }else{
    x<-matrix(x,length(x),1)
    rowSums(sapply(1:numKappaAtoms, function(y) apply(x,1, function(x) kappaProbs[y] * dnorm(x, mu.q.beta[y,2],
                                                                                             sqrt(sigma.q.beta[y,3])))))
  }
}


plot_density_post_from_p<-function(func, p_values, expr, true_val){
  x_val<-bkde(p_values)$x
  
  plot(x_val, func(x_val), col=2, main=expr, type="l",
       ylab="approx.posterior", xlab=" ")
  lines(bkde(p_values), col=1)
  abline(v=true_val)
  
  acc<-1-0.5*sum(abs(bkde(p_values)$y- func(x_val)))/length(bkde(p_values)$y)
  
  plot_x<-quantile(bkde(p_values)$x, 0.85)
  plot_y<-quantile(bkde(p_values)$y, 0.85)
  plot_y2<-quantile(bkde(p_values)$y, 0.8)
  
  legend(
    quantile(x_val, 0.1) ,  # Shift left
    plot_y,
    c("exact (MCMC)", "VB"),
    col = c(1, 2),
    pch = NA,
    cex = 0.5,
    text.col = c(1, 2),
    bty = "n"  # Removes the legend box
  )
  
  text(plot_x, plot_y, paste0(round(acc,2),"%"), cex=2)
  text(plot_x, plot_y2, "accuracy")
  
}

mu_q1<-function(x){
  mu.q.beta_marg1(x,numKappaAtoms, kappaProbs, mu.q.beta, sigma.q.beta )
}

mu_q2<-function(x){
  mu.q.beta_marg2(x,numKappaAtoms, kappaProbs, mu.q.beta, sigma.q.beta )
}








