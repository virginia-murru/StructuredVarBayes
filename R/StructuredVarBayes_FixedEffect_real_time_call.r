########################### R function StructuredVarBayes_FixedEffect_real_time_call #####################
# CALL TO THE CPP FUNCTION
# Last changed: 03/12/2026


StructuredVarBayes_FixedEffect_real_time_call <- function(y_stream, X_stream, n_warm, kappaAtoms,
                                                          sigmaBetaHYP, maxiter, toler){
  
  numKappaAtoms <- length(kappaAtoms)
  n <- length(y_stream)
  X  <- X_stream[1:n_warm, ]
  y_warm <- y_stream[1:n_warm]
  p  <- ncol(X)
  
  WarmObj <- NegBinRegMFVB_FixedEffect(y_warm, X, sigmaBetaHYP, kappaAtoms, maxiter, toler)
  
  mu.q.beta    <- WarmObj$mu.q.beta
  sigma.q.beta <- WarmObj$sigma.q.beta
  mu.q.alpha   <- WarmObj$mu.q.alpha[iw, , drop = FALSE]    
  c.q.alpha    <- WarmObj$c.q.alpha[iw, , drop = FALSE]     
  
  Xty <- crossprod(X, y_warm)
  Xt1 <- matrix(colSums(X), p, 1)
  sum_y <- sum(y_warm)
  
  sum_lgamma_y_kappa <- sapply(kappaAtoms, function(kappa) sum(lgamma(y_warm + kappa)))
  y_log_cosh         <- sapply(1:numKappaAtoms, function(k) sum(y_warm *log(cosh(0.5*c.q.alpha[, k]))))
  sum_log_cosh       <- sapply(1:numKappaAtoms, function(k) sum(log(cosh(0.5*(c.q.alpha[, k])))))
  
  XTalphaX <- array(NA, dim = c(p, p, numKappaAtoms))
  for (k in 1:numKappaAtoms) XTalphaX[, , k] <- crossprod(X, X * mu.q.alpha[, k])
  XTalpha <- matrix(sapply(1:numKappaAtoms, function(k) crossprod(X, mu.q.alpha[, k])),
                    p, numKappaAtoms)
  
  sum_mu_alpha    <- colSums(mu.q.alpha)
  sum_mu_alpha_c2 <- colSums(mu.q.alpha * c.q.alpha^2)
  
  InnerObj <- StructuredVarBayes_FixedEffect_real_time_inner(
    y_stream[(n_warm + 1):n], 
    n_warm, X_stream[(n_warm + 1):n,],
    Xty, Xt1,
    sum_lgamma_y_kappa, y_log_cosh, sum_log_cosh,
    c.q.alpha[n_warm,], sum_y,
    XTalphaX, XTalpha,
    kappaAtoms, 
    sigma.q.beta, mu.q.beta,
    sigmaBetaHYP,
    sum_mu_alpha, sum_mu_alpha_c2)
  
  return(list(approx.marg.loglik         = as.vector(InnerObj$approx.marg.loglik),
              approx.marg.loglik_stream  = InnerObj$approx.marg.loglik.stream,
              mu.q.beta                  = InnerObj$mu.q.beta,
              sigma.q.beta               = InnerObj$sigma.q.beta,
              XTy                        = InnerObj$XTy,
              XT1                        = InnerObj$XT1,
              c.q.alpha                  = t(InnerObj$c.q.alpha[, -1]),
              mu.q.alpha                 = t(InnerObj$mu.q.alpha),
              y_log_cosh                 = InnerObj$y_log_cosh,
              sum_log_cosh               = InnerObj$sum_log_cosh,
              sum_lgamma_y_kappa         = InnerObj$sum_lgamma_y_kappa,
              sum_alpha                  = InnerObj$sum_alpha,
              c_square_mu                = InnerObj$c_square_mu,
              sum_y                      = InnerObj$sum_y,
              XTalphaX                   = InnerObj$XTalphaX,
              XTalpha                    = InnerObj$XTalpha
))
}
################### END OF StructuredVarBayes_FixedEffect_real_time_call ###################
