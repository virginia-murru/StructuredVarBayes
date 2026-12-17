/******************** C++ function approx_marg_loglik****************/

/* computes the mean field variational bayes approximate marginal log-likelihood for negative-binomial fixed effect models */

/*  Last changed 11/02/2025  */



#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]

// [[Rcpp::export]]




double approx_marg_loglik_FixedEffect(arma::vec y,
                          arma::mat X,
                          double kappa,
                          double sigmasqBetaHYP,
                          arma::vec mu_q_beta,
                          arma::mat sigma_q_beta,
                          arma::vec c_q_alpha){
  
  double ans;
    int n = y.n_elem;
    int p=X.n_cols;
    arma::vec onesVec(n);
    arma::vec kappaOnes(n);
    
    onesVec = arma::ones(n);
    kappaOnes = kappa*onesVec;

  
    ans = sum(lgamma(y+kappaOnes)) - log(2.0) *n*kappa;
    
    ans = ans -n * lgamma(kappa) -0.5* sum(mu_q_beta % mu_q_beta)/sigmasqBetaHYP;
    
     ans =ans -0.5*arma::trace(sigma_q_beta)/sigmasqBetaHYP + 0.5*log(arma::det(sigma_q_beta));
    
     ans =ans+ 0.5*dot((y-kappaOnes),(X * mu_q_beta) -
                             log(kappa)*onesVec) -dot(y+kappaOnes, log(cosh(0.5*c_q_alpha)));
    
  
    
    return ans;
}

/****************  End of approx_marg_loglik  **************************/
