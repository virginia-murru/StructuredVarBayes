/********** C++ function: approxLogML **********/

/* Computes the mean field variational bayes approximate 
   marginal log-likelihood for Negative-Binomial regression. */

/*  Last changed: 14 FEB 2025  */

#include <RcppArmadillo.h>

using namespace Rcpp;

// [[Rcpp::export]]

double approxLogML(arma::vec y,arma::mat X,double kappa,
                   double sigmaBetaHYP,arma::vec mu_q_beta,
                   arma::mat Sigma_q_beta,arma::vec c_q_alpha)
{
   /* Declare non-input objects: */
  
   int n = y.n_elem;
   double sigsqBetaHYP;
   arma::vec onesVec;
   arma::vec kappaOnes;
   double ans;

   /* Compute the approximate marginal log-likelihood: */

   sigsqBetaHYP = sigmaBetaHYP*sigmaBetaHYP;
   onesVec = arma::ones(n);
   kappaOnes = kappa*onesVec;
  
    ans = (sum(lgamma(y + kappaOnes)) - log(2.0)*sum(y + kappaOnes) - n*lgamma(kappa) - 0.5*sum(mu_q_beta%mu_q_beta)/sigsqBetaHYP -
          0.5*arma::trace(Sigma_q_beta)/sigsqBetaHYP +
           0.5*log(arma::det(Sigma_q_beta)) +
           0.5*dot((y - kappaOnes),(X*mu_q_beta) - log(kappa)*onesVec) -
          dot(y + kappaOnes,log(cosh(0.5*c_q_alpha))));
   
   
    
    
   return ans;
}

/************ End of approxLogML ************/
