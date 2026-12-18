/******************** C++ function approx_marg_loglik_MixedModel****************/

/* computes the mean field variational bayes approximate marginal log-likelihood for negative-binomial mixed effect models */

/*  Last changed 26/03/2025  */



#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]

// [[Rcpp::export]]




double approx_marg_loglik_MixedModel(arma::vec y,
                          arma::mat X,
                          arma::mat Z,
                          double kappa,
                          double sigsqBetaHYP,
                          arma::vec mu_q_beta_u,
                          arma::mat sigma_q_beta_u,
                          arma::vec c_q_alpha,
                          arma::vec mu_q_one_over_sigma,
                          arma::vec mu_q_one_over_a,
                          arma::vec B_q_sigma,
                          arma::vec kappa_l,
                          arma::vec B_q_a,
                          double s_square_sigma){
  
  double ans;
    int n = y.n_elem;
    int p = X.n_cols;
    int r=mu_q_one_over_sigma.n_elem;
    arma::vec onesVec(n);
    arma::vec kappaOnes(n);
    arma::vec ones_r(r, arma::fill::ones);
    arma::mat C = join_horiz(X,Z);
    int indices_sig_1;
    int indices_sig_2;
    
    onesVec = arma::ones(n);
    kappaOnes = kappa*onesVec;
    
    
    ans = 0.5*dot(mu_q_beta_u.t() , (C.t() * y - kappa* C.t() * onesVec))-dot(y+kappaOnes, log(cosh(0.5*c_q_alpha)));
    
    ans=ans-0.5* sum(mu_q_beta_u(arma::span(1,p)) % mu_q_beta_u(arma::span(1,p)))/sigsqBetaHYP + 0.5*log(arma::det(sigma_q_beta_u))-0.5*arma::trace(sigma_q_beta_u(arma::span(1,p),arma::span(1,p)))/sigsqBetaHYP;
    
    
    ans =ans +sum(mu_q_one_over_sigma % B_q_sigma)-sum(mu_q_one_over_sigma%mu_q_one_over_a)-0.5*sum((kappa_l+ones_r)%log(B_q_sigma))+sum(B_q_a % mu_q_one_over_a) - sum(mu_q_one_over_a * std::pow(s_square_sigma,-2)) -sum(log(B_q_a));
    
    indices_sig_2=p-1;
   
   for(int i=0; i < r; ++i){
       indices_sig_1=indices_sig_2+1;
       indices_sig_2=p+sum(kappa_l(arma::span(0,i)))-1;
          
       ans = ans - 0.5*mu_q_one_over_sigma(i) * (sum(mu_q_beta_u(arma::span(indices_sig_1,indices_sig_2 )) % mu_q_beta_u(arma::span(indices_sig_1,indices_sig_2 ))) + arma::trace(sigma_q_beta_u(arma::span(indices_sig_1,indices_sig_2 ),arma::span(indices_sig_1,indices_sig_2 )))) ;
   }
    
    return ans;
}

/****************  End of approx_marg_loglik_MixedModel  **************************/
