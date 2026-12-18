/******************** C++ function approx_marg_loglik_MM_real_time****************/

/* computes the mean field variational bayes approximate log-likelihood for the real-time  negative-binomial mixed-effect model */

/*  Last changed 17/12/2026  */


#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]

// [[Rcpp::export]]

double approx_marg_loglik_MM_real_time(int y,
                                       int n,
                                       double kappaCurr,
                                       double sigsqBetaHYP,
                                       arma::vec kappa_l,
                                       arma::mat C,
                                       double sum_y, 
                                       arma::vec mu_q_beta_u,
                                       arma::mat sigma_q_beta_u,
                                       arma::vec mu_q_one_over_sigma,
                                       arma::vec mu_q_one_over_a,
                                       arma::vec B_q_sigma,
                                       arma::vec B_q_a,
                                       arma::vec CTy,
                                       arma::vec CT1,
                                       double sum_lgamma_y_kappa,
                                       double y_log_cosh,
                                       double sum_log_cosh,
                                       double s_square_sigma,
                                       double c_square_mu,
                                       double trace_sigma_alpha,
                                       double mu_alpha_square,
                                       double sum_alpha, 
                                       double Xmu_alpha){
  
    double ans;
    int p = mu_q_beta_u.n_elem - sum(kappa_l);
    int r=mu_q_one_over_sigma.n_elem;
    arma::vec ones_r(r, arma::fill::ones);
    int indices_sig_2;
    int indices_sig_1;
    
    
    ans =  sum_lgamma_y_kappa - log(2.0)*n*kappaCurr- 
      n*lgamma(kappaCurr)- 0.5*log(kappaCurr)*sum_y+ n*0.5*kappaCurr*log(kappaCurr)+
    + 0.5 * arma::dot(CTy - kappaCurr*CT1, mu_q_beta_u)-y_log_cosh - kappaCurr*sum_log_cosh+
           0.5* c_square_mu +
    - 0.5*(trace_sigma_alpha + mu_alpha_square + sum_alpha*pow(log(kappaCurr),2)+
             - 2*log(kappaCurr)*Xmu_alpha);
  
    
    ans = ans - 0.5* sum(mu_q_beta_u(arma::span(0,p-1)) % mu_q_beta_u(arma::span(0,p-1)))/sigsqBetaHYP + 0.5*log(arma::det(sigma_q_beta_u)) -0.5*arma::trace(sigma_q_beta_u(arma::span(0,p-1),arma::span(0,p-1)))/sigsqBetaHYP;
    
    ans =ans +sum(mu_q_one_over_sigma % B_q_sigma)-sum(mu_q_one_over_sigma%mu_q_one_over_a)-0.5*sum((kappa_l+ones_r)%log(B_q_sigma))+sum(B_q_a % mu_q_one_over_a) - sum(mu_q_one_over_a * std::pow(s_square_sigma,-2)) -sum(log(B_q_a));
    
    indices_sig_2=p-1;
   
   for(int i=0; i < r; ++i){
       indices_sig_1=indices_sig_2+1;
       indices_sig_2=p+sum(kappa_l(arma::span(0,i)))-1;
          
       ans = ans - 0.5*mu_q_one_over_sigma(i) * (sum(mu_q_beta_u(arma::span(indices_sig_1,indices_sig_2 )) % mu_q_beta_u(arma::span(indices_sig_1,indices_sig_2 ))) + arma::trace(sigma_q_beta_u(arma::span(indices_sig_1,indices_sig_2 ),arma::span(indices_sig_1,indices_sig_2 )))) ;
       
   }
    
    return ans;
}

/****************  End of approx_marg_loglik_MM_real_time  **************************/
