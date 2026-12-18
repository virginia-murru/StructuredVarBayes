/********************* approx_marg_loglik_FixedEffect_real_time **********************/
/***LAST MODIFIED 18/12/2026****/


#include <RcppArmadillo.h>
#include "approx_marg_loglik_FixedEffect_real_time.h"

// [[Rcpp::export]]

double approx_marg_loglik_FixedEffect_real_time(
    int n, double kappa, 
    double sigsqBetaHYP,
    arma::vec mu_q_beta, 
    arma::mat sigma_q_beta,
    double sum_lgamma_y_kappa,
    arma::vec XTy, 
    arma::vec XT1, double sum_y,
    double y_log_cosh, double sum_log_cosh,
    double trace_sigma_alpha,
    double Xmu_alpha,
    double mu_alpha_square,
    double sum_alpha,
    double c_square_mu){        

  double logKappa=log(kappa);

  double ans = (sum_lgamma_y_kappa - n * std::log(2.0) * kappa
             - n * std::lgamma(kappa)
             + 0.5 * arma::dot(XTy - kappa * XT1, mu_q_beta)
             - 0.5 * logKappa * sum_y + 0.5 * n * kappa * logKappa
             - y_log_cosh - kappa * sum_log_cosh
             - 0.5 * arma::dot(mu_q_beta, mu_q_beta) / sigsqBetaHYP
             + 0.5 * arma::log_det_sympd(sigma_q_beta)
             - 0.5 * arma::trace(sigma_q_beta) / sigsqBetaHYP
	     -0.5* (trace_sigma_alpha
             + mu_alpha_square
             - 2.0 * logKappa * Xmu_alpha
             + logKappa * logKappa * sum_alpha - c_square_mu));

 
  return ans;
}
/************ END OF approx_marg_loglik_FixedEffect_real_time *********/
