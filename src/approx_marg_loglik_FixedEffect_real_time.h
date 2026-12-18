#ifndef APPROX_MARG_LOGLIK_FIXEDEFFECT_REAL_TIME_H
#define APPROX_MARG_LOGLIK_FIXEDEFFECT_REAL_TIME_H

#include <RcppArmadillo.h>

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
    double c_square_mu);


#endif