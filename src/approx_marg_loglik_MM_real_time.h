#ifndef APPROX_MARG_LOGLIK_MM_REAL_TIME_H
#define APPROX_MARG_LOGLIK_MM_REAL_TIME_H

double approx_marg_loglik_MM_real_time(int y,                                       int n,                                       double kappaCurr,                                       double sigsqBetaHYP,                                       arma::vec kappa_l,                                       arma::mat C,                                       double sum_y,                                       arma::vec mu_q_beta_u,                                       arma::mat sigma_q_beta_u,                                       arma::vec mu_q_one_over_sigma,                                       arma::vec mu_q_one_over_a,                                       arma::vec B_q_sigma,                                       arma::vec B_q_a,                                       arma::vec CTy,                                       arma::vec CT1,                                       double sum_lgamma_y_kappa,                                       double y_log_cosh,                                       double sum_log_cosh,                                       double s_square_sigma,                                       double c_square_mu,                                       double trace_sigma_alpha,                                       double mu_alpha_square,                                       double sum_alpha,                                        double Xmu_alpha);
#endif



