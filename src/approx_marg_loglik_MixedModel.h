#ifndef APPROX_MARG_LOGLIK_MIXEDMODEL_H
#define APPROX_MARG_LOGLIK_MIXEDMODEL_H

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
                                     double s_square_sigma);
#endif



