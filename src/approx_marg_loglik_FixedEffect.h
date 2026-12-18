#ifndef APPROX_MARG_LOGLIK_FIXEDEFFECT_H
#define APPROX_MARG_LOGLIK_FIXEDEFFECT_H

double approx_marg_loglik_FixedEffect(arma::vec y,
                                      arma::mat X,
                                      double kappaCurr,
                                      double sigmasqBetaHYP,
                                      arma::vec mu_q_beta,
                                      arma::mat sigma_q_beta,
                                      arma::vec c_q_alpha);
#endif



