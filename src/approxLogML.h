#ifndef APPROXLOGML_H
#define APPROXLOGML_H
   double approxLogML(arma::vec y,arma::mat X,double kappa,
                      double sigmaBetaHYP,arma::vec mu_q_beta,
                      arma::mat Sigma_q_beta,arma::vec c_q_alpha);
#endif
