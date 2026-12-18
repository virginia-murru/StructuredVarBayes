/********************* StructuredVarBayes_FixedEffect_real_time_inner **********************/
/***LAST MODIFIED 18/12/2026****/
#include <RcppArmadillo.h>
#include "approx_marg_loglik_FixedEffect_real_time.h"
// [[Rcpp::depends(RcppArmadillo)]]



// [[Rcpp::export]]

Rcpp::List StructuredVarBayes_FixedEffect_real_time_inner(arma::vec y_stream, 
                                                          int n_warm,
 							  							  arma::mat X_stream,
    													  arma::vec XTy, 
														  arma::vec XT1,
    												   	  arma::vec sum_lgamma_y_kappa, 
														  arma::vec y_log_cosh, 
												       	  arma::vec sum_log_cosh,
    													  arma::vec c_q_alpha_warm, 
														  double sum_y,
    													  arma::cube XTalphaX,        
 											  			  arma::mat  XTalpha,   
   														  arma::vec kappaAtoms,
												          arma::cube sigma_q_beta, 
    													  arma::mat  mu_q_beta,
    													  double sigmaBetaHYP,
    													  arma::vec sum_alpha,
    													  arma::vec c_square_mu){ 
  
  int numKappaAtoms= kappaAtoms.n_elem;
  int n = y_stream.n_elem;
  int p = X_stream.n_cols;
  double sigsqBetaHYP = sigmaBetaHYP * sigmaBetaHYP;
  double kappa;
  double logKappa;
  double mu_q_alpha=0.0;
 
   arma::vec approx_marg_logl(numKappaAtoms);
   arma::vec trace_sigma_alpha(numKappaAtoms);
   arma::vec Xmu_alpha(numKappaAtoms);
   arma::vec mu_alpha_square(numKappaAtoms);
   arma::mat approx_marg_loglik_stream(n-n_warm+1,numKappaAtoms);
    
   
    double c_q_alpha=1.0;
    arma::mat c_q_alpha_mat(numKappaAtoms, n+1);
    arma::mat mu_q_alpha_mat(numKappaAtoms, n);
    
    c_q_alpha_mat.col(0)=c_q_alpha_warm;
    
    arma::mat sigma_beta_prior_inv = diagmat(arma::ones(p));
    
    int y;
    arma::mat X;
    
    sigma_beta_prior_inv = sigma_beta_prior_inv * 1/sigsqBetaHYP;

  for(int yy=0; yy < n; yy++){
            
        y = y_stream(yy);
        X = X_stream.row(yy).t(); /* in this way C is a column vector*/
            
        XTy = XTy + X * y;
            
        XT1 = XT1 + X;
        
        sum_y = sum_y + y;
    
     for(int ikappa=0; ikappa < numKappaAtoms; ++ikappa){

            kappa = kappaAtoms(ikappa);
            logKappa=log(kappa);
            
            c_q_alpha=std::sqrt(arma::as_scalar(X.t() * sigma_q_beta.slice(ikappa)* X)+ std::pow(arma::dot(X,mu_q_beta.col(ikappa))- logKappa,2));
                
            double lam = (c_q_alpha > 1e-8) ? std::tanh(0.5 * c_q_alpha) / (4.0 * c_q_alpha) : 0.125;
                mu_q_alpha = 2.0 * (y + kappa) * lam;
      
            sum_lgamma_y_kappa(ikappa) = sum_lgamma_y_kappa(ikappa) + lgamma(y+kappa);
             
            XTalphaX.slice(ikappa) = XTalphaX.slice(ikappa) + X * X.t() * mu_q_alpha;
        
            XTalpha.col(ikappa) = XTalpha.col(ikappa) + X * mu_q_alpha;
        
            sigma_q_beta.slice(ikappa)=( XTalphaX.slice(ikappa) + sigma_beta_prior_inv).i();
                
            mu_q_beta.col(ikappa)= sigma_q_beta.slice(ikappa)*(0.5*(XTy-
                                   kappa*XT1)+logKappa*XTalpha.col(ikappa));
                
            c_q_alpha_mat(ikappa,yy+1) = c_q_alpha;
                
            y_log_cosh(ikappa) = y_log_cosh(ikappa) + y*log(cosh(0.5*c_q_alpha));
        
            sum_log_cosh(ikappa) = sum_log_cosh(ikappa) +log(cosh(0.5*c_q_alpha));
            
            c_square_mu(ikappa) = c_square_mu(ikappa) + mu_q_alpha* c_q_alpha*c_q_alpha;
      
            trace_sigma_alpha(ikappa) = accu(sigma_q_beta.slice(ikappa) % 
                                        XTalphaX.slice(ikappa));
      
            Xmu_alpha(ikappa) = arma::dot(mu_q_beta.col(ikappa), XTalpha.col(ikappa));
      
            mu_alpha_square(ikappa)=arma::dot(mu_q_beta.col(ikappa).t() *
                                    XTalphaX.slice(ikappa) , mu_q_beta.col(ikappa));
      
            sum_alpha(ikappa)= sum_alpha(ikappa)+ mu_q_alpha;

            approx_marg_logl(ikappa)= approx_marg_loglik_FixedEffect_real_time(n+yy+1,
								kappa,
								sigsqBetaHYP,
								mu_q_beta.col(ikappa),
								sigma_q_beta.slice(ikappa),
				       			sum_lgamma_y_kappa(ikappa), 									                                        XTy, XT1, sum_y,
					  		    y_log_cosh(ikappa),
								sum_log_cosh(ikappa),
								trace_sigma_alpha(ikappa),
    							Xmu_alpha(ikappa),
     							mu_alpha_square(ikappa),
    							sum_alpha(ikappa),
    							c_square_mu(ikappa));

     approx_marg_loglik_stream(yy,ikappa) = approx_marg_logl(ikappa);

    }
  }
  
  return Rcpp::List::create(
    Rcpp::Named("approx.marg.loglik") = approx_marg_logl,
    Rcpp::Named("approx.marg.loglik.stream") = approx_marg_loglik_stream,
    Rcpp::Named("mu.q.beta") = mu_q_beta,
    Rcpp::Named("sigma.q.beta") = sigma_q_beta,
    Rcpp::Named("XTy") = XTy, 
    Rcpp::Named("XT1") = XT1, 
    Rcpp::Named("sum_y") = sum_y,
    Rcpp::Named("c.q.alpha") = c_q_alpha_mat, 
    Rcpp::Named("mu.q.alpha") = mu_q_alpha_mat,
    Rcpp::Named("sum_lgamma_y_kappa") = sum_lgamma_y_kappa,
    Rcpp::Named("y_log_cosh") = y_log_cosh, 
    Rcpp::Named("sum_log_cosh") = sum_log_cosh,
    Rcpp::Named("XTalphaX") = XTalphaX,
    Rcpp::Named("XTalpha") = XTalpha,
    Rcpp::Named("sum_alpha") = sum_alpha,
    Rcpp::Named("c_square_mu") = c_square_mu);

               
}
