/********************* C++ function StructuredVarBayes_MM_real_time_inner **********************/

/* structured mean field variational bayes algorithm to compute the optimal approximate distributions for the mixed effect model parameters under product restriction in a real time streaming data scenario*/

/* Last changed 17/12/2026*/


#include <RcppArmadillo.h>
#include "approx_marg_loglik_MM_real_time.h"
#include "lambdaJJ.h"
// [[Rcpp::depends(RcppArmadillo)]]

// [[Rcpp::export]]


Rcpp::List StructuredVarBayes_MM_real_time_inner(arma::vec y_stream,
                                                 arma::mat C_stream,
                                                 int n_warm,
                                                 arma::vec CTy,
                                                 arma::vec CT1,
                                                 arma::vec y_log_cosh,
                                                 arma::vec sum_log_cosh,
                                                 double sum_y,
                                                 arma::vec sum_lgamma_y_kappa,
                                                 arma::vec c_q_alpha_warm,
                                                 arma::cube CTalphaC,
                                                 arma::mat CTalpha,
                                                 arma::mat mu_q_one_over_sigma,
                                                 arma::mat mu_q_one_over_a,
                                                 arma::vec kappaAtoms,
                                                 arma::cube sigma_q_beta_u,
                                                 arma::mat mu_q_beta_u,
                                                 double sigmaBetaHYP,
                                                 double s_square_sigma,
                                                 arma::vec kappa_l,
                                                 arma::vec c_square_mu,
                                                 arma::vec sum_alpha) {
    
    int numKappaAtoms= kappaAtoms.n_elem;
    int ncZ=sum(kappa_l);
    int n = y_stream.n_elem;
    int p= C_stream.n_cols - ncZ;
    int r=kappa_l.n_elem;
    double sigmasqBetaHYP= sigmaBetaHYP*sigmaBetaHYP;
    double kappa;
    double logKappa;
    double mu_q_alpha=0.0;
    
    
    arma::vec mu_q_beta_u_col(p+ncZ);
    arma::vec approx_marg_logl(numKappaAtoms);
    arma::vec trace_sigma_alpha(numKappaAtoms);
    arma::vec Xmu_alpha(numKappaAtoms);
    arma::vec mu_alpha_square(numKappaAtoms);
    
    arma::mat approx_marg_loglik_stream(numKappaAtoms, n);
    
   
    double c_q_alpha=1.0;
    arma::mat c_q_alpha_mat(numKappaAtoms, n+1);
    arma::mat mu_q_alpha_mat(numKappaAtoms, n);
    
    c_q_alpha_mat.col(0)=c_q_alpha_warm;
    
    arma::mat CTalpha_temp(p+ncZ,p+ncZ);
    arma::mat CTalphaC_temp(p+ncZ,1);
    
    arma::mat B_q_sigma(r, numKappaAtoms,arma::fill::ones);
    arma::mat B_q_a(r, numKappaAtoms, arma::fill::ones);
    
    int ind_1;
    int ind_2;
    arma::mat sigma_beta_u_prior_inv = diagmat(arma::ones(p+ncZ));

    int indices_sig;
    
    int y;
    arma::mat C;
    
    sigma_beta_u_prior_inv(arma::span(0,p-1),arma::span(0,p-1)) = sigma_beta_u_prior_inv(arma::span(0,p-1),arma::span(0,p-1)) * 1/sigmasqBetaHYP;

    for(int yy=0; yy < n; yy++){
            
        y = y_stream(yy);
        C = C_stream.row(yy).t(); /* in this way C is a column vector*/
            
        CTy = CTy + C * y;
            
        CT1 = CT1 + C;
        
        sum_y = sum_y + y;


        for(int ikappa=0; ikappa < numKappaAtoms; ++ikappa){
            kappa = kappaAtoms(ikappa);
            logKappa=log(kappa);
            
            c_q_alpha=std::sqrt(arma::as_scalar(C.t() * sigma_q_beta_u.slice(ikappa)* C)+ std::pow(arma::dot(C,mu_q_beta_u.col(ikappa))- logKappa,2));
                
            double lam = (c_q_alpha > 1e-8) ? std::tanh(0.5 * c_q_alpha) / (4.0 * c_q_alpha) : 0.125;
                mu_q_alpha = 2.0 * (y + kappa) * lam;

                indices_sig=p;
                
            for(int i=0; i < r; ++i){
                for(int l=0; l < kappa_l[i]; ++l){
                        
                        sigma_beta_u_prior_inv(indices_sig,indices_sig) =mu_q_one_over_sigma(i,ikappa);
                        
                        indices_sig=indices_sig+1;
                        /* this loop is useful for addressing the blockdiag() prior matrix*/
                }
            }
           
            sum_lgamma_y_kappa(ikappa) = sum_lgamma_y_kappa(ikappa) + lgamma(y+kappa);
             
            CTalphaC.slice(ikappa) = CTalphaC.slice(ikappa) + C * C.t() * mu_q_alpha;
        
            CTalpha.col(ikappa) = CTalpha.col(ikappa) + C * mu_q_alpha;
        
            sigma_q_beta_u.slice(ikappa)=( CTalphaC.slice(ikappa) + sigma_beta_u_prior_inv).i();
                
            mu_q_beta_u.col(ikappa)= sigma_q_beta_u.slice(ikappa)*(0.5*(CTy-kappa*CT1)+logKappa*CTalpha.col(ikappa));
                
            
                
            ind_2=p-1;
                
            for(int l=0; l < r; l++){
                    
                    ind_1=ind_2+1;
                    
                    ind_2 = p+sum(kappa_l(arma::span(0,l)))-1;
                    
                    mu_q_beta_u_col = mu_q_beta_u.col(ikappa);
                    
                    B_q_a(l,ikappa) = mu_q_one_over_sigma(l,ikappa) + std::pow(s_square_sigma,-2);
                    
                    mu_q_one_over_a(l,ikappa) = 1/B_q_a(l,ikappa);
                    
                    B_q_sigma(l,ikappa) = mu_q_one_over_a(l,ikappa)+0.5* sum(mu_q_beta_u_col(arma::span(ind_1,ind_2))%mu_q_beta_u_col(arma::span(ind_1,ind_2)))+0.5*arma::trace(sigma_q_beta_u.slice(ikappa)(arma::span(ind_1,ind_2), arma::span(ind_1,ind_2))) ;
                    
                    
                    mu_q_one_over_sigma(l,ikappa) = 0.5*(kappa_l(l)+1.0)/B_q_sigma(l,ikappa);
                    
                    
            }
            c_q_alpha_mat(ikappa,yy+1) = c_q_alpha;
                
            y_log_cosh(ikappa) = y_log_cosh(ikappa) + y*log(cosh(0.5*c_q_alpha));
        
            sum_log_cosh(ikappa) = sum_log_cosh(ikappa) +log(cosh(0.5*c_q_alpha));
        
            
            c_square_mu(ikappa) = c_square_mu(ikappa) + mu_q_alpha* c_q_alpha*c_q_alpha;                  trace_sigma_alpha(ikappa) = accu(sigma_q_beta_u.slice(ikappa) % CTalphaC.slice(ikappa));                  Xmu_alpha(ikappa) = arma::dot(mu_q_beta_u.col(ikappa), CTalpha.col(ikappa));                  mu_alpha_square(ikappa)=arma::dot(mu_q_beta_u.col(ikappa).t() * CTalphaC.slice(ikappa) , mu_q_beta_u.col(ikappa));                  sum_alpha(ikappa)= sum_alpha(ikappa)+ mu_q_alpha;      
          
                
            approx_marg_logl(ikappa)=approx_marg_loglik_MM_real_time(y,
                                                                     n_warm+yy+1,
                                                                     kappa,
                                                                     sigmasqBetaHYP,
                                                                     kappa_l,
                                                                     C,
                                                                     sum_y,
                                                                     mu_q_beta_u.col(ikappa),
                                                                   sigma_q_beta_u.slice(ikappa),
                                                                mu_q_one_over_sigma.col(ikappa),
                                                                    mu_q_one_over_a.col(ikappa),
                                                                     B_q_sigma.col(ikappa),
                                                                     B_q_a.col(ikappa),
                                                                     CTy,
                                                                     CT1,
                                                                     sum_lgamma_y_kappa(ikappa),
                                                                     y_log_cosh(ikappa),
                                                                     sum_log_cosh(ikappa),
                                                                     s_square_sigma,
                                                                     c_square_mu(ikappa),
                                                                     trace_sigma_alpha(ikappa),                                                                     mu_alpha_square(ikappa),                                                                     sum_alpha(ikappa),     
                                                                     Xmu_alpha(ikappa));
            
            approx_marg_loglik_stream(ikappa,yy) = approx_marg_logl(ikappa);
        }
        
        
        
}


    
   Rcpp::List MFVBresults = Rcpp::List::create(Rcpp::Named("mu.q.beta.u",mu_q_beta_u),
                          Rcpp::Named("sigma.q.beta.u",sigma_q_beta_u),
                          Rcpp::Named("B.q.sigma", B_q_sigma),
                          Rcpp::Named("B.q.a",B_q_a),
                          Rcpp::Named("c.q.alpha",c_q_alpha_mat),
                          Rcpp::Named("mu.q.alpha",mu_q_alpha_mat),
                          Rcpp::Named("CTy",CTy),
                          Rcpp::Named("CT1",CT1),
                          Rcpp::Named("CTalphaC",CTalphaC),
                          //Rcpp::Named("CTalpha",CTalpha),
                          Rcpp::Named("y_log_cosh",y_log_cosh),
                          Rcpp::Named("sum_log_cosh",sum_log_cosh),
                          Rcpp::Named("mu.q.one.over.sigma", mu_q_one_over_sigma),
                          Rcpp::Named("mu.q.one.over.a",mu_q_one_over_a),
                          Rcpp::Named("approx.marg.loglik",approx_marg_logl),
                          Rcpp::Named("approx.marg.loglik.stream",approx_marg_loglik_stream)
                          );
  
  
  return MFVBresults;
}
/***************** End of StructuredVarBayes_MM_real_time_inner ****************/
