
/********************* C++ function StructuredVarBayes_MixedModel **********************/

/* structured mean field variational bayes algorithm to compute the optimal approximate distributions for the mixed effect model parameters under product restriction*/

/* Last changed 23/02/2025*/


#include <RcppArmadillo.h>
#include "approx_marg_loglik_MixedModel.h"
#include "lambdaJJ.h"
// [[Rcpp::depends(RcppArmadillo)]]

// [[Rcpp::export]]


Rcpp::List StructuredVarBayes_MixedModel(arma::vec y,
                                        arma::mat X,
                                        arma::mat Z,
                                        arma::vec kappaAtoms,
                                        double sigmaBetaHYP,
                                        double s_square_sigma,
                                        arma::vec kappa_l,
                                        int maxIter,
                                        double toler){
  
    
  int numKappaAtoms= kappaAtoms.n_elem;
    int n = y.n_elem;
    int p= X.n_cols;
    int r=kappa_l.n_elem;
    int sum_kappa=Z.n_cols;
    int itnum;
    arma::vec onesVec(n, arma::fill::ones);
    double sigmasqBetaHYP= sigmaBetaHYP*sigmaBetaHYP;

    bool converged;
    
    double kappa;
    arma::vec kappaOnes(n);
    double logKappa;
    arma::vec logKappaOnes(n);
    
    arma::mat Z_tilde = join_horiz(X,Z);
    
  arma::mat mu_q_alpha(n,numKappaAtoms, arma::fill::zeros);
    arma::mat mu_q_beta_u(sum_kappa+p, numKappaAtoms, arma::fill::zeros);

    arma::vec mu_q_beta_u_col(p+sum_kappa);
   
  arma::vec c_q_alpha(n, arma::fill::ones);
    arma::cube sigma_q_beta_u(sum_kappa+p,sum_kappa+p,numKappaAtoms, arma::fill::ones);
    
    
  arma::mat mu_q_one_over_sigma(r,numKappaAtoms, arma::fill::ones);
    
  arma::mat mu_q_one_over_a(r,numKappaAtoms, arma::fill::ones);
  arma::mat B_q_sigma(r, numKappaAtoms,arma::fill::ones);
  arma::mat B_q_a(r, numKappaAtoms, arma::fill::ones);
    
    arma::mat diag_mu_q_alpha_X(n,p+sum_kappa);
    
    int ind_1;
    int ind_2;
    arma::mat sigma_beta_u_prior_inv = diagmat(arma::ones(p+sum_kappa));
    arma::vec approx_marg_logl(numKappaAtoms, arma::fill::zeros);
    double relErr;
    double approx_marg_logl_prev;
    arma::uvec stopTypes(numKappaAtoms);
    arma::mat logMLpaths(maxIter,numKappaAtoms);
    
    
    logMLpaths = 999.999*arma::ones(maxIter+1,numKappaAtoms);

    int indices_sig;

  for(int ikappa=0; ikappa < numKappaAtoms; ++ikappa){
    
     kappa = kappaAtoms(ikappa);
      logKappa=log(kappa);
      kappaOnes =kappa*onesVec;
      logKappaOnes=logKappa*onesVec;
    
      itnum=0;
      converged=FALSE;
      
      while(!converged){
         itnum=itnum+1;
      
      mu_q_alpha.col(ikappa) = 2 *(y+kappaOnes)%lambdaJJ(c_q_alpha);
       
        
         for (int j = 0 ; j < (p+sum_kappa); j++)
         {
            diag_mu_q_alpha_X.col(j) = mu_q_alpha.col(ikappa)%Z_tilde.col(j);
         }
          
          sigma_beta_u_prior_inv(arma::span(1,p),arma::span(1,p)) = sigma_beta_u_prior_inv(arma::span(1,p),arma::span(1,p)) * 1/sigmasqBetaHYP;
          
           indices_sig=p;
          
          for(int i=0; i < r; ++i){
              for(int l=0; l < kappa_l[i]; ++l){
                 
                  sigma_beta_u_prior_inv(indices_sig,indices_sig) =mu_q_one_over_sigma(i,ikappa);
                  
                  indices_sig=indices_sig+1;
              }
          }
          
    
          sigma_q_beta_u.slice(ikappa)=( Z_tilde.t() * diag_mu_q_alpha_X + sigma_beta_u_prior_inv).i();
          
          
          
          mu_q_beta_u.col(ikappa)= sigma_q_beta_u.slice(ikappa)*Z_tilde.t()*(0.5*(y-kappaOnes)+logKappa*mu_q_alpha.col(ikappa));
      
          
          
      c_q_alpha=arma::sqrt(diagvec(Z_tilde * sigma_q_beta_u.slice(ikappa)* Z_tilde.t())+ arma::square(Z_tilde* mu_q_beta_u.col(ikappa)- logKappaOnes));
      
          
          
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
         
          
         approx_marg_logl(ikappa) = approx_marg_loglik_MixedModel(y,X,Z,kappa, sigmasqBetaHYP, mu_q_beta_u.col(ikappa),
                                                                  sigma_q_beta_u.slice(ikappa), c_q_alpha, mu_q_one_over_sigma.col(ikappa), mu_q_one_over_a.col(ikappa),B_q_sigma.col(ikappa), kappa_l,B_q_a.col(ikappa),s_square_sigma);
      
          
          
         /* Check for convergence: */
   
         if (itnum>=maxIter)
         {
            converged = TRUE;
            stopTypes(ikappa) = 1;
            
         }

         if (itnum>2)
         {
             relErr = fabs((approx_marg_logl(ikappa)/approx_marg_logl_prev) - 1.0);
             if (relErr<toler)
             {
                 converged = TRUE;
                 stopTypes(ikappa) = 0;
                
             }
                  
         }
      
         logMLpaths(itnum-1,ikappa) = approx_marg_logl(ikappa);
  
         approx_marg_logl_prev = approx_marg_logl(ikappa);
         
       
    }
      
  }
    

    
   Rcpp::List MFVBresults = Rcpp::List::create(
                           Rcpp::Named("mu.q.beta.u",mu_q_beta_u),
                           Rcpp::Named("sigma.q.beta.u",sigma_q_beta_u),
                           Rcpp::Named("B.q.sigma", B_q_sigma),
                           Rcpp::Named("B.q.a",B_q_a),
                           Rcpp::Named("approx.marg.loglik",approx_marg_logl),
                           Rcpp::Named("stopTypes",stopTypes),
                           Rcpp::Named("logMLpaths",logMLpaths),
                           Rcpp::Named("mu.q.alpha",mu_q_alpha),
                           Rcpp::Named("c.q.alpha",c_q_alpha),
                           Rcpp::Named("mu.q.one.over.sigma",mu_q_one_over_sigma),
                           Rcpp::Named("mu.q.one.over.a",mu_q_one_over_a)
                                               );
  
  
  return MFVBresults;
}


/***************** End of StructuredVarBayes_MixedModel ****************/
