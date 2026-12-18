/********************* C++ function StructuredVarBayes_FixedEffect **********************/

/* structured mean field variational bayes algorithm to compute the optimal approximate distributions for the fixed effect model parameters under product restriction*/

/* Last changed 11/02/2025*/


#include <RcppArmadillo.h>
#include "approx_marg_loglik_FixedEffect.h"
#include "lambdaJJ.h"
// [[Rcpp::depends(RcppArmadillo)]]

// [[Rcpp::export]]




Rcpp::List StructuredVarBayes_FixedEffect(arma::vec y,
                                          arma::mat X,
                                          arma::vec kappaAtoms,
                                          double sigmaBetaHYP,
                                          int maxIter,
                                          double toler){
  
  int numKappaAtoms= kappaAtoms.n_elem;
    int n = y.n_elem;
    int p= X.n_cols;
    int itNum;
    arma::vec onesVec(n, arma::fill::ones);
    double sigmasqBetaHYP= sigmaBetaHYP*sigmaBetaHYP;
    arma::mat IncX(p,p);
    IncX= diagmat(arma::ones(p));
    bool converged;
    
    double kappa;
    arma::vec kappaOnes(n);
    double logKappa;
    arma::vec logKappaOnes(n);
  
    arma::mat mu_q_alpha(n,numKappaAtoms, arma::fill::zeros);
    arma::mat mu_q_beta(p, numKappaAtoms, arma::fill::zeros);

  arma::cube sigma_q_beta(p,p,numKappaAtoms, arma::fill::zeros);
    arma::mat diag_mu_q_alpha_X(n,p);
    
  arma::vec approx_marg_logl(numKappaAtoms, arma::fill::zeros);
  
    double approx_marg_loglik_prev;
    arma::vec c_q_alpha(n, arma::fill::ones);
    arma::mat c_q_alpha_tot(n,numKappaAtoms);
    arma::mat logMLpaths(maxIter,numKappaAtoms);
    arma::uvec stopTypes(numKappaAtoms);
    double relErr;
    /**********************/
    logMLpaths = 999.999*arma::ones(maxIter,numKappaAtoms);
    /**********************/

    
  for(int ikappa=0; ikappa < numKappaAtoms; ++ikappa){
    
     kappa = kappaAtoms(ikappa);
       logKappa=log(kappa);
       kappaOnes =kappa*onesVec;
       logKappaOnes=logKappa*onesVec;
     
       itNum=0;
       converged=FALSE;
       
       while(!converged){
          itNum=itNum+1;
      
      mu_q_alpha.col(ikappa) = 2 *(y+kappaOnes)%lambdaJJ(c_q_alpha);
           
           for (int j = 0 ; j < p; j++)
           {
              diag_mu_q_alpha_X.col(j) = mu_q_alpha.col(ikappa)%X.col(j);
           }
         
      
      sigma_q_beta.slice(ikappa)=inv( X.t() * diag_mu_q_alpha_X + IncX/sigmasqBetaHYP);
      
    
      mu_q_beta.col(ikappa)= sigma_q_beta.slice(ikappa)*X.t()*(0.5*(y-kappaOnes)+logKappa*mu_q_alpha.col(ikappa));
           
      
      c_q_alpha=arma::sqrt(diagvec(X * sigma_q_beta.slice(ikappa)* X.t()) + arma::square(X* mu_q_beta.col(ikappa) - logKappaOnes));

    
      
         approx_marg_logl(ikappa) = approx_marg_loglik_FixedEffect(y,X,kappa, sigmasqBetaHYP, mu_q_beta.col(ikappa), sigma_q_beta.slice(ikappa), c_q_alpha);
           if (itNum>=maxIter)
           {
              converged = TRUE;
              stopTypes(ikappa) = 1;
              c_q_alpha_tot.col(ikappa) = c_q_alpha;
           }

           if (itNum>2)
           {
               relErr = fabs(arma::as_scalar((approx_marg_logl(ikappa)/approx_marg_loglik_prev) - 1.0));
              
              if (relErr<toler)
              {
                 converged = TRUE;
                 stopTypes(ikappa) = 0;
                 c_q_alpha_tot.col(ikappa) = c_q_alpha;
              }
           }
      
      approx_marg_loglik_prev=approx_marg_logl(ikappa);
           
      logMLpaths(itNum-1,ikappa) = approx_marg_logl(ikappa);
      
    }
  }
    
   Rcpp::List MFVBresults = Rcpp::List::create(Rcpp::Named("mu.q.beta",mu_q_beta),
                                              Rcpp::Named("sigma.q.beta",sigma_q_beta),
                                              Rcpp::Named("approx.marg.loglik",approx_marg_logl),
                                               Rcpp::Named("stopTypes",stopTypes),
                                               Rcpp::Named("mu.q.alpha",mu_q_alpha),
                                               Rcpp::Named("c.q.alpha",c_q_alpha_tot),
                                               Rcpp::Named("logMLpaths",logMLpaths));
  
  
  return MFVBresults;
}


/***************** End of StructuredVarBayes_FixedEffect ****************/
