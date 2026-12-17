/************** C++ lambdaJJ function************/

/* computes the Jakkola and Jordan (2000) lambdaJJ function*/

/* Last changed 11/02/2025*/

#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]

// [[Rcpp::export]]


arma::vec lambdaJJ(arma::vec x){
  
  int n= x.n_elem;
  
  arma::vec ans(n, arma::fill::value(0.125));
  
  for( int i=0; i < n; i++){
    if(x(i)>0){ans(i)=tanh(x(i)/2)/(4*x(i));}
    
  }
  
  return ans;
}


/***************  End of lambdaJJ **************/
