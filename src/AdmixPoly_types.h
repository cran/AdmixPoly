#include <RcppArmadillo.h>

// for convenience, define a short alias of type arma::uword (armadillo unsigned integer) 
typedef arma::uword a_uint;
// NB: In RcppArmadillo context only, type 'arma::uword' is actually a typedef of 'unsigned int',
//     BUT this would not be true using the pure C++ armadillo library.
//     See https://arma.sourceforge.net/docs.html#uword

struct StateProb {
  
  // Constructor.
  // state (st) and available (av) parameters are aram::uvec objects 
  StateProb(const arma::uvec & st, double p, const arma::uvec & av):state(st.n_elem, 2){
    a_uint K = st.n_elem;
    // fill state (first column of the umat)
    std::memcpy(&(state.at(0)), &(st.at(0)), K*sizeof(a_uint));
    // fill available (second column of the umat)
    std::memcpy(&(state.at(K)), &(av.at(0)), K*sizeof(a_uint));
    probability=p;
  }
  // Constructor overloaded.
  // This version takes pointers to raw memory instead of aram::uvec as parameters
  StateProb(const a_uint* st, double p, const a_uint* av, a_uint K):state(K, 2){
    // fill state (first column of the umat)
    std::memcpy(&(state.at(0)), st, K*sizeof(a_uint));
    // fill available (second column of the umat)
    std::memcpy(&(state.at(K)), av, K*sizeof(a_uint));
    probability=p;
  }
  // operator<() definition. Needed to use std::map<StateProb, ...> 
  bool operator<(const StateProb & o) const {
    a_uint l=o.state.n_elem, i=0;
    const a_uint* p1 = &(state.at(0));
    const a_uint* p2 = &(o.state.at(0));
    while(i < l){
      a_uint n1 = p1[i];
      a_uint n2 = p2[i];
      // a_uint n1 = sp1.state.at(i);
      // a_uint n2 = sp2.state.at(i);
      if(n1 != n2) return n1 < n2;
      i++;
    }
    return probability < o.probability;
  }  
  //// Attributes
  // For optmisation purpose when comparing two StateProb,
  // state and available are stored in a two columns arma::umat
  // 1st col corresponds to state
  // 2nd col corresponds to available
  arma::umat state;
  double probability;
};

// map using a StateProb object as key type and the number of duplicates of this object as value
typedef std::map<StateProb, a_uint>  state_prob_map;
