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
    std::memcpy(state.colptr(0), st.memptr(), K * sizeof(a_uint));
    std::memcpy(state.colptr(1), av.memptr(), K * sizeof(a_uint));
    probability=p;
  }
  // Constructor overloaded.
  // This version takes pointers to raw memory instead of aram::uvec as parameters
  StateProb(const a_uint* st, double p, const a_uint* av, a_uint K):state(K, 2){
    std::memcpy(state.colptr(0), st, K * sizeof(a_uint));
    std::memcpy(state.colptr(1), av, K * sizeof(a_uint));
    probability=p;
  }
  // operator<() definition. Needed to use std::map<StateProb, ...> 
  bool operator<(const StateProb & o) const {
    a_uint total_elements = state.n_elem;
    const a_uint* p1 = state.memptr();
    const a_uint* p2 = o.state.memptr();
    for (a_uint i = 0; i < total_elements; ++i) {
      if (p1[i] != p2[i]) {
        return p1[i] < p2[i];
      }
    }
    return probability < o.probability;
  }  
  //// Attributes
  arma::umat state;
  double probability;
};

// map using a StateProb object as key type and the number of duplicates of this object as value
typedef std::map<StateProb, a_uint>  state_prob_map;
