#ifndef ADMIX_UTILS_H
#define ADMIX_UTILS_H
#include <vector>
#include <map>
#include <unordered_map>
// #include <RcppArmadillo.h>
#include "AdmixPoly_types.h"
using namespace Rcpp;


 //' Function returning the memory address of a NumericVector within a
 //' Rcpp::List or Rcpp::dataFrame
 //'
 //' @param l
 //' Rcpp::List or Rcpp::DataFrame
 //' @param i
 //' Element index (or column index) within the list (or dataframe)
 //' @param nelem
 //' Number of elements in the NumericVector
 //' @return memory address
inline double* getNumVecAddr(const List& l, int i, int* nelem = NULL){
  // 1. Extract the underlying element as a generic SEXP 
  SEXP s = l[i];
  // 2. Fetch the length safely using native R-internals macros
  if(nelem != NULL) {
    *nelem = static_cast<int>(Rf_xlength(s));
  }
  // 3. Return the direct, permanent memory address of the real R vector data buffer
  return REAL(s);
}

 
 //' Function returning the memory address of a matrix within a Rcpp::List
 //'
 //' @param l1
 //' Rcpp::List
 //' @param i
 //' the index of the matrix in the list
 //' @param ncol
 //' the number of matrix columns
 //' @return memory address
inline double* getNumMatrixAddr(const List& l, int i, int* ncol = NULL){
  // 1. Extract the matrix element as a raw R SEXP pointer
  SEXP s = l[i];
  // 2. Fetch the number of columns safely using R's internal API
  if(ncol != NULL) {
    *ncol = static_cast<int>(Rf_ncols(s));
  }
  // 3. Return the persistent raw memory address of the matrix data buffer
  return REAL(s);
}


 //' Function finding the positions of a target string in a std::vector<std::string>
 //'
 //' @param x
 //' std::vector<std::string>
 //' @param target
 //' Target std::string
 //' @return std::vector<int> with positions
inline std::vector<int> FindPositions(const std::vector<std::string>& x, const std::string& target) {
  // Initialize vector of indices
  std::vector<int> result;
  result.reserve(x.size());
  int i = 0;
  // Loop through vector
  for (const auto& elem : x) {
    if (elem == target) result.push_back(i);
    i++;
  }
  // Return vector of indices
  return result;
}
 

 //' Function splitting String according to pattern
 //'
 //' @param x
 //' std::string to be split
 //' @param pattern
 //' std::string splitting pattern
 //' @return Split CharacterVector
inline std::vector<std::string> StringSplit(const std::string& x, const std::string& pattern) {
  // Initial quantities
  std::vector<std::string> result;
  result.reserve(x.length());
  // New version
  size_t pos = 0;
  size_t prev_pos = 0;
  // Find the pattern and split
  while ((pos = x.find(pattern, prev_pos)) != std::string::npos) {
    result.push_back(x.substr(prev_pos, pos - prev_pos));
    prev_pos = pos + pattern.length();
  }
  // Add the remaining string
  if (prev_pos < x.length()) {
    result.push_back(x.substr(prev_pos));
  }
  return result;
}


 //' Function extracting unique elements from a std::vector<std::string>
 //'
 //' @param x
 //' List of std::vector<std::string>
 //' @return std::vector<std::string> with unique elements
inline std::vector<std::string> UniqueString(const std::vector<std::string>& x) {
  // Create an unordered_set to store unique elements
  std::unordered_set<std::string> unique_elements;
  // Create an empty std::vector<std::string> to store the result
  std::vector<std::string> result;
  // Iterate through each element in the current CharacterVector
  for (const auto& element : x) {
    // Skip the element if NA
    if (element == "NA") continue;
    // If the element is not in the unique_elements set
    if (unique_elements.find(element) == unique_elements.end()) {
      // Insert the element into the unique_elements set
      unique_elements.insert(element);
      result.push_back(element);
    }
  }
  return result;
}



 //' Function determining the unique list of integer vectors
 //'
 //' @param v
 //' List of integer vectors (std::vector<std::vector<int>>)
 //' @param ids
 //' position of each element of v in v_unique
 //' @return std::vector<std::vector<int>> with unique elements
 inline std::vector<std::vector<a_uint>> UniqueIntList(const std::vector<std::vector<a_uint>>& v,
                                                       std::vector<a_uint>& ids) {
   // Initial quantities
   std::vector<std::vector<a_uint>> v_unique;
   v_unique.reserve(v.size());
   std::map<std::vector<a_uint>, a_uint> unique_map;
   size_t n_elements = v.size();
   // Loop through vector elements
   for (size_t i = 0; i < n_elements; ++i) {
     const auto& v_i = v[i];
     auto [iterator, inserted] = unique_map.try_emplace(v_i, static_cast<a_uint>(v_unique.size()));
     if (inserted) {
       v_unique.push_back(v_i);
     }
     ids[i] = iterator->second;
   }
   v_unique.shrink_to_fit();
   return v_unique;
 }


 //' Function computing the Binomial coefficient
 //'
 //' @param n
 //' @param k
 //' @return Binomial coefficient
inline a_uint BinomialCoefficient(const a_uint n, const a_uint k) {
  // Optimization: C(n, k) == C(n, n - k). Use the smaller k to minimize loop steps.
  a_uint real_k = k;
  if (real_k > n) return 0;
  if (real_k > n / 2) real_k = n - real_k;
  if (real_k == 0) return 1;
  a_uint res = 1;
  for (a_uint i = 1; i <= real_k; ++i) res = (res * (n - i + 1)) / i;
  return res;
}

 //' Function computing the Binomial probability
 //'
 //' @param x
 //' @param size
 //' @param prob
 //' @return Binomial probability
inline double BinomialProb(const a_uint x, const a_uint size, const double prob) {
  if (x > size) return 0.0;
  if (prob <= 0.0) return (x == 0) ? 1.0 : 0.0;
  if (prob >= 1.0) return (x == size) ? 1.0 : 0.0;
  double logCoeff = std::lgamma(size + 1) - std::lgamma(x + 1) - std::lgamma(size - x + 1);
  return std::exp(logCoeff + static_cast<double>(x) * std::log(prob) + 
                  static_cast<double>(size - x) * std::log1p(-prob));
}


 //' Function computing the Multinomial coefficient
 //'
 //' @param x
 //' @param prob
 //' @return Multinomial coefficient
inline int MultinomialCoef(const arma::vec& x) {
  double n = arma::accu(x);
  if (n <= 0.0) return 1;
  double coef = std::lgamma(n + 1);
  for (arma::uword i = 0; i < x.n_elem; i++) {
    coef -= std::lgamma(x[i] + 1);
  }
  return static_cast<a_uint>(std::round(std::exp(coef)));
}


 //' Function computing the Multinomial probability
 //'
 //' @param x
 //' @param prob
 //' @return Multinomial probability
inline double MultinomialProb(const arma::urowvec& x, const arma::vec& p) {
  double n = static_cast<double>(arma::accu(x));
  if (n <= 0.0) return 1.0;
  double logpdf = std::lgamma(n + 1);
  for (arma::uword i = 0; i < x.n_cols; i++) {
    if (x[i] > 0) {
      if (p[i] <= 0.0) return 0.0; 
      logpdf += static_cast<double>(x[i]) * std::log(p[i]) - std::lgamma(static_cast<double>(x[i]) + 1);
    }
  }
  return std::exp(logpdf);
}



 //' Function simplifying the transition probability matrix
 //'
 //' @param TransProb
 //' Transition probability matrix (arma::mat)
 //' @param States
 //' Vector of state identifiers according to which simplify
 //' @return Simplified transition probability matrix
inline arma::mat SimplifyTransProb(const arma::mat& TransProb,
                                   const std::vector<a_uint>& States){
 // Initial quantities
 a_uint M = TransProb.n_rows;
 auto Sinit = std::max_element(States.begin(),States.end());
 a_uint S = *Sinit + 1;
 // Addition over rows and columns
 arma::mat res_temp(S,M, arma::fill::zeros);
 for(a_uint r = 0; r < M; ++r){
   a_uint target_row = States[r];
   res_temp.row(target_row) += TransProb.row(r);
 }
 arma::mat res(S,S, arma::fill::zeros);
 for(a_uint c = 0; c < M; ++c){
   a_uint target_col = States[c];
   res.col(target_col) += res_temp.col(c);
 }
 // Standardization
 arma::vec res_sum = arma::sum(res,1);
 for(a_uint s = 0; s < S; s++){
   double total = res_sum.at(s);
   if (total > 0.0) {
     res.row(s) /= total;
   }
 }
 return res;
}


 //' Function generating a unique key from a ancestry dosage state
 //'
 //' @param u
 //' Ancestry dosage row::vec
 //' @param P
 //' Ploidy
 //' @return Unique key
inline a_uint StateToCoord(const a_uint* u, const a_uint K, const a_uint P) {   
  a_uint res = 0;
  a_uint k = 0;
  a_uint cpt = 0;
  
  for(a_uint p = 0; p < P; p++) {
    while(k < K && u[k]==0) k++;
    if (k >= K) break;
    res = res * K + k;
    cpt++;
    if(cpt == u[k]) { 
      k++ ; 
      cpt = 0; 
    }
  }
  return res;
  ////// Example with P = 6 ; K=5 ; u: 3 0 2 1 0
  // p    k   res              cpt     k   cpt
  // 0    0   0 * 5 + 0 = 0    0+1=1   0   1
  // 1    0   0 * 5 + 0 = 0    1+1=2   0   2
  // 2    0   0 * 5 + 0 = 0    2+1=3   1   0
  // 3    2   0 * 5 + 2 = 2    0+1=1   2   1
  // 4    2   2 * 5 + 2 = 12   1+1=2   3   0
  // 5    3  12 * 5 + 3 = 63   0+1=1   4   0
  // res = 63
}


 //' Function to apply one recombination to ancestry states
 //'
 //' @param StateProbInput
 //' Initial StateProb struct
 //' @param Prop
 //' Pointer to the admixture proportions
 //' @param StateProbMapTmp
 //' std::map storing all the StateProb (key of the map) generated from one initial state at a particular recombination level.
 //' the number of occurrence of each key (StateProb) is given by its associated value (type arma::uword aka unsigned int aka a_uint) 
 //' @return void
inline void MakeRecomb(const StateProb & StateProbInput,
                      const double* Prop, 
                      state_prob_map & StateProbMapTmp,
                      a_uint n){
  // Initial quantities
  a_uint K = StateProbInput.state.n_rows;
  const a_uint* state = StateProbInput.state.colptr(0);
  const a_uint* available = StateProbInput.state.colptr(1);
  
  // Get which available
  std::vector<a_uint> active_state_idx;
  active_state_idx.reserve(K);
  double available_sum = 0.0;
  for(size_t i = 0; i < K; ++i) {
    available_sum += static_cast<double>(available[i]);
    if(state[i] > 0 && available[i] > 0) {
      active_state_idx.push_back(static_cast<a_uint>(i));
    }
  }
  if (available_sum <= 0.0 || active_state_idx.empty()) return;
  
  // Pre-fetch the base probability multiplier
  double base_prob = StateProbInput.probability / available_sum;
 
  // Loop through active ancestral groups providing the breaking chromosome segment
  for (a_uint k : active_state_idx) {
    double current_avail_k = static_cast<double>(available[k]);
    // Loop through destination groups receiving the newly recombined segment
    for (a_uint kk = 0; kk < K; ++kk) {
      // Calculate new probability path
      double prob_new = current_avail_k * Prop[kk] * base_prob;
      if (prob_new <= 0.0) continue; // Skip impossible probabilistic paths
      // Instantiate StateProb wrapper cleanly
      StateProb sp(state, prob_new, available, K);
      sp.state.at(kk, 0) += 1; 
      sp.state.at(k, 0)  -= 1; 
      sp.state.at(k, 1)  -= 1; 
     
      // Try high-speed insertion or merge directly into map structure
      auto [iterator, inserted] = StateProbMapTmp.try_emplace(sp, n);
      if (!inserted) {
        iterator->second += n;
      }
    }
  }
}
// inline void MakeRecomb(const StateProb & StateProbInput,
//                        const double* Prop, 
//                        state_prob_map & StateProbMapTmp,
//                        a_uint n){
//   // Initial quantities
//   a_uint K = StateProbInput.state.n_rows;
//   
//   const a_uint* state = StateProbInput.state.colptr(0);
//   const a_uint* available = StateProbInput.state.colptr(1);
//   
//   // Get which available above 0
//   std::vector<a_uint> available_idx;
//   available_idx.reserve(K);
//   for(size_t i=0; i<K; i++) if(available[i] > 0) available_idx.push_back(i);
//   // Compute sum of available
//   double available_sum = 0.0;
//   for(size_t i=0; i<K; i++) available_sum += available[i];
//   
//   // Loop through available K
//   for (a_uint k: available_idx) {
//     // Loop again through K
//     for (a_uint kk = 0; kk < K; ++kk) {
//       // Compute probability
//       double prob_new = available[k]*Prop[kk]/available_sum * StateProbInput.probability;
//       // 1st col correspond to state
//       StateProb sp(state, prob_new, available, K);
//       sp.state.at(kk,0) +=1;
//       sp.state.at(k,0) -=1;
//       // 2nd col correspond to available
//       sp.state.at(k,1) -=1;
//       // Fill field. Insert (sp,1) as the (key,value) in the map.  
//       auto ret = StateProbMapTmp.emplace(sp,n);
//       // if sp already exists in the map => increment the associated value
//       if(ret.second == false) (ret.first->second) += n;
//     }
//   }
// }

 
 //' Function to calculate the transition probability from a list of StateProb
 //'
 //' @param StateProbMap
 //' std::map of StateProb struct => number of duplicates 
 //' @param AncestryHashTable
 //' Ancestry hash table
 //' @param S
 //' Number of states
 //' @param P
 //' Ploidy level
 //' @param K
 //' Number of groups
 //' @return arma::vector storing states probabilities
inline arma::vec SumStateProb(const state_prob_map & StateProbMap, 
                       std::unordered_map<a_uint, a_uint>& AncestryHashTable,
                       a_uint S, a_uint P, a_uint K){
  // Initial quantities
  arma::vec res(S, arma::fill::zeros);
  
  // Loop through map
  for (const auto& [stateprob_s, duplicate_count] : StateProbMap) {
    // Extract the raw pointer safely
    const a_uint* state_ptr = stateprob_s.state.colptr(0);
    // Compute unique integer identifier key
    a_uint statekey_s = StateToCoord(state_ptr, K, P);
    // Get coordinates
    auto table_match = AncestryHashTable.find(statekey_s);
    if (table_match != AncestryHashTable.end()) {
      a_uint statecoord_s = table_match->second;
      res.at(statecoord_s) += stateprob_s.probability * static_cast<double>(duplicate_count);
    }
  }
  // Return
  return res;
}



 //' Function determining the emission probability to be calculated
 //'
 //' @param Geno_c
 //' Genotyping list for the chromosome (std::vector<double*>) //// QUESTION (why double)
 //' @param LmVec_c
 //' Vector of number of alleles for the chromosome
 //' @param EmisProbMaxPermut
 //' Maximum number of permutations involved in computing exact emission probability
 //' @return Vector with emission probability to be computed for each marker of the chromosome
inline std::vector<std::string> CheckEmisProb(const std::vector<double*>& Geno_c,
                                        const std::vector<int>& LmVec_c,
                                        const double & EmisProbMaxPermut) {
 // Initial quantities
 size_t M = Geno_c.size();
 std::vector<std::string> res(M);
 // Loop through markers
 for (size_t m = 0; m < M; m++) {
   // Get genotyping at marker using advanced constructor
   const arma::vec Geno_m(Geno_c[m], static_cast<arma::uword>(LmVec_c[m]), false, false);
   bool is_approx = false;
   bool has_na = false;
   a_uint Lm = Geno_m.n_elem;
   // Check if missing or double
   for (a_uint l = 0; l < Lm; l++) {
     double val = Geno_m[l];
     if (std::isnan(val)) {
       has_na = true;
       break;
     } else if (val != std::floor(val)) { 
       is_approx = true;
       break;
     }
   }
   // If int, Check if possible to compute exact emission probability
   if(!is_approx && !has_na){
     double Mcoef = static_cast<double>(MultinomialCoef(Geno_m));
     if(Mcoef>EmisProbMaxPermut) is_approx = true;
   }
   // Assign classification flag string
   if (has_na) {
     res[m] = "missing";
   } else if (is_approx) {
     res[m] = "approx";
   } else {
     res[m] = "exact";
   }
 }
 return res;
}


 //' Function calculating transition probabilities considering a distance and
 //' smoothing
 //'
 //' @param TransProb
 //' List of sparse matrices
 //' @param Dist
 //' Genetic distance between markers in cM
 //' @param SmoothParam
 //' Smoothing parameter corresponding to the number of generations since admixture
 //' @return Sparse transition probability matrix
inline arma::sp_mat TransProbReduce(const arma::field<arma::sp_mat>& TransProb,
                                    const double& Dist,
                                    const double& SmoothParam){
  // Initial quantities
  a_uint R = TransProb.size();
  // Haldane's mapping function 
  double param = 1.0 - std::exp(-Dist * SmoothParam / 100.0);
  // Calculate Binomial weights pathway probabilities
  arma::vec prob(R);
  for (a_uint r = 0; r < R; ++r) {
    prob.at(r) = BinomialProb(r, R - 1, param);
  }
  // Initialize the output matrix structure 
  arma::sp_mat TransProbFinal = TransProb[0] * prob.at(0);
  // Sum remaining probabilities sequentially over the field layers
  for (a_uint r = 1; r < R; ++r) {
    // Explicitly add scaled sparse representations element-by-element
    TransProbFinal += TransProb[r] * prob.at(r);
  }
  return TransProbFinal;
}


#endif
