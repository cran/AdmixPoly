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
 NumericVector v = l[i];
 if(nelem!=NULL) *nelem = v.length();
 return(&(v[0]));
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
 NumericMatrix m = l[i];
 if(ncol!=NULL) *ncol = m.ncol();
 return(&(m[0]));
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
  // Old version
  // std::stringstream ss(x);
  // std::string item;
  // // Split by pattern
  // while (std::getline(ss, item, pattern[0])) {
  //   result.push_back(item);
  // }
  // return result;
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
                                                   std::vector<a_uint> & ids) {
 // Initial quantities
 std::vector<std::vector<a_uint>> v_unique;
 v_unique.reserve(v.size());
 size_t i = 0;
 //Loop through list elements
 for(const auto& v_i : v){
   auto it = std::find(v_unique.begin(), v_unique.end(), v_i);
   if( it == v_unique.end()) v_unique.push_back(v_i);
   a_uint id = it - v_unique.begin();
   ids[i] = id; i++;
 }
 return v_unique;
}


 //' Function computing the Binomial coefficient
 //'
 //' @param n
 //' @param k
 //' @return Binomial coefficient
inline a_uint BinomialCoefficient(const a_uint n, const a_uint k) {
  a_uint res = 1;
  for (a_uint i = 1; i <= k; ++i) res = res*(n - i + 1)/i;
  return res;
}

 //' Function computing the Binomial probability
 //'
 //' @param x
 //' @param size
 //' @param prob
 //' @return Binomial probability
inline double BinomialProb(const a_uint x, const a_uint size, const double prob) {
 double logCoeff = std::lgamma(size + 1) - std::lgamma(x + 1) - std::lgamma(size - x + 1);
 return std::exp(logCoeff + x * std::log(prob) + (size - x) * std::log(1 - prob));
}


 //' Function computing the Multinomial coefficient
 //'
 //' @param x
 //' @param prob
 //' @return Multinomial coefficient
inline int MultinomialCoef(const arma::vec& x) {
 int n = arma::accu(x); //// QUESTION
 double coef = std::lgamma(n + 1);
 for (arma::uword i = 0; i < x.n_elem; i++) {
   coef -= std::lgamma(x[i] + 1);
 }
 return exp(coef);
}


 //' Function computing the Multinomial probability
 //'
 //' @param x
 //' @param prob
 //' @return Multinomial probability
inline double MultinomialProb(const arma::urowvec& x, const arma::vec& p) {
 int n = arma::accu(x);
 double logpdf = std::lgamma(n + 1);
 for (arma::uword i = 0; i < x.n_cols; i++) {
   logpdf += x[i] * std::log(p[i]) - std::lgamma(x[i] + 1);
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
 a_uint M = TransProb.n_cols;
 auto Sinit = std::max_element(States.begin(),States.end());
 a_uint S = *Sinit + 1;
 // Addition over rows and columns
 arma::mat res_temp(S,M);
 for(a_uint m = 0; m < M; m++){
   a_uint id = States[m];
   for(a_uint icol=0; icol<M; icol++) res_temp.at(id,icol) += TransProb.at(m,icol);
 }
 arma::mat res(S,S);
 for(a_uint m = 0; m < M; m++){
   a_uint id = States[m];
   for(a_uint irow=0; irow<S; irow++) res.at(irow,id) += res_temp.at(irow,m);
 }
 // Standardization
 arma::vec res_sum = sum(res,1);
 for(a_uint s = 0; s < S; s++){
   res.row(s) /= res_sum.at(s);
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
  // a_uint K = u.size();
  a_uint res = 0;

  a_uint k = 0;
  a_uint cpt = 0;
  
  for(a_uint p = 0; p < P; p++) {
    while(u[k]==0) k++;
    res = res * K + k;
    cpt++;
    if(cpt == u[k]) { k++ ; cpt = 0; };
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
  
  // Get which available above 0
  std::vector<a_uint> available_idx;
  available_idx.reserve(K);
  for(size_t i=0; i<K; i++) if(available[i] > 0) available_idx.push_back(i);
  // Compute sum of available
  double available_sum = 0.0;
  for(size_t i=0; i<K; i++) available_sum += available[i];
  
  // Loop through available K
  for (a_uint k: available_idx) {
    // Loop again through K
    for (a_uint kk = 0; kk < K; ++kk) {
      // Compute probability
      double prob_new = available[k]*Prop[kk]/available_sum * StateProbInput.probability;
      // 1st col correspond to state
      StateProb sp(state, prob_new, available, K);
      sp.state.at(kk,0) +=1;
      sp.state.at(k,0) -=1;
      // 2nd col correspond to available
      sp.state.at(k,1) -=1;
      // Fill field. Insert (sp,1) as the (key,value) in the map.  
      auto ret = StateProbMapTmp.emplace(sp,n);
      // if sp already exists in the map => increment the associated value
      if(ret.second == false) (ret.first->second) += n;
    }
  }
}

 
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
  
  auto it = StateProbMap.cbegin();
  auto end_it = StateProbMap.cend();
  
  // Loop through states
  while( it != end_it){
    // Get StateProb s
    const StateProb & stateprob_s = it->first; // use reference to avoid a deep copy
    // Get coordinates
    a_uint statekey_s = StateToCoord(stateprob_s.state.colptr(0), K, P);
    a_uint statecoord_s = AncestryHashTable[statekey_s];
    
    // Fill res. it->second is the number of duplicates
    res[statecoord_s] += stateprob_s.probability * it->second;
    it++;
  }
  // Return
  return res;
}

 //' UNUSED Function generating a matrix of repeated combinations
 //'
 //' @param n
 //' @param k
 //' @return arma::mat of reapeated combinations
inline arma::mat RepeatedCombinations(const a_uint n, const a_uint k) {
 // Compute the number of repeated combinations
 a_uint n_combinations = BinomialCoefficient(n+k-1,k);
 a_uint row = 0;
 // Generate repeated combinations
 arma::mat result(n_combinations, k);
 std::vector<a_uint> indx(k,1);
 // for(a_uint i = 0; i < k; i++) indx[i] = 1;
 while(true) {
   for(a_uint i = 0; i < k; i++) result.at(row, i) = indx[i];
   row++;
   if(row > n_combinations-1) break;
   a_uint i = 0;
   while(i < k && indx[i] == n) i++;
   if(i == k) break;
   indx[i]++;
   for(a_uint j = 0; j < i; j++) indx[j] = indx[i];
 }
 return result;
}


 //' UNUSED Function generating a list of unique combinations of J elements from a vector
 //'
 //' @param x
 //' vector of integers (std::vector<int>)
 //' @param J
 //' @return list of unique combinations of J elements (std::vector<std::vector<int>>)
inline std::vector<std::vector<int>> UniqueCombinations(const std::vector<int>& x,
                                                 const int J){
 // Initial quantities
 int N = x.size();
 int M = BinomialCoefficient(N,J);
 std::vector<std::vector<int>> comb_list(0);
 std::vector<std::string> comb_names(0);
 comb_list.reserve(M);
 comb_names.reserve(M);
 std::vector<int> index(J);
 std::iota(index.begin(), index.end(), 0);
 // Loop through combinations
 for (int m = 0; m < M; m++){
   // Generate a combination
   std::vector<int> comb(J);
   for (int j = 0; j < J; j++) comb[j] = x[index[j]];
   std::sort(comb.begin(), comb.end());
   std::string comb_name = "";
   for (int i = 0; i < J; ++i) {
     comb_name += std::to_string(comb[i]);
     if (i < J - 1) comb_name += ":";
   }
   // Add new combination to output if not already included
   bool new_comb = true;
   for (std::size_t i = 0; i < comb_names.size(); i++) {
     if (comb_names[i] == comb_name) new_comb = false;
   }
   if(new_comb){
     comb_list.emplace_back(comb);
     comb_names.emplace_back(comb_name);
   }
   // Updating index for the next combination
   int j = J - 1;
   while (j >= 0 && index[j] == N - J + j) j--;
   if (j < 0) break;
   index[j]++;
   for (int i = j + 1; i < J; i++) index[i] = index[i - 1] + 1;
 }
 return(comb_list);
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
   const arma::vec Geno_m(Geno_c[m], LmVec_c[m], false, true);
   bool is_approx = false;
   bool has_na = false;
   a_uint Lm = Geno_m.n_elem;
   // Check if missing or double
   for (a_uint l = 0; l < Lm; l++) {
     if (std::isnan(Geno_m[l])) {
       has_na = true;
       break;
     } else if (Geno_m[l] != (a_uint)Geno_m[l]) { //// QUESTION
       is_approx = true;
       break;
     }
   }
   // If int, Check if possible to compute exact emission probability
   if(!is_approx && !has_na){
     double Mcoef = MultinomialCoef(Geno_m); //// MultinomialCoef return int
     if(Mcoef>EmisProbMaxPermut) is_approx = true;
   }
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
 arma::sp_mat TransProbFinal = TransProb[R-1];
 double param = 1 - exp(-Dist * SmoothParam / 100);
 // Calculate P(r)
 arma::vec prob(R);
 for (a_uint r = 0; r < R; ++r) prob.at(r) = BinomialProb(r, R - 1, param);
 // Calculate probability for largest r
 TransProbFinal *= prob[R-1]; //// at
 // Sum probabilities over lower r
 if(R>1){
   // for(int r = R - 2; r >= 0; r--){
   //   TransProbFinal += TransProb[r]*prob[r];
   // }
   for(a_uint r = 0; r < R-1; r++){
     TransProbFinal += TransProb[r]*prob[r];
   }
 }
 return TransProbFinal;
}



#endif
