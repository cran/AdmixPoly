#include "AdmixUtils.h"
#include <RcppArmadillo.h>
#ifdef _OPENMP
  #include <omp.h>
#endif
#include <random>
// [[Rcpp::plugins(openmp)]]
// [[Rcpp::depends(RcppArmadillo)]]

using namespace Rcpp;



//' Calculate the log-likelihood
//'
//' @param Geno
//' List of genotying matrices of size "number of markers",
//' with each matrix of dimension "number of individuals" x "number of alleles"
//' whose elements consists of discrete or continuous dosages
//' @param Prop
//' Matrix of admixture proportions of dimension
//' "number of individuals" x "number of groups"
//' @param Freq
//' List of allele frequency matrices of size "number of markers",
//' with each matrix of dimension "number of groups" x "number of alleles"
//' @param NbThreads
//' Number of threads to be used (positive integer) with 0 default values
//' setting automatically all threads available
//' @return log-likelihood
// [[Rcpp::export]]
double ComputeLogLik(const List& Geno, const arma::mat& Prop, const List& Freq,
                     int NbThreads = 0){
  // Initial quantities
  a_uint N = Prop.n_rows;
  a_uint K = Prop.n_cols;
  R_xlen_t M_long = Geno.length();
  int M = static_cast<int>(M_long);
  double LogLik = 0;
  // Set the number of threads
  bool use_omp=true;
#ifdef _OPENMP
  if(NbThreads < 0) NbThreads = 1;
  // INFO: arma::log() implementation uses openMP internally, even included in
  // non-parallelized code. Therefore, it would be impacted when #pragma omp
  // parallel section is set with num_threads(1), and becomes very slow.
  // Search ARMA_USE_OPENMP on https://arma.sourceforge.net/docs.html for more details.
  if(NbThreads == 1) use_omp=false;
  // The number of thread is set to the number of core available by default.
  // Limit the max number of threads to the number of core available if a higher number is asked.
  int NbThreadsMax = omp_get_num_procs();
  if(NbThreads > NbThreadsMax || NbThreads == 0) NbThreads = NbThreadsMax;
#else
  // If OpenMP is not supported (e.g., Apple Clang), force serial mode
  use_omp = false;
#endif
  // Define vectors storing the memory address of matrices inside Geno and Freq
  size_t M_size = static_cast<size_t>(M);
  std::vector<double*> GenoPtr(M_size);
  std::vector<double*> FreqPtr(M_size);
  // As matrices have not the same number of column, a third vector is needed
  std::vector<int> LmVec(M_size);
  int Lm;
  // Loop through markers
  for(size_t i=0; i<GenoPtr.size(); ++i){
    GenoPtr[i] = getNumMatrixAddr(Geno, i);
    FreqPtr[i] = getNumMatrixAddr(Freq, i, &Lm);
    LmVec[i] = Lm;
  }
  // Test if use omp
  if(use_omp){
      // beginning of multi-thread section.
#ifdef _OPENMP
#pragma omp parallel num_threads(NbThreads)
{
    // thread-local variable, will accumulate the results for each thread
    double LogLik_local = 0;
#pragma omp for
    // Loop through markers
    for(int m=0; m < M; ++m){
      // Get number of alleles
      int Lm_local = LmVec[static_cast<size_t>(m)];
      // Get list elements for the marker
      // arma::mat advanced constructor allows to use the address of the matrix
      const arma::mat Freq_m(FreqPtr[static_cast<size_t>(m)], K, Lm_local, false, true);
      const arma::mat Geno_m(GenoPtr[static_cast<size_t>(m)], N, Lm_local, false, true);
      // Compute averaged frequencies for individual
      arma::mat Fmil_m = Prop * Freq_m;
      // Compute log-likelihood
      arma::mat LogProb = Geno_m % arma::log(Fmil_m);
      arma::vec LogProbSum = arma::sum(LogProb, 1);
      LogLik_local += arma::sum(LogProbSum.elem(arma::find_finite(LogProbSum)));
    }
    // Sum the thread-local results in the global result within the critical section (one thread at a time).
#pragma omp critical
    LogLik += LogLik_local;
}
#endif
    }else{
    // Loop through markers
    for(int m=0; m < M; ++m){
      // Get number of alleles
      int Lm_local = LmVec[static_cast<size_t>(m)];
      // Get genotyping and frequencies for marker
      const arma::mat Freq_m(FreqPtr[static_cast<size_t>(m)], K, Lm_local, false, true);
      const arma::mat Geno_m(GenoPtr[static_cast<size_t>(m)], N, Lm_local, false, true);
      // Compute averaged frequencies for individual
      arma::mat Fmil_m = Prop * Freq_m;
      // Compute log-likelihood
      arma::mat LogProb = Geno_m % arma::log(Fmil_m);
      arma::vec LogProbSum = arma::sum(LogProb, 1);
      LogLik += arma::sum(LogProbSum.elem(arma::find_finite(LogProbSum)));
    }
  }
  // Return log-likelihood
  return LogLik;
}


  //' Regulate parameter matrix that sums to 1 over rows
  //'
  //' @param Param
  //' Parameter matrix that sums to 1 over rows
  //' @param MinParamBound
  //' Minimum bound value for parameters
  //' @return void as the input matrix is directly edited
void RegulParam(arma::mat& Param, double MinParamBound = 1e-6){
  // Initial quantities
  a_uint NbRows = Param.n_rows;
  a_uint NbCols = Param.n_cols;
  // Set to minimum boundary
  Param.clamp(MinParamBound,1.0);
  // Loop through set of rows with constraints
  for(a_uint a=0; a < NbRows; ++a){
    // Get row from matrix
    arma::rowvec Param_a = Param.row(a);
    // Check if missing value
    if(Param_a.has_nan()){
      // Fill with equal frequencies
      Param_a.fill(1.0 / static_cast<double>(NbCols));
    }else{
      // Find values above and below MinParamBound
      arma::uvec AbovePos = arma::find(Param_a > MinParamBound);
      arma::uvec BelowPos = arma::find(Param_a == MinParamBound);
      // Compute sum over those elements
      double AbovePosSum = arma::accu(Param_a.elem(AbovePos));
      double BelowPosSum = arma::accu(Param_a.elem(BelowPos));
      // Loop through vector elements
      if (AbovePosSum > 0.0) {
        for (a_uint b = 0; b < AbovePos.n_elem; ++b) {
          // Remove quantities from values above MinParamBound
          Param_a[AbovePos[b]] = Param_a[AbovePos[b]]*(1.0-BelowPosSum)/AbovePosSum;
        }
      }
    }
    // Replace matrix row
    Param.row(a) = Param_a;
  }
}


//' Update Prop and Freq parameters for EM step
//'
//' @param Geno
//' List of genotying matrices of size "number of markers",
//' with each matrix of dimension "number of individuals" x "number of alleles"
//' whose elements consists of discrete or continuous dosages
//' @param Prop
//' Matrix of admixture coefficients of dimension
//' "number of individuaks" x "number of groups"
//' @param Freq
//' List of allele frequency matrices of size "number of markers",
//' with each matrix of dimension "number of groups" x "number of alleles"
//' @param ParamToUpdate
//' Specify "both", "Prop" or "Freq" to update both admixture proportions and
//' allele frequencies, only admixture proportions or only allele frequencies,
//' respectively
//' @param MinParamBound
//' Minimum bound value for parameters
//' @param NbThreads
//' Number of threads to be used (positive integer) with 0 default values
//' setting automatically all threads available
//' @return list of updated parameters with two elements: Prop and Freq
// [[Rcpp::export]]
List UpdateParam(const List& Geno, const arma::mat& Prop, const List& Freq,
                 std::string ParamToUpdate = "both",double MinParamBound = 1e-6,
                 int NbThreads = 0){
  // Initial quantities
  R_xlen_t M_long = Geno.length();
  int M = static_cast<int>(M_long);
  size_t M_size = static_cast<size_t>(M);
  a_uint N = Prop.n_rows;
  a_uint K = Prop.n_cols;
  // Test what parameters to update
  bool UpdateProp=true;
  bool UpdateFreq=true;
  if(ParamToUpdate=="both"){
  }else if(ParamToUpdate=="Prop"){
    UpdateFreq=false;
  }else if(ParamToUpdate=="Freq"){
    UpdateProp=false;
  }else{
    throw std::invalid_argument( "ParamToUpdate must be: both, Prop or Freq" );
  }
  // Define 2 vectors storing the memory address of matrices inside Geno and Freq
  std::vector<double*> GenoPtr(M_size);
  std::vector<double*> FreqPtr(M_size);
  // As matrices have not the same number of column, a third vector is needed
  std::vector<int> LmVec(M_size);
  int Lm;
  // Loop through markers
  for(size_t i=0; i<GenoPtr.size(); ++i){
    GenoPtr[i] = getNumMatrixAddr(Geno, i);
    FreqPtr[i] = getNumMatrixAddr(Freq, i, &Lm);
    LmVec[i] = Lm;
  }
  // The number of thread is set to the number of core available by default.
  // Limit the max number of threads to the number of core available if a higher number is asked.
#ifdef _OPENMP
  int NbThreadsMax = omp_get_num_procs();
  if(NbThreads > NbThreadsMax || NbThreads == 0) NbThreads = NbThreadsMax;
  if(NbThreads < 0) NbThreads = 1;
#endif
  // Compute transpose of current Prop matrix
  arma::mat Prop_trans = trans(Prop);
  // Create updated Prop matrix
  arma::mat Prop_new(N,K,arma::fill::zeros);
  // Allocate a set of M numeric matrices for Freq
  arma::field<arma::mat> Freq_new(M_size);
  // beginning of multi-thread section.
#ifdef _OPENMP
#pragma omp parallel num_threads(NbThreads)
#endif
{
  // Prop_new_local is a thread-local matrix and will accumulate the results for each thread
  arma::mat Prop_new_local(N,K,arma::fill::zeros);
  // Loop through markers
#ifdef _OPENMP
#pragma omp for
#endif
  for(int m=0; m < M; ++m){
    // Get number of alleles
    size_t m_idx = static_cast<size_t>(m);
    a_uint Lm_local = static_cast<a_uint>(LmVec[m_idx]);
    // Get list elements for the marker
    // arma::mat advanced constructor allows to use the address of the matrix
    arma::mat Freq_m(FreqPtr[m_idx], K, Lm_local, false, true);
    arma::mat Geno_m(GenoPtr[m_idx], N, Lm_local, false, true);
    // Compute common EM quantities
    arma::mat Riml_m = Geno_m/(Prop * Freq_m);
    // Test if Prop must be updated
    if(UpdateProp){
      // Compute Prop specific quantities
      arma::mat RF_m = Riml_m * trans(Freq_m);
      // Loop through individuals
      for(a_uint i=0; i < N; ++i){
        // Check if missing
        // if(is_finite(RF_m.row(i))){
        if(RF_m.row(i).is_finite()){
          // Accumulate the results for each thread in a thread-local matrix
          for(a_uint j=0; j<K; ++j) {
            Prop_new_local.at(i,j) += RF_m.at(i,j) * Prop.at(i,j);
          }
        }
      }
    }
    // Test if Freq must be updated
    if(UpdateFreq){
      // Compute Freq specific quantities
      arma::mat & Freq_new_m = Freq_new[m];
      // Get id of non missing elements
      arma::uvec no_na_id = arma::find_finite(Riml_m.col(0));
      // Update
      Freq_new_m = (Prop_trans.cols(no_na_id) * Riml_m.rows(no_na_id)) % Freq_m;
      // Compute sum over each row
      arma::mat Freq_new_m_sum = sum(Freq_new_m,1);
      // Loop through alleles at marker and then through groups
      for(a_uint l=0; l < Lm_local; ++l){
        for(a_uint k=0; k<K; ++k){
          Freq_new_m.at(k,l) /= Freq_new_m_sum.at(k);
        }
      }
      // Check Freq bounds
      if(any(vectorise(Freq_new_m)<MinParamBound)){
        RegulParam(Freq_new_m, MinParamBound);
      }
    }else{
      Freq_new[m] = Freq_m;
    }
  }
  // Test if Prop must be updated
  if(UpdateProp){
    // Sum the thread-local results in the global result within the critical section (one thread at a time).
#ifdef _OPENMP
#pragma omp critical
#endif
    Prop_new += Prop_new_local;
  }
}
  // Test if Prop must be updated
  if(UpdateProp){
    // Apply constraint or rows summing to 1 to Prop
    arma::vec Prop_new_sum = sum(Prop_new,1);
    for(a_uint i=0; i < N; ++i){
      Prop_new.row(i) /= Prop_new_sum[i];
    }
    // Set Prop bounds
    if(any(vectorise(Prop_new)<MinParamBound)){
      RegulParam(Prop_new, MinParamBound);
    }
  }else{
    Prop_new = Prop;
  }
  // Return list of parameters
  return(List::create(Prop_new, Freq_new));
}



  //' Compute alpha quantity for EM acceleration
  //'
  //' @param r
  //' Vector of r quantities
  //' @param v
  //' Vector of v quantities
  //' @return alpha quanity
// [[Rcpp::export(.ComputeAlpha)]]
double ComputeAlpha(const arma::vec& r, const arma::vec& v) { //// may be inline ?
  // Compute alpha
  double alpha = - norm(r, 2) / norm(v, 2);
  // Return alpha
  return alpha;
}



  //' Initialize allele frequencies
  //'
  //' @param Geno
  //' List of genotying matrices of size "number of markers",
  //' with each matrix of dimension "number of individuals" x "number of alleles"
  //' whose elements consists of discrete or continuous allele dosages
  //' @param K
  //' Number of groups to consider
  //' @param Group_names
  //' Vector of ancestral group names of size "number of groups"
  //' @param MinParamBound
  //' Minimum bound value for parameters
  //' @param Seed
  //' Seed for reproducibility
  //' @param NbThreads
  //' Number of threads to be used (positive integer) with 0 default values
  //' setting automatically all threads available
  //' @return List of initial allele frequencies in ancestral groups
// [[Rcpp::export(.InitializeFreq)]]
List InitializeFreq(const List & Geno, a_uint K, CharacterVector Group_names,
                    int Seed, double MinParamBound = 1e-6, int NbThreads=0) {
  // Initial quantities
  R_xlen_t M_long = Geno.length();
  int M = static_cast<int>(M_long);
  size_t M_size = static_cast<size_t>(M);
  NumericMatrix Geno_1 = Geno[0];
  int N = Geno_1.nrow();
  // Initialize list of allele frequency matrices
  List Freq(M_size);
  arma::field<arma::mat> Freq_init(M_size);
  Freq.attr("names") = Geno.attr("names");
  // Set threads
#ifdef _OPENMP
  int NbThreadsMax = omp_get_num_procs();
  if(NbThreads > NbThreadsMax || NbThreads == 0) NbThreads = NbThreadsMax;
  if(NbThreads < 0) NbThreads = 1;
#endif
  // // Initialize genotyping addresses
  std::vector<double*> GenoPtr(M_size);
  // Initialize vector of number of alleles by marker
  std::vector<int> LmVec(M_size);
  // Initialize number of alleles at marker
  int Lm;
  // Loop through markers
  for(size_t m=0; m<GenoPtr.size(); ++m){
    // Get address of genotyping matrix
    GenoPtr[m] = getNumMatrixAddr(Geno, m, &Lm);
    // Fill vector of number of alleles by marker
    LmVec[m] = Lm;
  }
  //////
  // Simulate allele frequencies
  //////
  // beginning of multi-thread section.
#ifdef _OPENMP
#pragma omp parallel num_threads(NbThreads)
#endif
{
  // Loop through markers
#ifdef _OPENMP
#pragma omp for
#endif
  for(int m=0; m < M; ++m){
    // Get number of alleles at marker
    size_t m_idx = static_cast<size_t>(m);
    a_uint Lm_local = static_cast<a_uint>(LmVec[m_idx]);
    // Initialize matrix of allele frequencies at marker
    Freq_init[m_idx] = arma::mat(K, Lm_local);
    arma::mat& Freq_m = Freq_init[m_idx];
    // arma::mat Freq_m(K,Lm); //// Try to use Freq_init[m] to avoid copy Freq_init[m] = Freq_m afterward
    // Get genotyping matrix for the marker
    arma::mat Geno_m(GenoPtr[m_idx], N, Lm_local, false, true);
    // Get id of non missing elements
    arma::uvec no_na_id = arma::find_finite(Geno_m.col(0));
    // Compute genotyping sum over columns and standardize
    arma::rowvec alpha_m = sum(Geno_m.rows(no_na_id))/accu(Geno_m.rows(no_na_id));
    // Set up a random number generator engine
    int Seed_m = Seed+m;
    std::mt19937 gen(static_cast<unsigned int>(Seed_m));
    // Loop through groups and alleles
    for(a_uint k=0; k < K; ++k){
      for(a_uint l=0; l < Lm_local; ++l){
        // Simulate gamma parameter
        double alpha_ml = (alpha_m[l]+1e-6)/(static_cast<double>(Lm_local)*1e-6+1.0)*1e6;
        std::gamma_distribution<double> gamma_dist(alpha_ml, 1.0);
        // double cur = gamma_dist(gen);
        Freq_m.at(k,l) = gamma_dist(gen);
      }
      // // normalize
      // Normalize
      Freq_m.row(k) /= accu(Freq_m.row(k));
      // Regulate simulated allele frequencies
      RegulParam(Freq_m, MinParamBound);
    }
    // Fill field
    Freq_init[m] = Freq_m;
  }
}
  //////
  // Format outputs
  //////
  // Loop through markers
  for(int m=0; m < M; ++m){
    // Get genotyping matrix at marker
    size_t m_idx = static_cast<size_t>(m);
    NumericMatrix Geno_m = Geno[m_idx];
    // Get row and column names
    List Geno_m_names = Geno_m.attr("dimnames");
    // Convert allele frequency  arma::mat to NumericMatrix
    Freq[m_idx] = wrap(Freq_init[m_idx]);
    NumericMatrix Freq_m = Freq[m_idx];
    // Set row and column names
    Freq_m.attr("dimnames") = List::create(Group_names,Geno_m_names[1]);
  }
  // Return initial allele frequencies
  return(Freq);
}



  //' Format accelerated admixture proportions
  //'
  //' @param AccParam
  //' Vector of accelerated parameters with admixture proportions followed
  //' by allele frequencies
  //' @param N
  //' Number of individuals
  //'  @param K
  //' Number of groups
  //' @return Matrix of accelerated admixture proportions
// [[Rcpp::export(.FormatAccProp)]]
arma::mat FormatAccProp(const NumericVector & AccParam, int N, int K,
                        double MinParamBound){
  // Reconstruct the matrix directly from the vector's memory
  a_uint N_u = static_cast<a_uint>(N);
  a_uint K_u = static_cast<a_uint>(K);
  arma::mat Prop(const_cast<double*>(AccParam.begin()), N_u, K_u, false, false);
  // Regulate accelerated admixture proportions
  RegulParam(Prop, MinParamBound);
  // Return accelerated admixture proportions
  return(Prop);
}


  //' Format accelerated allele frequencies
  //'
  //' @param AccParam
  //' Vector of accelerated parameters with admixture proportions followed
  //' by allele frequencies
  //' @param N
  //' Number of individuals
  //'  @param K
  //' Number of groups
  //' @param Lm
  //' @return List of accelerated allele frequencies in ancestral groups
// [[Rcpp::export(.FormatAccFreq)]]
List FormatAccFreq(const NumericVector & AccParam, int N, int K,
                   const std::vector<int> & Lm, double MinParamBound){
  // Get number of markers
  std::size_t M = Lm.size();
  a_uint K_u = static_cast<a_uint>(K);
  // Initialize list of allele frequencies
  List Freq(M);
  // Index of first element in accelerated vector
  std::size_t index = static_cast<std::size_t>(N) * static_cast<std::size_t>(K);
  // Loop through markers
  for (std::size_t m = 0; m < M; ++m) {
    a_uint Lm_m = static_cast<a_uint>(Lm[m]);
    // Instantiating directly via Armadillo advanced constructor to map on top 
    // of the AccParam memory block without a nested element-by-element copy loop.
    double* start_ptr = const_cast<double*>(AccParam.begin()) + index;
    arma::mat Freq_m(start_ptr, K_u, Lm_m, false, false);
   // Regulate simulated allele frequencies
   RegulParam(Freq_m, MinParamBound);
   // Fill list
   Freq[m] = wrap(Freq_m);
   // Advance global index forward by the total elements processed for this marker matrix
   index += static_cast<std::size_t>(Freq_m.n_elem);
  }
  // Return accelerated allele frequencies
  return(Freq);
}



 //' Function to rescale genotyping matrices to ploidy
 //'
 //' @param Geno
 //' List of numeric genotyping matrices 
 //' @param P
 //' vector of ploidy levels
 //' @return genotyping list scaled to ploidy
// [[Rcpp::export(.ScaleGenoMat)]]
void ScaleGenoMat(List& Geno, const IntegerVector& P){
  // Initial quantities
  R_xlen_t M_long = Geno.length();
  int M = static_cast<int>(M_long);
  NumericMatrix Geno_1 = Geno[0];
  int N = Geno_1.nrow();
  // Loop through markers
  for (int m = 0; m < M; ++m){
    // Get genotyping at marker
    NumericMatrix Geno_m = Geno[m];
    // Number of alleles/columns
    int J = Geno_m.ncol(); 
    // Loop through individuals
    for (int i = 0; i < N; ++i){
      // Ploidy
      double ploidy_i = static_cast<double>(P[i]);
      // Manual row sum 
      double row_sum = 0.0;
      for (int j = 0; j < J; ++j) {
        row_sum += Geno_m(i, j);
      }
      // Prevent division by zero if an individual has entirely missing/zero data
      if (row_sum > 0.0) {
        double scale_factor = ploidy_i / row_sum;
        // Nested loop on columns for direct, ultra-fast in-place rescaling
        for (int j = 0; j < J; ++j) {
          Geno_m(i, j) *= scale_factor;
        }
      }
    }
  }
}
