#include "AdmixUtils.h"
#include <RcppArmadillo.h>
#include <omp.h>
#include <random>
// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(openmp)]]

using namespace Rcpp;

 //' Sample from the Dirichlet distribution
 //'
 //' @param N
 //' Number of random vectors to draw
 //' @param J
 //' Number of parameters for each vector
 //' @param alpha
 //' Concentration (same for all parameters)
 //' @param Seed
 //' Seed for reproducibility
 //' @return Matrix of Dirichlet draws
// [[Rcpp::export(.rdirichlet_cpp)]]
arma::mat rdirichlet_cpp(arma::uword N, arma::uword J, double alpha, int Seed){
  // Set up a random number generator engine
  std::mt19937 gen(Seed);
  // Set up the gamma distribution
  std::gamma_distribution<double> gamma_dist(alpha, 1);
  // Generate the matrix output filled with zeros
  arma::mat res = arma::zeros(N, J);
  // Loop through rows
  for (arma::uword i = 0; i < N; ++i) {
    // loop through columns
    for (arma::uword j = 0; j < J; ++j) {
      // Draw from gamma distribution
      res.at(i,j) = gamma_dist(gen);
    }
    // Normalize
    res.row(i) /= accu(res.row(i));
  }
  // Return matrix of simulated dirichlet parameters
  return(res);
}


 //' Sample from the Multinomial distribution
 //'
 //' @param N
 //' Number of random vectors to draw
 //' @param size
 //' Number of trials
 //' @param prob
 //' Vector of probabilities
 //' @param Seed
 //' Seed for reproducibility
 //' @return Matrix of Multinomial draws
arma::umat rmultinom_cpp(int n, int size, arma::rowvec prob, int Seed){
  // Set up a random number generator engine
  std::mt19937 gen(Seed);
  // Set up the multinomial distribution
  std::discrete_distribution<> distribution(prob.begin(), prob.end());
  // Generate the matrix output
  arma::umat res(n, prob.n_elem);
  // Loop through replicates
  for (int i = 0; i < n; ++i) {
    // Loop through replicates
    for (int j = 0; j < size; ++j) {
      // Draw from multinomial distribution
      res.at(i,distribution(gen)) += 1;
    }
  }
  // Return matrix of simulated multinomial draws
  return(res);
}


  //' Simulate allele frequencies
  //'
  //' @param Marker_names
  //' Vector of marker names of size "number of markers"
  //' @param Group_names
  //' Vector of ancestral group names of size "number of groups"
  //' @param L
  //' Vector of number of alleles per marker of size "number of markers"
  //' @param AlphaFreq
  //' Concentration parameter from the Dirichlet distribution
  //' (positive numeric value)
  //' @param Seed
  //' Seed for reproducibility
  //' @param NbThreads
  //' Number of threads to be used (positive integer) with a default value of 0
  //' setting automatically all threads available
  //' @return list of matrices of allele frequencies in ancestral groups
// [[Rcpp::export(.SimulateFreq)]]
List SimulateFreq(const CharacterVector & Marker_names,
                  const CharacterVector & Group_names, const arma::vec & L, //// const arma::uvec & L
                  double AlphaFreq = 1, int Seed = 123, int NbThreads = 0) {
  // Initial quantities
  int M = Marker_names.length();
  int K = Group_names.length();
  List Freq(M);
  arma::field<arma::mat> Freq_arma(M);
  // Set threads
  int NbThreadsMax = omp_get_num_procs();
  if(NbThreads > NbThreadsMax || NbThreads == 0) NbThreads = NbThreadsMax;
  if(NbThreads < 0) NbThreads = 1;
  // beginning of multi-thread section.
  #pragma omp parallel num_threads(NbThreads)
  {
  // Loop through markers to simulate allele frequencies
  #pragma omp for
  for(int m=0; m < M; ++m){
    // Draw frequencies from dirichlet distribution
    arma::mat Freq_m = rdirichlet_cpp(K,L[m],AlphaFreq,Seed+m);
    // Fill list
    Freq_arma[m] = Freq_m;
  }
  }
  // Loop through markers to format output
  for(int m=0; m < M; ++m){
    // Generate allele names
    CharacterVector Allele_names(L[m]);
    // Loop through alleles
    for (int l=0; l < L[m]; ++l) {
      Allele_names[l] = "Allele" + std::to_string(l+1);
    }
    // Get matrix for marker
    arma::mat Freq_m = Freq_arma[m];
    // Conversion to NumericMatrix
    NumericMatrix Freq_m2 = wrap(Freq_m);
    // Set column and row names
    colnames(Freq_m2) = Allele_names;
    rownames(Freq_m2) = Group_names;
    // Fill list
    Freq[m] = Freq_m2;
  }
  // Set marker names
  Freq.attr("names") = Marker_names;
  // Return list of matrices of allele frequencies
  return(Freq);
}


  //' Simulate admixture proportions
  //'
  //' @param Ind_names
  //' Vector of individual names of size "number of individuals"
  //' @param Group_names
  //' Vector of ancestral group names of size "number of groups"
  //' @param AlphaProp
  //' Concentration parameter from the Dirichlet distribution
  //' (positive numeric value)
  //' @param Seed
  //' Seed for reproducibility
  //' @return list of matrices of allele frequencies in ancestral groups
// [[Rcpp::export(.SimulateProp)]]
NumericMatrix SimulateProp(const CharacterVector & Ind_names,
                           const CharacterVector & Group_names,
                           double AlphaProp = 1, int Seed = 123) {
  // Initial quantities
  int N = Ind_names.length();
  int K = Group_names.length();
  // Draw admixture proportions from dirichlet distribution
  arma::mat Prop_arma = rdirichlet_cpp(N,K,AlphaProp,Seed);
  // Conversion to NumericMatrix
  NumericMatrix Prop = wrap(Prop_arma);
  // Set column and row names
  colnames(Prop) = Group_names;
  rownames(Prop) = Ind_names;
  // Return matrix of admixture proportions
  return(Prop);
}


  //' Simulate ancestry and genotyping
  //'
  //' @param Prop
  //' Matrix of admixture proportions of dimension
  //' "number of individuals" x "number of groups"
  //' @param Freq
  //' List of size "number of markers", with each element being a matrix
  //' of allele frequencies in ancestral groups of dimension
  //' "number of groups" x "number of alleles"
  //' @param PairwiseDist
  //' List of dimension "number of chromosomes" with each list element being
  //' a dataframe with "number of markers in chromosome - 1" rows and
  //' four columns: Marker_1, Marker_2, Chromosome, Dist
  //' @param P
  //' Vector of ploidy levels of size "number of individuals"
  //' @param SmoothParam
  //' Smoothing parameter corresponding to the number of generations since admixture
  //' @param Seed
  //' Seed for reproducibility
  //' @param NbThreads
  //' Number of threads to be used (positive integer) with a default value of 0
  //' setting automatically all threads available
  //' @return list of two elements: ancestry and genotyping
// [[Rcpp::export(.SimulateGeno)]]
List SimulateGeno(const NumericMatrix & Prop, const List & Freq,
                  const List & PairwiseDist, const std::vector<int> & P,
                  double SmoothParam = 1, int Seed = 123, int NbThreads = 0){
  // Initial quantities
  arma::uword K = Prop.ncol();
  int N = Prop.nrow();
  int C = PairwiseDist.length();
  int M = Freq.length();
  CharacterVector Chr_names = PairwiseDist.attr("names");
  CharacterVector Marker_names = Freq.attr("names");
  List Prop_names = Prop.attr("dimnames");
  arma::field<arma::field<arma::umat>> Ancestry_dosage(N);
  arma::field<arma::umat> Geno_init(M);
  // Set threads
  int NbThreadsMax = omp_get_num_procs();
  if(NbThreads > NbThreadsMax || NbThreads == 0) NbThreads = NbThreadsMax;
  if(NbThreads < 0) NbThreads = 1;
  // Initialize distance addresses
  std::vector<double*> Dist_ptr(C);
  // Initialize vector of number of markers by chromosome
  std::vector<a_uint> M_c_vec(C);
  // Initialize list of marker names by chromosome
  List Marker_names_chr(C);
  // Loop through chromosomes
  for(int c=0; c < C; ++c){
    // Get PairwiseDist for the chromosome
    DataFrame PairwiseDist_c = as<DataFrame>(PairwiseDist[c]); //// DataFrame PairwiseDist_c(PairwiseDist[c]);
    // Get address of distances
    Dist_ptr[c] = getNumVecAddr(PairwiseDist_c, 3);
    // Get number of rows of PairwiseDist_c (= number of markers - 1)
    a_uint M_c = PairwiseDist_c.nrows();
    // Get marker names in first two columns
    CharacterVector Marker_names_c1 = PairwiseDist_c["Marker_1"];
    CharacterVector Marker_names_c2 = PairwiseDist_c["Marker_2"];
    // Build full vector of marker names of the chromosome
    Marker_names_c1.push_back(Marker_names_c2[M_c-1]);
    // Fill list of marker names by chromosome
    Marker_names_chr[c] = Marker_names_c1;
    // Fill vector of number of markers by chromosome
    M_c_vec[c] = M_c+1;
  }
  // Initialize allele frequency addresses
  std::vector<double*> Freq_ptr(M);
  // Initialize number of alleles at marker
  int Lm;
  // Initialize vector of number of alleles by marker
  std::vector<int> LmVec(M);
  // Loop through markers
  for(size_t m=0; m<Freq_ptr.size(); ++m){
    // Get address of the allele frequency matrix
    Freq_ptr[m] = getNumMatrixAddr(Freq, m, &Lm);
    // Fill vector of number of alleles by marker
    LmVec[m] = Lm;
    // Initialize genotyping matrix and fill field
    arma::umat Geno_init_m(N,Lm);
    Geno_init[m] = Geno_init_m;
  }
  // Generate arma version of Prop
  arma::mat Prop_arma = as<arma::mat>(Prop);
  //////
  // Simulate ancestry and genotyping
  //////
  // Beginning of multi-thread section.
  #pragma omp parallel num_threads(NbThreads)
  {
  // Local thread-specific version of Geno_init
  arma::field<arma::umat> Geno_init_local = Geno_init;
  // Loop through individuals
  #pragma omp for
  for(int i=0; i < N; ++i){
    // Define individual-specific seed
    int Seed_i = Seed+(i*100);
    a_uint Pi = P[i];
    // Ancestry dosage field for individual i
    arma::field<arma::umat> Ancestry_dosage_i(C);
    // Loop through chromosomes
    int m_iter = 0;
    for(int c=0; c < C; ++c){
      // Get distances
      const double* Dist = Dist_ptr[c];
      // Get number of markers
      a_uint M_c = M_c_vec[c];
      // Ancestry phased field for individual i at chromosome c
      arma::field<arma::umat> Ancestry_phased_ic(M_c);
      // Ancestry dosage matrix for individual i at chromosome c
      arma::umat Ancestry_dosage_ic(M_c,K);
      //////
      // First marker of chromosome
      //////
      // Get thread-specific genotyping matrix at marker
      arma::umat Geno_init_1 = Geno_init_local[m_iter];
      // Draw ancestry from multinomial distribution
      arma::umat Ancestry_phased_ic1 = rmultinom_cpp(Pi,1,Prop_arma.row(i),Seed_i);
      Seed_i++;
      // Get number of alleles at marker
      arma::uword L1 = LmVec[m_iter];
      // Get matrix of allele frequencies at marker
      arma::mat Freq_1(Freq_ptr[m_iter], K, L1, false, true);
      // Loop through ploidy
      for(a_uint p=0; p < Pi; ++p){
        // Get ancestry of the haplotype
        arma::uword which_k = arma::index_max(Ancestry_phased_ic1.row(p));
        // Draw genotyping from multinomial distribution
        Geno_init_1.row(i) += rmultinom_cpp(1,1,Freq_1.row(which_k),Seed_i);
        Seed_i++;
      }
      // Fill thread-specific genotyping field
      Geno_init_local[m_iter] = Geno_init_1;
      // Fill ancestry phased field
      Ancestry_phased_ic[0] = Ancestry_phased_ic1;
      // Calculate ancestry dosages
      Ancestry_dosage_ic.row(0) = sum(Ancestry_phased_ic1);
      m_iter++;
      //////
      // Other markers of chromosome
      //////
      // Loop through markers
      for(a_uint mc=1; mc < M_c; ++mc){
        // Get thread-specific genotyping matrix at marker
        arma::umat Geno_init_m = Geno_init_local[m_iter];
        // Recombination probabilities
        double d = Dist[mc-1];
        double P_norec = std::exp(-d * SmoothParam / 100.0);
        double P_rec = 1.0 - P_norec;
        // Initialize haplotype-based transition matrix with filled with 1
        arma::mat TransProbHap(K,K,arma::fill::ones);
        // Build square matrix
        arma::mat Prop_mat(K,K);
        // Loop through groups
        for(arma::uword k = 0; k < K; k++){
          // Fill row with admixture proportions
          Prop_mat.row(k) = Prop_arma.row(i);
        }
        // Get final transition probability matrix
        TransProbHap = (arma::mat(K,K,arma::fill::eye) * P_norec) + (TransProbHap * P_rec) % Prop_mat;
        // Get phased ancestry at previous marker
        arma::umat Ancestry_phased_icm_1 = Ancestry_phased_ic[mc-1];
        // Calculate multinomial probabilities
        arma::mat prob = Ancestry_phased_icm_1 * TransProbHap;
        // Initialize phased ancestry at marker
        arma::umat Ancestry_phased_icm(Pi,K);
        // Get number of alleles at marker
        arma::uword Lm = LmVec[m_iter];
        // Get matrix of allele frequencies at marker
        arma::mat Freq_m(Freq_ptr[m_iter], K, Lm, false, true);
        // Loop through ploidy
        for(a_uint p=0; p < Pi; ++p){
          // Draw ancestry from multinomial distribution
          Ancestry_phased_icm.row(p) = rmultinom_cpp(1,1,prob.row(p),Seed_i);
          Seed_i++;
          // Get ancestry of the haplotype
          arma::uword which_k = arma::index_max(Ancestry_phased_icm.row(p));
          // Draw genotyping from multinomial distribution
          Geno_init_m.row(i) += rmultinom_cpp(1,1,Freq_m.row(which_k),Seed_i);
          Seed_i++;
        }
        // Fill thread-specific genotyping field
        Geno_init_local[m_iter] = Geno_init_m;
        // Calculate ancestry dosages
        Ancestry_dosage_ic.row(mc) = sum(Ancestry_phased_icm);
        // Fill ancestry phased field
        Ancestry_phased_ic[mc] = Ancestry_phased_icm;
        m_iter++;
      }
      // Fill ancestry dosage field for individual
      Ancestry_dosage_i[c] = Ancestry_dosage_ic;
    }
    // Fill ancestry dosage field for population
    Ancestry_dosage[i] = Ancestry_dosage_i;
  }
  // Sum the thread-local results in the global result
  #pragma omp critical
  // Loop through markers
  for(a_uint m=0; m < (a_uint)M; ++m){ // cast to avoid compilation warning
    // Sum thread-specific genotyping matrices at marker
    Geno_init[m] += Geno_init_local[m];
  }
  }
  //////
  // Format outputs
  //////
  // Initialize list of ancestry dosages
  List Ancestry(N);
  // Set individual names
  Ancestry.attr("names") = Prop_names[0];
  // Loop through individuals
  for(int i=0; i < N; ++i){
    // Get the field for the individual
    arma::field<arma::umat> Ancestry_dosage_i = Ancestry_dosage[i];
    // Initialize list of ancestry dosages for the individual
    List Ancestry_i(C);
    // Set chromosomes names
    Ancestry_i.attr("names") = Chr_names;
    // Loop through chromosomes
    for(int c=0; c < C; ++c){
      // Get marker names for chromosome
      CharacterVector Marker_names_c = Marker_names_chr[c];
      // Get ancestry dosage matrix at chromosome
      arma::umat Ancestry_dosage_ic = Ancestry_dosage_i[c];
      // Convert from arma::mat to NumericMatrix
      NumericMatrix Ancestry_ic = wrap(Ancestry_dosage_ic);
      // Set row and column names
      Ancestry_ic.attr("dimnames") = List::create(Marker_names_c,Prop_names[1]);
      // Fill ancestry dosage list
      Ancestry_i[c] = Ancestry_ic;
    }
    Ancestry[i] = Ancestry_i;
  }
  // Initialize list of genotyping
  List Geno(M);
  // Set marker names
  Geno.attr("names") = Marker_names;
  // Loop through markers
  for(int m=0; m < M; ++m){
    // Convert from arma::mat to NumericMatrix
    NumericMatrix Geno_m = wrap(Geno_init[m]);
    // Get allele frequencies at marker
    NumericMatrix Freq_m = Freq[m];
    // Get row and column names of allele frequency matrix
    List Freq_m_names = Freq_m.attr("dimnames");
    // Set row and column names of the genotypin matrix
    Geno_m.attr("dimnames") = List::create(Prop_names[0],Freq_m_names[1]);
    // Fill list
    Geno[m] = Geno_m;
  }
  // Return list of outputs
  List res = List::create(Named("Ancestry") = Ancestry,
                          Named("Geno") = Geno);
  return(res);
}


  //' Deduce admixture proportions from ancestry dosages along chromosomes
  //'
  //' @param Ancestry
  //' matrix of admixture proportions of dimension
  //' "number of individuals" x "number of groups"
  //' @return Matrix of admixture proportions
// [[Rcpp::export(.DeduceProp)]]
NumericMatrix DeduceProp(const List & Ancestry){
  // Initial quantities
  int N =  Ancestry.length();
  CharacterVector Ind_names = Ancestry.attr("names");
  List Ancestry_1 = Ancestry[0];
  int C =  Ancestry_1.length();
  NumericMatrix Ancestry_11 = Ancestry_1[0];
  List Ancestry_names = Ancestry_11.attr("dimnames");
  int K = Ancestry_11.ncol();
  // Initialize admixture proportion matrix
  arma::mat Prop_arma(N,K);
  // Loop through individuals
  for(int i=0; i < N; ++i){
    // Get list of ancestry dosages for individual
    List Ancestry_i = Ancestry[i];
    // Loop through chromosomes
    for(int c=0; c < C; ++c){
      // Get matrix of ancestry dosages for chromosomes
      arma::mat Ancestry_ic = Ancestry_i[c]; //// DEEP COPY ?
      // Sum ancestry dosages over rows (=markers)
      Prop_arma.row(i) += sum(Ancestry_ic);
    }
    // Standardize
    Prop_arma.row(i) /= accu(Prop_arma.row(i));
  }
  // Convert to NumericMatrix and
  NumericMatrix Prop = wrap(Prop_arma);
  // Set row and column names
  Prop.attr("dimnames") = List::create(Ind_names, Ancestry_names[1]);
  // Return matrix of admixture proportions
  return(Prop);
}

 
 //' Sample allele read depth according to allele dosages
 //'
 //' @param Geno
 //' List of simulated genotying matrices 
 //' @param Depth
 //' matrix of allele read depths
 //' @param SeqError
 //' Sequencing error rate
 //' @param Seed
 //' Seed for reproducibility
 //' @param NbThreads
 //' Number of threads to be used (positive integer) with a default value of 0
 //' setting automatically all threads available
 //' @return list of two elements: ancestry and genotyping
// [[Rcpp::export(.SampleReads)]]
List SampleReads(const List & Geno, const arma::mat & Depth, double SeqError=0,
                 int Seed = 123, int NbThreads = 0){
  // Initial quantities
  a_uint M =  Geno.length();
  CharacterVector MarkerNames = Geno.attr("names");
  NumericMatrix Geno_1 = Geno[0];
  a_uint N =  Geno_1.nrow();
  CharacterVector IndNames = rownames(Geno_1);
  std::vector<CharacterVector> AlleleNames(M);
  arma::field<arma::umat> AlleleDepth_init(M);
  // Set threads
  int NbThreadsMax = omp_get_num_procs();
  if(NbThreads > NbThreadsMax || NbThreads == 0) NbThreads = NbThreadsMax;
  if(NbThreads < 0) NbThreads = 1;
  // Initialize genotyping matrix addresses
  std::vector<double*> Geno_ptr(M);
  // Initialize number of alleles at marker
  int Lm;
  // Initialize vector of number of alleles by marker
  std::vector<a_uint> LmVec(M);
  // Loop through markers
  for(size_t m=0; m<Geno_ptr.size(); ++m){
    // Get address of the genotyping matrix
    Geno_ptr[m] = getNumMatrixAddr(Geno, m, &Lm);
    // Fill vector of number of alleles by marker
    LmVec[m] = Lm;
    // Fill allele names
    NumericMatrix Geno_m = Geno[m];
    AlleleNames[m] = colnames(Geno_m);
  }
  // Beginning of multi-thread section.
  #pragma omp parallel num_threads(NbThreads)
  {
  // Loop through markers
  #pragma omp for
  for(a_uint m=0; m < M; ++m){
    // Define marker-specific seed
    int Seed_m = Seed+m;
    // Get number of alleles at marker
    arma::uword Lm = LmVec[m];
    // Get matrix of allele frequencies at marker
    arma::mat Geno_m(Geno_ptr[m], N, Lm, false, true);
    // Initialize AlleleDepth_init at marker
    arma::umat AlleleDepth_init_m(N, Lm);
    // Loop through individuals
    for(a_uint i=0; i < N; ++i){
      // Compute ratios
      arma::rowvec Geno_mi_ratio = Geno_m.row(i)/accu(Geno_m.row(i));
      Geno_mi_ratio = Geno_mi_ratio*(1-SeqError) + SeqError/Lm;
      // Sample reads
      AlleleDepth_init_m.row(i) = rmultinom_cpp(1, Depth.at(i,m), Geno_mi_ratio, Seed_m);
      Seed_m += Depth.at(i,m);
    }
    // Fill field
    AlleleDepth_init[m] = AlleleDepth_init_m;
  }
  }
  // Initialize list of allele depth
  List AlleleDepth(M);
  // Set individual names
  AlleleDepth.attr("names") = MarkerNames;
  // Loop through individuals
  for(a_uint m=0; m < M; ++m){
    // Get allele depth at marker
    arma::umat AlleleDepth_init_m = AlleleDepth_init[m];
    // Get allele names ar marker
    CharacterVector AlleleNames_m = AlleleNames[m];
    // Convert to NumericMatrix
    NumericMatrix AlleleDepth_m = wrap(AlleleDepth_init_m);
    rownames(AlleleDepth_m) = IndNames;
    colnames(AlleleDepth_m) = AlleleNames_m;
    // Fill list
    AlleleDepth[m] = AlleleDepth_m;
  }
  // Return output
  return AlleleDepth;
}
   
