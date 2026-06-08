#include "AdmixUtils.h"
#include <omp.h>

// [[Rcpp::plugins(openmp)]]
// [[Rcpp::depends(RcppArmadillo)]]
using namespace Rcpp;


 //' Format the data for the individual to be analyzed
 //'
 //' @param Geno
 //' List of genotying matrices of size "number of markers",
 //' with each matrix of dimension "number of individuals" x "number of alleles"
 //' whose elements consists of discrete or continuous dosages
 //' @param Freq
 //' List of allele frequency matrices of size "number of markers",
 //' with each matrix of dimension "number of groups" x "number of alleles"
 //' @param GeneticMap
 //' Dataframe with three columns: Chromosome, Marker, and Distance,
 //' with "number of markers" rows. Distance must be in cM
 //' @param Ind
 //' std::string with the name of individual
 //' @param K_active
 //' arma::uvec pointing to the active groups for the individual
 //' @param NbThreads
 //' Number of threads to be used (positive integer) with 0 default values
 //' setting automatically all threads available
 //' @return A list of three items: a list of size "number of chromosomes" with
 //' with non-missing genotypes (Geno), a list of size "number of chromosomes" 
 //' with non-missing allele frequencies (Freq), and genetic map dataframe (GeneticMap)
// [[Rcpp::export(.FormatLocal)]]
List FormatLocal(const List& Geno, const List& Freq, const DataFrame& GeneticMap,
                 std::string Ind, arma::uvec K_active, int P, int NbThreads=0){
  // Initial quantities
  int M = Geno.length();
  int K_new = K_active.n_elem;
  NumericMatrix Geno_1 = Geno[0];
  int N = Geno_1.nrow();
  NumericMatrix Freq_1 = Freq[0];
  int K = Freq_1.nrow();
  CharacterVector Individuals = rownames(Geno_1);
  CharacterVector Groups = rownames(Freq_1);
  CharacterVector Chromosome = GeneticMap["Chromosome"];
  CharacterVector Marker = GeneticMap["Marker"];
  NumericVector Distance = GeneticMap["Distance"];
  std::vector<std::string> Chromosome_std = as<std::vector<std::string>>(Chromosome);
  std::vector<std::string> Marker_std = as<std::vector<std::string>>(Marker);
  std::vector<double> Distance_std = as<std::vector<double>>(Distance);
  // Get position of the individual
  std::vector<std::string> Individuals_std = as<std::vector<std::string>>(Individuals);
  std::vector<int> Index = FindPositions(Individuals_std, Ind);
  // Get name of active groups
  CharacterVector Groups_new(K_new);
  for(int k=0; k < K_new; ++k) Groups_new[k] = Groups[K_active[k]-1];
  // Get number of chromosomes
  std::vector<std::string> Chromosome_unique = UniqueString(Chromosome_std);
  int C = Chromosome_unique.size();
  // Set threads
  int NbThreadsMax = omp_get_num_procs();
  if(NbThreads > NbThreadsMax || NbThreads == 0) NbThreads = NbThreadsMax;
  if(NbThreads < 0) NbThreads = 1;
  if(NbThreads > C) NbThreads = C;
  // Define vectors storing the memory address of matrices inside Geno and Freq
  std::vector<double*> GenoPtr(M);
  std::vector<double*> FreqPtr(M);
  std::vector<int> LmVec(M);
  int Lm;
  for(int m=0; m < M; ++m){
    GenoPtr[m] = getNumMatrixAddr(Geno, m);
    FreqPtr[m] = getNumMatrixAddr(Freq, m, &Lm);
    LmVec[m] = Lm;
  }
  // Set fields and attributes
  arma::field<arma::field<arma::rowvec>> Geno_new(C);
  arma::field<arma::field<arma::mat>> Freq_new(C);
  std::vector<std::vector<std::string>> MarkerPerChr(C);
  std::vector<std::vector<std::string>> ChromosomePerChr(C);
  std::vector<std::vector<double>> DistancePerChr(C);
  // Finite values indicator
  std::vector<arma::uvec> FiniteIndicator(C);
  // beginning of multi-thread section.
  #pragma omp parallel num_threads(NbThreads) 
  {
  // Loop through chromosomes
  #pragma omp for
  for(int c=0; c < C; ++c){
    // Get positions associated with chromosome
    std::string Chromosome_unique_c = Chromosome_unique[c];
    std::vector<int> Positions = FindPositions(Chromosome_std, Chromosome_unique_c);
    size_t M_c = Positions.size();
    // Set vector of attributes
    std::vector<std::string> MarkerPerChr_c(M_c);
    std::vector<std::string> ChromosomePerChr_c(M_c);
    std::vector<double> DistancePerChr_c(M_c);
    // Set fields for chromosome
    arma::field<arma::rowvec> Geno_c(M_c);
    arma::field<arma::mat> Freq_c(M_c);
    // Missing value indicator for chromosome
    arma::uvec FiniteIndicator_c(M_c);
    // Loop through markers of the chromosome
    for(size_t mc=0; mc < M_c; ++mc){
      // Get number of alleles
      int Lm = LmVec[Positions[mc]];
      // Get genotyping and allele frequency matrices at marker
      // arma::mat advanced constructor allows to use the address of the matrix
      arma::mat Freq_m(FreqPtr[Positions[mc]], K, Lm, false, true);
      arma::mat Geno_m(GenoPtr[Positions[mc]], N, Lm, false, true);
      // Get genotyping for target individual
      arma::rowvec Geno_mi = Geno_m.row(Index[0]);
      // Fill vector of attributes
      MarkerPerChr_c[mc] = Marker_std[Positions[mc]];
      ChromosomePerChr_c[mc] = Chromosome_std[Positions[mc]];
      DistancePerChr_c[mc] = Distance_std[Positions[mc]];
      // Test if missing value
      if(Geno_mi.is_finite()){
        FiniteIndicator_c[mc] = 1;
        // Scale to ploidy
        Geno_mi = Geno_mi*P/accu(Geno_mi);
        // fill Geno field
        Geno_c[mc] = Geno_mi;
        // Test if K_new inferior to K and fill Freq field
        arma::mat Freq_m_new;
        if(K_new<K){
          // Build new Freq matrix for active groups
          Freq_m_new = Freq_m.rows(K_active-1);
          Freq_c[mc] = Freq_m_new;
        }else{
          Freq_c[mc] = Freq_m;
        }
      }
    }
    // Fill outputs
    Geno_new[c] = Geno_c;
    Freq_new[c] = Freq_c;
    FiniteIndicator[c] = FiniteIndicator_c;
    MarkerPerChr[c] = MarkerPerChr_c;
    ChromosomePerChr[c] = ChromosomePerChr_c;
    DistancePerChr[c] = DistancePerChr_c;
  }
  }
  // Get final number of chromosomes and markers
  std::vector<int> C_new_Index;
  std::vector<int> M_c_vector;
  int M_final = 0;
  std::vector<arma::uvec> FiniteIndicatorIndex;
  std::vector<std::string> Chromosome_unique_new;
  for(int c=0; c < C; ++c){
    arma::uvec FiniteIndicator_c_Index = find(FiniteIndicator[c]==1);
    int M_c = FiniteIndicator_c_Index.n_elem;
    if(M_c>0){
      M_final += M_c;
      FiniteIndicatorIndex.push_back(FiniteIndicator_c_Index);
      C_new_Index.push_back(c);
      M_c_vector.push_back(M_c);
      Chromosome_unique_new.push_back(Chromosome_unique[c]);
    }
  }
  size_t C_new = Chromosome_unique_new.size();
  if(C_new==0) throw std::runtime_error("Only missing values for the individual");
  // // Outputs
  List Geno_final(C_new);
  List Freq_final(C_new);
  CharacterVector Chromosome_new(M_final);
  CharacterVector Marker_new(M_final);
  NumericVector Distance_new(M_final);
  // Loop through chromosomes
  int m_iter = 0;
  for(size_t c=0; c < C_new; ++c){
    // Get number of markers
    int M_c = M_c_vector[c];
    // Get index of markers
    arma::uvec FiniteIndicator_c_Index = FiniteIndicatorIndex[c];
    // Get Geno and Freq fields
    arma::field<arma::rowvec> Geno_new_c = Geno_new[C_new_Index[c]];
    arma::field<arma::mat> Freq_new_c = Freq_new[C_new_Index[c]];
    CharacterVector MarkerPerChr_c = wrap(MarkerPerChr[C_new_Index[c]]);
    CharacterVector ChromosomePerChr_c = wrap(ChromosomePerChr[C_new_Index[c]]);
    NumericVector DistancePerChr_c = wrap(DistancePerChr[C_new_Index[c]]);
    // Initialize Geno and Freq lists
    List Geno_final_c(M_c);
    List Freq_final_c(M_c);
    CharacterVector Marker_c(M_c);
    // Loop through markers
    for(int mc=0; mc < M_c; ++mc){
      // Initialize Geno and Freq matrices
      NumericVector Geno_final_cm = wrap(Geno_new_c[FiniteIndicator_c_Index[mc]]);
      NumericMatrix Freq_final_cm = wrap(Freq_new_c[FiniteIndicator_c_Index[mc]]);
      // Set rownames
      rownames(Freq_final_cm) = Groups_new;
      // Fill lists
      Geno_final_c[mc] = Geno_final_cm;
      Freq_final_c[mc] = Freq_final_cm;
      Marker_c[mc] = MarkerPerChr_c[FiniteIndicator_c_Index[mc]];
      Marker_new[m_iter] = MarkerPerChr_c[FiniteIndicator_c_Index[mc]];
      Chromosome_new[m_iter] = ChromosomePerChr_c[FiniteIndicator_c_Index[mc]];
      Distance_new[m_iter] = DistancePerChr_c[FiniteIndicator_c_Index[mc]];
      m_iter++;
    }
    // Set marker names
    Geno_final_c.attr("names") = Marker_c;
    Freq_final_c.attr("names") = Marker_c;
    // Fill lists
    Geno_final[c] = Geno_final_c;
    Freq_final[c] = Freq_final_c;
  }
  // Build GeneticMap
  DataFrame GeneticMap_new = DataFrame::create(Named("Chromosome") = Chromosome_new,
                                               Named("Marker") = Marker_new,
                                               Named("Distance") = Distance_new);
  //Set chromosome names
  Geno_final.attr("names") = wrap(Chromosome_unique_new);
  Freq_final.attr("names") = wrap(Chromosome_unique_new);
  // Return outputs
  return List::create(Named("Geno") = Geno_final,
                      Named("Freq") = Freq_final,
                      Named("GeneticMap") = GeneticMap_new);
}


 //' Generate the matrix of ancestry dosages (SxK)
 //'
 //' @param K
 //' Number of groups to consider
 //' @param P
 //' Ploidy level
 //' @return arma::umat of ancestry dosages of dimensions "number of states" x
 //' "number of groups"
// [[Rcpp::export(.AncestryStates)]]
arma::umat AncestryStates(const a_uint K, const a_uint P){
  // Compute the number of repeated combinations
  a_uint S = BinomialCoefficient(K+P-1,P);
  a_uint row = 0;
  // Generate repeated combinations
  arma::umat CombMat(S, P);
  std::vector<a_uint> indx(P,1);
  a_uint* indx_ptr = &(indx[0]);
  while(true) {
    for(a_uint i = 0; i < P; i++) CombMat.at(row, i) = indx_ptr[i];
    row++;
    if(row > S-1) break;
    a_uint i = 0;
    while(i < P && indx_ptr[i] == K) i++;
    if(i == P) break;
    indx_ptr[i]++;
    for(a_uint j = 0; j < i; j++) indx_ptr[j] = indx_ptr[i];
  }
  // Transformation into counts
  arma::umat CountMat(S,K);
  for(a_uint s = 0; s < S; s++){
    for(a_uint p = 0; p < P; p++){
      a_uint index = CombMat.at(s,p) - 1;
      CountMat.at(s,index) += 1.0;
    }
  }
  return CountMat;
}

 //' Generate the matrix of ancestry dosages (K x S).
 //' A transposed version of AncestryStates (see above).
 //' This is needed for the new algorithm using a redefined StateProb struct.
 //' @param K
 //' Number of groups to consider
 //' @param P
 //' Ploidy level
 //' @return arma::umat of ancestry dosages of dimensions K x S (number of states)
// [[Rcpp::export(.tAncestryStates)]]
arma::umat tAncestryStates(const a_uint K, const a_uint P){
  // Compute the number of repeated combinations
  a_uint S = BinomialCoefficient(K+P-1,P);
  a_uint col = 0;
  // Generate repeated combinations
  arma::umat CombMat(P, S, arma::fill::zeros);
  std::vector<a_uint> indx(P,1);

  a_uint* indx_ptr = &(indx[0]);

  while(true) {
    for(a_uint i = 0; i < P; i++) CombMat.at(i, col) = indx_ptr[i];
    col++;
    if(col > S-1) break;
    a_uint i = 0;
    while(i < P && indx_ptr[i] == K) i++;
    if(i == P) break;
    indx_ptr[i]++;
    for(a_uint j = 0; j < i; j++) indx_ptr[j] = indx_ptr[i];
  }
  indx_ptr = NULL;

  // Transformation into counts
  arma::umat CountMat(K,S,arma::fill::zeros);
  for(a_uint s = 0; s < S; s++){
    for(a_uint p = 0; p < P; p++){
      a_uint index = CombMat.at(p,s) - 1;
      CountMat.at(index,s) += 1;
    }
  }
  return CountMat;
}

 //' Compute the initial probabilities
 //'
 //' @param Prop
 //' arma::vec of admixture proportions of size "number of groups"
 //' @param P
 //' Ploidy level
 //' @return arma::vec of initial probabilities of size "number of states"
// [[Rcpp::export(.InitProbCompute)]]
arma::vec InitProbCompute(const arma::vec& Prop, const int& P){
  // Initial quantities
  a_uint K = Prop.n_elem;
  // Calculate allele ancestry states
  arma::umat Ancestry = AncestryStates(K, P);
  a_uint S = Ancestry.n_rows;
  arma::vec res(S);
  // Loop through allele ancestry states
  for(a_uint s = 0; s < S; s++){
    // Calculate Multinomial probability
    res[s] = MultinomialProb(Ancestry.row(s),Prop);
  }
  return res;
}


 //' Compute the transition probability matrices for a set of genetic distances
 //'
 //' @param Prop
 //' arma::vec of admixture proportions of size "number of groups"
 //' @param P
 //' Ploidy level
 //' @param Dist
 //' arma::vec of genetic distances in cM
 //' @param SmoothParam
 //' Smoothing parameter corresponding to the number of generations since admixture
 //' @param NbThreads
 //' Number of threads to be used (positive integer) with 0 default values
 //' setting automatically all threads available
 //' @return arma::cube of transition probabilities
// [[Rcpp::export(.TransProbCompute)]]
arma::cube TransProbCompute(const arma::vec& Prop, const int& P,
                            const arma::vec& Dist, const double& SmoothParam,
                            int NbThreads = 0){
  // Initial quantities
  a_uint K = Prop.n_elem;
  a_uint D = Dist.n_elem;
  std::vector<a_uint> Groups(K);
  for (a_uint k = 0; k < K; ++k) Groups[k] = k+1;
  a_uint SS = BinomialCoefficient(P+K-1,P);
  arma::cube res(SS,SS,D);
  // Set threads
  if(NbThreads < 0) NbThreads = 1;
  int NbThreadsMax = omp_get_num_procs();
  if(NbThreadsMax > (int)D && (NbThreads > (int)D || NbThreads == 0)){
    NbThreads = D;
  }else if(NbThreads > NbThreadsMax || NbThreads == 0){
    NbThreads = NbThreadsMax;
  }
  // Beginning of multi-thread section.
  #pragma omp parallel num_threads(NbThreads)
  {
  #pragma omp for
  // Loop through genetic distances
  for(a_uint d = 0; d < D; d++){
    // Recombination probabilities
    double P_norec = std::exp(-Dist[d] * SmoothParam / 100.0);
    double P_rec = 1.0 - P_norec;
    // Haplotype-based transition matrix
    arma::mat TransProbHap(K,K,arma::fill::ones);
    arma::mat Prop_mat(K,K);
    for(a_uint k = 0; k < K; k++){
      for(a_uint kk = 0; kk < K; kk++){
        Prop_mat.at(k,kk) = Prop.at(kk);
      }
    }
    TransProbHap = (arma::mat(K,K,arma::fill::eye) * P_norec) + (TransProbHap * P_rec) % Prop_mat;
    arma::mat TransProb = TransProbHap;
    // Initialize states
    std::vector<std::vector<a_uint>> States(K);
    for(a_uint k = 0; k < K; k++){
      States[k].push_back(k + 1);
    }
    a_uint S = States.size();
    // Loop through ploidy
    for(int p = 1; p < P; p++){
      // Update number of states for increased ploidy level
      for(a_uint k = 1; k < K; k++){
        for(a_uint s = 0; s < S; s++){
          States.push_back(States[s]);
        }
      }
      size_t i = 0;
      std::vector<a_uint> toto(K*S);
      for(a_uint k = 0; k < K; k++) {
        for(a_uint s = 0; s < S; s++) {
          toto[i] = Groups[k];
          i++;
        }
      }
      S = States.size();
      // Update states for increased ploidy level
      for(a_uint s = 0; s < S; s++){
        std::vector<a_uint> & States_s = States[s];
        States_s.push_back(toto[s]);
        std::sort(States_s.begin(), States_s.end());
      }
      // Get unique states after sorting
      std::vector<a_uint> States_id(S);
      std::vector<std::vector<a_uint>> States_unique = UniqueIntList(States, States_id);
      // States = States_unique;
      States = std::move(States_unique);
      S = States.size();
      // Extend transition probability for increased ploidy levels
      TransProb = kron(TransProbHap,TransProb);
      // Simplify transition probability over duplicated states
      TransProb = SimplifyTransProb(TransProb, States_id);
    }
    res.slice(d) = TransProb;
  }
  }
  return res;
}


 //' Compute the transition probability sparse matrix components according to
 //' a maximum number of recombinations
 //'
 //' @param Prop
 //' arma::vec of admixture proportions of size "number of groups"
 //' @param P
 //' Ploidy level
 //' @param MaxRec
 //' Maximum number of recombinations
 //' @param NbThreads
 //' Number of threads to be used (positive integer) with 0 default values
 //' setting automatically all threads available
 //' @return arma::cube of transition probabilities
// [[Rcpp::export(.TransProbComponents)]]
arma::field<arma::sp_mat> TransProbComponents(const arma::vec & Prop,
                                              const int P,
                                              int MaxRec = 2,
                                              int NbThreads = 0){
  // Threading
  int NbThreadsMax = omp_get_num_procs();
  if(NbThreads > NbThreadsMax || NbThreads == 0) NbThreads = NbThreadsMax;
  if(NbThreads < 0) NbThreads = 1;
  // Check MaxRec
  if((MaxRec < 0) || (MaxRec > P)) MaxRec = P;
  // Initial quantities
  a_uint K = Prop.n_elem;
  const double* Prop_ptr = &(Prop[0]);  
  // Generate States
  arma::umat tStates = tAncestryStates(K, P);
  a_uint S = tStates.n_cols;
  
  arma::field<arma::sp_mat> ProbList(MaxRec+1); // 1st one is the 0 recombination sparse matrix
  // Generate 0 recombination sparse matrix
  ProbList[0] = arma::speye<arma::sp_mat>(S,S);
  
  // Return 0 recombination sparse matrix if asked, albeit this doesn't make much sense ...
  if(MaxRec == 0) return(ProbList.row(0));
  
  // Build hash table
  std::unordered_map<a_uint, a_uint> AncestryHashTable;

  for(a_uint s = 0; s < S; s++){
    a_uint StateKey = StateToCoord(tStates.colptr(s), K, P);
    AncestryHashTable[StateKey] = s;
  }
  // allocate std::vector object storing empty coordinate and values for each recomb
  std::vector<arma::umat> ProbSpMat_loc( MaxRec, arma::umat(2,0) );
  std::vector<arma::vec> ProbSpMat_val( MaxRec, arma::vec() );
  
  //// BEGINING OF MULTI-THREADED SECTION
  #pragma omp parallel num_threads(NbThreads)
  {
    // thread-local objects, will accumulate the results for each thread
    std::vector<arma::umat> LocalProbSpMat_loc( MaxRec, arma::umat(2,0) );
    std::vector<arma::vec> LocalProbSpMat_val( MaxRec, arma::vec() );
  
    // Loop through states
    #pragma omp for
    for(a_uint s = 0; s < S; s++){
      // Get state s
      const arma::uvec State_s = tStates.col(s);
      
      // Perform MaxRec recombinations
      state_prob_map StateProbMap;
      StateProbMap.emplace(StateProb(State_s, 1.0, State_s), 1);
      
      for (int iRec = 0; iRec < MaxRec; iRec++){
        
        // Empty coordinate and values (references)
        arma::umat & ProbSpMat_i_loc = LocalProbSpMat_loc[iRec];
        arma::vec & ProbSpMat_i_val = LocalProbSpMat_val[iRec];
        
        state_prob_map StateProbMapTmp;
        state_prob_map::iterator it = StateProbMap.begin();
  
        while(it != StateProbMap.end()){
          const StateProb & StateProbInput = it->first;
          a_uint n = it->second;
          // Call n times MakeRecomb() on each element of the map StateProbMap coming from the prior recombination
          // for(a_uint i=0; i<n; ++i) MakeRecomb(StateProbInput, Prop_ptr, StateProbMapTmp);
          MakeRecomb(StateProbInput, Prop_ptr, StateProbMapTmp, n);
          it++;
        }
        // The memory block ownership is transferred from StateProbMapTmp to StateProbMap
        StateProbMap.swap(StateProbMapTmp);
        // Compute probability for the number of recombination
        arma::vec ProbVec = SumStateProb(StateProbMap, AncestryHashTable, S, P, K);
        // Fill coordinates and values
        arma::vec ProbVec_val(ProbVec.n_elem);
        arma::umat ProbVec_loc(2, ProbVec.n_elem);
        a_uint u = 0;
        for(a_uint ipv=0; ipv<ProbVec.n_elem; ipv++){
          if(ProbVec.at(ipv) > 0){
            // Keep ProbVec values (probabilities) > 0
            ProbVec_val.at(u) = ProbVec.at(ipv);
            // Fill the umat of coordinates
            ProbVec_loc.at(0,u) = s;
            ProbVec_loc.at(1,u) = ipv;
            u++;
          }
        }
        // reduce nb of col to u
        if(u < ProbVec.n_elem){
          ProbVec_val.resize(u);
          ProbVec_loc.resize(2,u);
        }
        // Append coordinates and values for the current recombination iRec.
        ProbSpMat_i_loc = join_rows(ProbSpMat_i_loc,ProbVec_loc);
        ProbSpMat_i_val = join_cols(ProbSpMat_i_val,ProbVec_val);
        
      } // End of loop over MaxRec
      
    } // END OF PARALLELIZED LOOP OVER S
    
    // A critical section execute incoming threads one thread at a time in undefined order
    // But never mind the order. The sparse matrix constructor only needs nonzero values and their coordinates.
    #pragma omp critical
    {
      for(int iRecomb = 0; iRecomb < MaxRec; iRecomb++){
        ProbSpMat_loc[iRecomb] = join_rows(ProbSpMat_loc[iRecomb], LocalProbSpMat_loc[iRecomb]);
        ProbSpMat_val[iRecomb] = join_cols(ProbSpMat_val[iRecomb], LocalProbSpMat_val[iRecomb]);
      }
    }
  } // END MULTI-THREADED SECTION
  
  // Fill the final arm::field of spare matrix (one spare matrix per recombination)
  for(int iRecomb = 0; iRecomb < MaxRec; iRecomb++){
    ProbList[iRecomb+1] = arma::sp_mat(ProbSpMat_loc[iRecomb], ProbSpMat_val[iRecomb]);
  }
  return ProbList;
}



 //' Compute the the exact emission probability
 //'
 //' @param Geno
 //' arma::vec of genotypic scores
 //' @param Ancestry
 //' arma::urowvec of ancestry dosages
 //' @param Freq
 //' arma::mat of allele frequencies
 //' @return Exact emission probability
// [[Rcpp::export(.EmissionProbExact)]]
double EmissionProbExact(const arma::vec& Geno,
                         const arma::urowvec& Ancestry,
                         const arma::mat& Freq) {
  // Initial quantities
  a_uint Lm = Geno.n_elem;
  a_uint P = accu(Geno);
  a_uint K = Ancestry.n_elem;
  size_t i = 0;
  // Vector of observed alleles ancestry id
  std::vector<a_uint> id(P);
  for (a_uint k = 0; k < K; ++k) {
    a_uint repeat = Ancestry[k];
    for (a_uint j = 0; j < repeat; ++j) {
      id[i] = k; i++;
    }
  }
  // Vector of observed alleles id
  std::vector<a_uint> idd(P);
  a_uint num=1, denom=1;
  i = 0;
  for (a_uint l = 0; l < Lm; ++l) {
    a_uint repeat = Geno[l];
    for (a_uint j = 0; j < repeat; ++j) {
      idd[i] = l;
      i++;
      num *= i;
      denom *= (j+1);
    }
  }
  // Number of permutations with repetitions.
  num = num / denom;
  // List of permutations
  i = 0;
  std::vector<std::vector<a_uint>> Plist(num);
  do {
    Plist[i] = idd; i++;
  } while (std::next_permutation(idd.begin(), idd.end()));
  // Matrix of frequencies
  arma::mat Fi(P, Lm, arma::fill::zeros);
  for (a_uint i = 0; i < P; ++i) {
    Fi.row(i) = Freq.row(id[i]);
  }
  // Calculate probability
  double res = 0.0;
  for (size_t i = 0; i < num; ++i) {
    const std::vector<a_uint> & Plist_i = Plist[i];
    double res_i = 1.0;
    for (a_uint j = 0; j < P; ++j) {
      res_i *= Fi.at(j, Plist_i[j]);
    }
    res += res_i;
  }
  return res;
}

 //' Compute the the approximate emission probability
 //'
 //' @param Geno
 //' arma::vec of genotypic scores
 //' @param Ancestry
 //' arma::urowvec of ancestry dosages
 //' @param Freq
 //' arma::mat of allele frequencies
 //' @return Approximate emission probability
// [[Rcpp::export(.EmissionProbApprox)]]
double EmissionProbApprox(const arma::vec& Geno,
                          const arma::urowvec & Ancestry,
                          const arma::mat& Freq) {
  // Initial quantities
  arma::uword Lm = Geno.n_elem;
  int P = accu(Geno);
  double sum;
  arma::uword K = Ancestry.n_elem;
  double res = 1.0;
  arma::rowvec Ancestry_prop = arma::conv_to<arma::rowvec>::from(Ancestry) / P; //// QUESTION: why rowvec ?
  // Average Freq
  for (arma::uword l = 0; l < Lm; ++l) {
    sum = 0.0;
    for (arma::uword k = 0; k < K; ++k) {
      sum += Freq.at(k, l) * Ancestry_prop.at(k);
    }
    res *= std::pow(sum, Geno[l]);
  }
  return res;
}

 
 //' Format the data for the individual to be analyzed
 //'
 //' @param Geno
 //' Genotyping list of size "number of chromosomes"
 //' @param Prop
 //' arma::vec of admixture proportions
 //' @param P
 //' Ploidy level
 //' @param Freq
 //' Allele frequency list of size "number of chromosomes"
 //' @param PairwiseDist
 //' List of DataFrame of size "number of chromosomes" with genetic distances 
 //' between adjacent markers
 //' @param DistVal
 //' arma::vec of unique distance value to calculate
 //' @param SmoothParam
 //' Smoothing parameter corresponding to the number of generations since admixture
 //' @param MaxRec
 //' Maximum number of recombinations
 //' @param EmisProbMaxPermut
 //' Maximum number of permutations involved in computing exact emission probability
 //' @param NbThreads
 //' Number of threads to be used (positive integer) with 0 default values
 //' setting automatically all threads available
 //' @return A list of four items: two list of size "number of chromosomes" with
 //' with Posterior or Viterbi ancestry dosages, the log-likelihood, and a list
 //' of size "number of chromosomes" indicating the type of emission probability
 //' calculated per marker
// [[Rcpp::export(.ForwardBackward)]]
List ForwardBackward(const List& Geno, const arma::vec& Prop, const int P,
                     const List& Freq, const List& PairwiseDist, 
                     const arma::vec& DistVal, const double SmoothParam, 
                     const int MaxRec = -1, const bool DistInt = false,
                     const int EmisProbMaxPermut = 0, 
                     int NbThreads = 0){
  // Initial quantities
  int C = Geno.length();
  CharacterVector Chromosomes = Geno.names();
  // Get group information
  a_uint K = Prop.n_elem;
  List Freq_1 = Freq[0];
  NumericMatrix Freq_11 = Freq_1[0];
  CharacterVector GroupNames = rownames(Freq_11);
  // Generate states
  arma::umat Ancestry = AncestryStates(K,P);
  arma::mat Ancestry_States_Prop = arma::conv_to<arma::mat>::from(Ancestry)/P;
  a_uint S = Ancestry.n_rows;
  // Set threads
  int NbThreadsMax = omp_get_num_procs();
  if(NbThreads > NbThreadsMax || NbThreads == 0) NbThreads = NbThreadsMax;
  if(NbThreads < 0) NbThreads = 1;
  if(NbThreads > C) NbThreads = C;
  // Pointers Rcpp objects
  std::vector<double*> Dist_ptr(C);
  std::vector<double*> RecIndex_ptr(C);
  std::vector< std::vector<double*> > Geno_ptr(C);
  std::vector< std::vector<double*> > Freq_ptr(C);
  // Initialize number of alleles per marker
  std::vector< std::vector<int> > LmVec(C);
  // Loop throuch chromosomes to get addresses
  for(int c=0; c<C; c++){
    // Get elements for chromosome
    List Geno_c(Geno[c]);
    List Freq_c(Freq[c]);
    DataFrame PairwiseDist_c(PairwiseDist[c]);
    // Get addresses for Dist and RecIndex
    Dist_ptr[c] = getNumVecAddr(PairwiseDist_c, 3);
    RecIndex_ptr[c] = getNumVecAddr(PairwiseDist_c, 4);
    // Number of markers for chromosome
    int M_c = Freq_c.length();
    // Get addresses for Geno and and Freq
    std::vector<double*> Geno_c_ptr(M_c);
    std::vector<double*> Freq_c_ptr(M_c);
    std::vector<int> LmVec_c(M_c);
    // Loop through markers
    for(int mc=0; mc < M_c; mc++){
      // Get addresses for Geno and freq
      Geno_c_ptr[mc] = getNumVecAddr(Geno_c, mc, &(LmVec_c[mc]) );
      Freq_c_ptr[mc] = getNumMatrixAddr(Freq_c, mc);
    }
    // Swapping instead of copying the data to avoid an deep copy
    Geno_ptr[c].swap(Geno_c_ptr);
    Freq_ptr[c].swap(Freq_c_ptr);
    LmVec[c].swap(LmVec_c);
  }
  // Initial probabilities
  arma::vec InitProb = InitProbCompute(Prop,P);
  // Transition probabilities
  arma::cube TransProb_cube;
  arma::field<arma::sp_mat> TransProb_field;
  if(MaxRec>-1){
    TransProb_field = TransProbComponents(Prop, P , MaxRec, NbThreads);
  }else if(DistInt){
    TransProb_cube = TransProbCompute(Prop, P, DistVal, SmoothParam, NbThreads);
  }
  // Result objects
  double LogLik = 0.0;
  arma::field<arma::mat> Posterior_K(C);
  arma::field<arma::mat> Viterbi_K(C);
  std::vector<std::vector<std::string> > EmisProbType(C);
  // // Beginning of multi-thread section
  #pragma omp parallel num_threads(NbThreads)
  {
  // thread-local variable, will accumulate the results for each thread
  double LogLik_local = 0.0;
  // Iterate through chromosomes
  #pragma omp for
  for(int c = 0; c < C; c++){
    // Get quantities for chromosome
    const std::vector<double*> & Geno_c = Geno_ptr[c];
    const std::vector<double*> & Freq_c = Freq_ptr[c];
    const double* RecIndex = RecIndex_ptr[c];
    const double* Dist = Dist_ptr[c];
    a_uint M_c = Geno_c.size();
    // Determine types of emission probability
    EmisProbType[c] = CheckEmisProb(Geno_c, LmVec[c], EmisProbMaxPermut);
    const std::vector<std::string> & Geno_type_c = EmisProbType[c];

    //////
    // Forward Step
    //////
    arma::field<arma::vec> Forward_c(M_c);
    arma::field<arma::vec> Viterbi_max_c(M_c);
    arma::field<arma::uvec> Viterbi_whichmax_c(M_c);
    // First marker
    if(Geno_type_c[0]=="missing"){
      Forward_c[0] = InitProb;
      Viterbi_max_c[0] = InitProb;
    }else{
      bool is_approx = (Geno_type_c[0]=="approx");
      arma::vec Forward_c1(InitProb);
      const arma::vec Geno_c_m1(Geno_c[0], LmVec[c][0], false, true);
      const arma::mat Freq_c_m1(Freq_c[0], K, LmVec[c][0], false, true);
      // Loop through states
      for(a_uint s = 0; s < S; s++){
        double EmisProb = 0.0;
        // Calculate emission probability
        if(is_approx){
          EmisProb = EmissionProbApprox(Geno_c_m1, Ancestry.row(s), Freq_c_m1);
        }else{
          EmisProb = EmissionProbExact(Geno_c_m1, Ancestry.row(s), Freq_c_m1);
        }
        Forward_c1[s] = EmisProb * InitProb[s];
      }
      double Lik = sum(Forward_c1);
      LogLik_local += log(Lik);
      Forward_c[0] = Forward_c1/Lik;
      Viterbi_max_c[0] = Forward_c[0];
    }
    // Other markers
    for(a_uint mc = 1; mc < M_c; mc++){
      if(Geno_type_c[mc]=="missing"){
        Forward_c[mc] = Forward_c[mc-1];
        Viterbi_max_c[mc] = Viterbi_max_c[mc-1];
      }else{
        bool is_approx = (Geno_type_c[mc]=="approx");
        int id = RecIndex[mc-1]-1;
        double d = Dist[mc-1];
        Forward_c[mc] = Forward_c[mc-1];
        arma::rowvec Forward_cm(&(Forward_c[mc][0]), Forward_c[mc].n_elem, false, true);
        arma::sp_mat TransProbRed_cm;
        const arma::vec Geno_c_m(Geno_c[mc], LmVec[c][mc], false, true);
        const arma::mat Freq_c_m(Freq_c[mc], K, LmVec[c][mc], false, true);
        // Get transition probability
        arma::cube TransProb_cm;
        if (MaxRec>-1){
          TransProbRed_cm = TransProbReduce(TransProb_field, d, SmoothParam);
          Forward_cm = Forward_cm * TransProbRed_cm;
        }else if(DistInt){
          Forward_cm = Forward_cm * TransProb_cube.slice(id);
        }else{
          arma::vec d_vec(1);
          d_vec(0) = d;
          TransProb_cm = TransProbCompute(Prop, P, d_vec, SmoothParam, NbThreads);
          Forward_cm = Forward_cm * TransProb_cm.slice(0);
        }
        const arma::vec & Viterbi_max_cm_1 = Viterbi_max_c[mc-1]; // reference
        arma::uvec Viterbi_cm_whichmax(S);
        arma::vec Viterbi_cm_max(S);
        // Loop through states
        for(a_uint s = 0; s < S; s++){
          double EmisProb = 0.0;
          if(is_approx){
            EmisProb = EmissionProbApprox(Geno_c_m, Ancestry.row(s), Freq_c_m);
          }else{
            EmisProb = EmissionProbExact(Geno_c_m, Ancestry.row(s), Freq_c_m);
          }
          Forward_cm[s] = EmisProb * Forward_cm[s];
          arma::vec Viterbi_cm_col(S);
          if (MaxRec>-1){
            Viterbi_cm_col = Viterbi_max_cm_1 % TransProbRed_cm.col(s);
            
          }else if(DistInt){
            Viterbi_cm_col = Viterbi_max_cm_1 % TransProb_cube.slice(id).col(s);
          }else{
            Viterbi_cm_col = Viterbi_max_cm_1 % TransProb_cm.slice(0).col(s);
          }
          Viterbi_cm_col *= EmisProb;
          Viterbi_cm_whichmax.at(s) = arma::index_max(Viterbi_cm_col);
          Viterbi_cm_max.at(s) = Viterbi_cm_col.max();
        }
        double Lik = sum(Forward_cm);
        LogLik_local += log(Lik);
        Forward_cm = Forward_cm/Lik;
        Viterbi_cm_max /= Viterbi_cm_max.max();
        Viterbi_max_c[mc] = Viterbi_cm_max;
        Viterbi_whichmax_c[mc-1] = Viterbi_cm_whichmax;
      }
    }
    //////
    // Backward Step
    //////
    arma::mat Posterior_c(M_c,S);
    std::vector<arma::uword> Viterbi_c(M_c);
    const arma::rowvec Forward_cm_1(&(Forward_c[M_c-1][0]), Forward_c[M_c-1].n_elem, false, true);
    Posterior_c.row(M_c-1) = Forward_cm_1;
    Viterbi_c[M_c-1] = arma::index_max(Viterbi_max_c[M_c-1]);
    for(int mc = M_c-2; mc >= 0; mc--){
      const arma::rowvec Forward_cm(&(Forward_c[mc][0]), Forward_c[mc].n_elem, false, true);
      int id = RecIndex[mc];
      double d = Dist[mc];
      const arma::rowvec & Posterior_cm1 = Posterior_c.row(mc+1);
      arma::mat Posterior_cm(1,S);
      // const arma::sp_mat & TransProbRed_cm = TransProbRed[mc];
      arma::sp_mat TransProbRed_cm;
      arma::cube TransProb_cm;
      if (MaxRec>-1){
        TransProbRed_cm = TransProbReduce(TransProb_field, d, SmoothParam);
        Posterior_cm = Forward_cm * TransProbRed_cm;
      }else if(DistInt){
        Posterior_cm = Forward_cm * TransProb_cube.slice(id-1);
      }else{
        arma::vec d_vec(1);
        d_vec(0) = d;
        TransProb_cm = TransProbCompute(Prop, P, d_vec, SmoothParam, NbThreads);
        Posterior_cm = Forward_cm * TransProb_cm.slice(0);
      }
      Posterior_cm = vectorise(Posterior_cm1/Posterior_cm);
      if (MaxRec>-1){
        Posterior_cm = TransProbRed_cm * Posterior_cm;
      }else if(DistInt){
        Posterior_cm = TransProb_cube.slice(id-1) * Posterior_cm;
      }else{
        Posterior_cm = TransProb_cm.slice(0) * Posterior_cm;
      }
      // if(MaxRec==-1){
      //   Posterior_cm = Forward_cm * TransProb_cube.slice(id-1);
      // }
      // else {
      //   TransProbRed_cm = TransProbReduce(TransProb_field, d, SmoothParam);
      //   Posterior_cm = Forward_cm * TransProbRed_cm;
      // }
      // Posterior_cm = vectorise(Posterior_cm1/Posterior_cm);
      // if(MaxRec==-1){
      //   Posterior_cm = TransProb_cube.slice(id-1) * Posterior_cm;
      // }
      // else {
      //   Posterior_cm = TransProbRed_cm * Posterior_cm;
      // }
      Posterior_cm = Posterior_cm % Forward_c[mc];
      double tete = accu(Posterior_cm);
      Posterior_cm = Posterior_cm/tete;
      for(a_uint i=0; i<S; i++) Posterior_c.at(mc,i) = Posterior_cm.at(i,0);
      const arma::uvec & Viterbi_whichmax_cm = Viterbi_whichmax_c[mc];
      Viterbi_c[mc] = Viterbi_whichmax_cm[Viterbi_c[mc+1]];
    }
    //////
    // Ancestry
    //////
    arma::mat Posterior_K_c(M_c,K);
    arma::mat Viterbi_K_c(M_c,K);
    for(a_uint mc = 0; mc < M_c; mc++){
      const arma::rowvec & Posterior_cm = Posterior_c.row(mc);
      Posterior_K_c.row(mc) = Posterior_cm * Ancestry_States_Prop * P;
      Viterbi_K_c.row(mc) = Ancestry_States_Prop.row(Viterbi_c[mc]) * P;
    }
    Posterior_K[c] = Posterior_K_c;
    Viterbi_K[c] = Viterbi_K_c;
  }
  #pragma omp critical
  LogLik += LogLik_local;
  }
  // Generate final output
  List res = List::create( Named("Posterior") = Rcpp::wrap( Rcpp::RcppArmadillo::FieldImporter< arma::mat >( Posterior_K ) ),
                           Named("Viterbi") = Rcpp::wrap( Rcpp::RcppArmadillo::FieldImporter< arma::mat >( Viterbi_K ) ),
                           Named("LogLik") = LogLik,
                           Named("EmisProbType") = Rcpp::wrap(EmisProbType)
  );
  List L_Posterior = res["Posterior"];
  List L_Viterbi = res["Viterbi"];
  List L_EmisProbType = res["EmisProbType"];
  // Add names
  for(int c = 0; c < C; c++){
    List Geno_c = Geno[c];
    CharacterVector Markers_c = Geno_c.names();
    NumericMatrix Posterior_K_c = L_Posterior[c];
    NumericMatrix Viterbi_K_c = L_Viterbi[c];
    CharacterVector EmisProbType_c = L_EmisProbType[c];
    Posterior_K_c.attr("dimnames") = List::create(Markers_c,GroupNames);
    Viterbi_K_c.attr("dimnames") = List::create(Markers_c,GroupNames);
    EmisProbType_c.attr("names") = Markers_c;
  }
  L_EmisProbType.attr("names") = Chromosomes;
  L_Viterbi.attr("names") = Chromosomes;
  L_Posterior.attr("names") = Chromosomes;
  // Return output
  return res;
}



