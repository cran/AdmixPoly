#include "AdmixUtils.h"
#ifdef _OPENMP
#include <omp.h>
#endif
using namespace Rcpp;


 //' Function to format the haplotype genotyping list
 //'
 //' @param VariantInfo
 //' DataFrame with five required columns: CHROM, POS, REF, ALT and PS, and
 //' with "number of variants" rows
 //' @param AlleleGeno
 //' CharacterMatrix of dimension "number of variants x number of individuals"
 //' with allele genotyping
 //' @param AlleleDepth
 //' CharacterMatrix of dimension "number of variants x number of individuals"
 //' with allele depths
 //' @param NbThreads
 //' Number of threads to be used (positive integer) with a default value of 0
 //' setting automatically all threads available
 //' @return Genotyping list
// [[Rcpp::export(.FormatHaplotype)]]
List FormatHaplotype(const DataFrame& HPA, const DataFrame& MarkerInfo,
                     const std::vector<std::string>& PS_unique, int NbThreads = 0,
                     bool Verbose = true) {
  // Print progress
  if(Verbose) Rcout << "Formatting phase sets: initializing\r";
  // Initial quantities
  std::vector<std::string> PS = as<std::vector<std::string>>(MarkerInfo["PS"]);
  CharacterVector Haplotype = MarkerInfo["HAPLOTYPE"];
  CharacterVector ColNames = HPA.names();
  size_t M = PS_unique.size();
  int N = HPA.length()-6;
  // The number of thread is set to the number of core available by default.
  // Limit the max number of threads to the number of core available if a higher number is asked.
#ifdef _OPENMP
  int NbThreadsMax = omp_get_num_procs();
  if(NbThreads > NbThreadsMax || NbThreads == 0) NbThreads = NbThreadsMax;
  if(NbThreads < 0) NbThreads = 1;
#endif
  // Get individual names
  CharacterVector IndNames(N);
  for (int i = 0; i < N; ++i) IndNames[i] = ColNames[i+6];
  // Get individual genotyping
  std::vector<std::vector<std::string>> RawGeno(N);
  for (int i = 0; i < N; ++i) RawGeno[i] = as<std::vector<std::string>>(HPA[i+6]);
  // Create Geno list
  arma::field<arma::mat> Geno_init(M);
  // Create list of PS indices
  std::vector<std::vector<int>> PS_pos_list(M);
  // Print progress
  if(Verbose){
    Rcout << "Formatting phase sets:             \r";
    Rcout << "Formatting phase sets: processing\r";
  }
  // beginning of multi-thread section.
#ifdef _OPENMP
#pragma omp parallel num_threads(NbThreads) 
#endif
{
  // Loop through phase sets
#ifdef _OPENMP
#pragma omp for
#endif
  for (size_t m = 0; m < M; ++m) {
    // Find what elements correspond to PS
    std::vector<int> PS_pos = FindPositions(PS,PS_unique[m]);
    // PS_pos_list[m] = PS_pos;
    // Number of haplotype in PS
    size_t H = PS_pos.size();
    // Initiate genotyping matrix at marker
    arma::mat Geno_m(N, H, arma::fill::zeros);
    // Loop through individuals
    for(int i = 0; i < N; i++){
      std::vector<std::string>& RawGeno_i = RawGeno[i];
      double DP = 1.0; 
      double AD = 0.0;
      // Loop through haplotypes
      for (size_t h = 0; h < H; h++) {
        // Split datapoint
        std::vector<std::string> Geno_ih = StringSplit(RawGeno_i[PS_pos[h]], ":");
        // Test if missing
        if(Geno_ih[1]=="."){
          Geno_m.at(i,h) = arma::datum::nan;
        }else{
          // Get DP for first haplotype
          if(h==0){
            DP = std::stod(Geno_ih[1]);
            if (DP <= 0.0) DP = 1.0;
            // std::string DP_str = Geno_ih[1];
            // DP = std::stod(DP_str);
          }
          // Get AD
          std::string AD_str = Geno_ih[2];
          // Test if different than 0
          if(AD_str!="0"){
            AD = std::stod(AD_str);
            // Fill with ratios
            Geno_m.at(i,h) = AD/DP;
          }else{
            Geno_m.at(i,h) = 0.0;
          }
        }
      }
    }
    // Fill field
    Geno_init[m] = Geno_m;
#ifdef _OPENMP
#pragma omp critical(ps_pos_update)
#endif
{
    PS_pos_list[m] = std::move(PS_pos);
}
  }
}
  // Print progress
  if(Verbose) Rcout << "Formatting phase sets: setting attributes\r";
  // Format as Rcpp list
  List Geno(M);
  Geno.attr("names") = PS_unique;
  // Loop through markers
  for (size_t m = 0; m < M; ++m) {
    // Get matrix and indices for marker
    NumericMatrix Geno_m = wrap(Geno_init[m]);
    const std::vector<int>& PS_pos = PS_pos_list[m];
    // Generate haplotype names
    int H = Geno_m.ncol();
    CharacterVector Hap_name(H);
    for (int h = 0; h < H; h++) {
      Hap_name[h] = Haplotype[PS_pos[h]];
    }
    // Set row and column names
    Geno_m.attr("dimnames") = List::create(IndNames, Hap_name);
    // Fill list
    Geno[m] = Geno_m;
  }
  // Print progress
  if(Verbose){
    Rcout << "Formatting phase sets:                    \r";
    Rcout << "Formatting phase sets: DONE\n";
  }
  // Return genotyping list
  return Geno;
}

 
 //' Function to format the variant genotyping list
 //'
 //' @param VariantInfo
 //' DataFrame with five required columns: CHROM, POS, REF, ALT and PS, and
 //' with "number of variants" rows
 //' @param AlleleGeno
 //' CharacterMatrix of dimension "number of variants x number of individuals"
 //' with allele genotyping
 //' @param AlleleDepth
 //' CharacterMatrix of dimension "number of variants x number of individuals"
 //' with allele depths
 //' @param NbThreads
 //' Number of threads to be used (positive integer) with a default value of 0
 //' setting automatically all threads available
 //' @return Genotyping list
// [[Rcpp::export(.FormatVariant)]]
List FormatVariant(const DataFrame& VCF,
                   const DataFrame& MarkerInfo,
                   const Nullable<CharacterVector> AlleleDepthField,
                   const Nullable<CharacterVector> AlleleDepthType,
                   int NbThreads = 0, bool Verbose = true) {
  // Print progress
  if(Verbose) Rcout << "Formatting variants: initializing\r";
  // Initial quantities
  CharacterVector Marker = MarkerInfo["MARKER"];
  std::vector<std::string> Ref = as<std::vector<std::string>>(MarkerInfo["REF"]);
  std::vector<std::string> Alt = as<std::vector<std::string>>(MarkerInfo["ALT"]);
  std::vector<std::string> Format = as<std::vector<std::string>>(MarkerInfo["FORMAT"]);
  CharacterVector ColNames = VCF.names();
  int M = Marker.length();
  int N = VCF.length()-9;
  // The number of thread is set to the number of core available by default.
  // Limit the max number of threads to the number of core available if a higher number is asked.
#ifdef _OPENMP
  int NbThreadsMax = omp_get_num_procs();
  if(NbThreads > NbThreadsMax || NbThreads == 0) NbThreads = NbThreadsMax;
  if(NbThreads < 0) NbThreads = 1;
#endif
  // Get individual names
  CharacterVector IndNames(N);
  for (int i = 0; i < N; ++i) IndNames[i] = ColNames[i+9];
  // Get individual genotyping
  std::vector<std::vector<std::string>> RawGeno(N);
  for (int i = 0; i < N; ++i) RawGeno[i] = as<std::vector<std::string>>(VCF[i+9]);
  // Split format field and determine GT and AD
  std::vector<std::string> Format_split = StringSplit(Format[0], ":");
  int GT_id = 0;
  int AD_id = 0;
  bool has_ad_field = AlleleDepthField.isNotNull();
  for (size_t f = 0; f < Format_split.size(); ++f) {
    if(Format_split[f]=="GT") GT_id = f;
    if(has_ad_field){
      CharacterVector AlleleDepthField2(AlleleDepthField);
      if(Format_split[f]==as<std::string>(AlleleDepthField2[0])) AD_id = f;
    }
  }
  // Set allele depth type
  std::string ad_type_str = "";
  if(AlleleDepthType.isNotNull()){
    Rcpp::CharacterVector AlleleDepthType2(AlleleDepthType);
    ad_type_str = Rcpp::as<std::string>(AlleleDepthType2[0]);
  }
  // Create list of alleles
  std::vector<std::vector<std::string>> Alleles_list(M);
  // Create Geno field
  arma::field<arma::mat> Geno_init(M);
  // Print progress
  if(Verbose) {
    Rcout << "Formatting variants:             \r";
    Rcout << "Formatting variants: processing\r";
  }
  // beginning of multi-thread section.
  int error_occurred = 0;
  
#ifdef _OPENMP
#pragma omp parallel num_threads(NbThreads)
#endif
{
  // Loop through variants
#ifdef _OPENMP
#pragma omp for
#endif
  for (int m = 0; m < M; ++m) {
    int local_err;
#ifdef _OPENMP
#pragma omp atomic read
#endif
    local_err = error_occurred;
    if(local_err) continue;

    // Get reference and alternative alleles
    std::vector<std::string> Alleles{Ref[m]};
    std::vector<std::string> Alt_split = StringSplit(Alt[m], ",");
    for (size_t a = 0; a < Alt_split.size(); ++a) Alleles.push_back(Alt_split[a]);
    Alleles_list[m] = Alleles;
    // Number of alleles
    size_t A = Alleles.size();
    // Initiate genotyping matrix at marker
    arma::mat Geno_m(N, A, arma::fill::zeros);
    // Loop through individuals
    for(int i = 0; i < N; ++i){
#ifdef _OPENMP
#pragma omp atomic read
#endif
      local_err = error_occurred;
      if(local_err) continue;

      std::vector<std::string>& RawGeno_i = RawGeno[i];
      // Split datapoint
      std::vector<std::string> Geno_im = StringSplit(RawGeno_i[m], ":");
       // Split genotype according to both separators
      std::vector<std::string> Geno_im_GT_init = StringSplit(Geno_im[GT_id], "/");
      std::vector<std::string> Geno_im_GT;
      if(Geno_im_GT_init.size()>1){
        Geno_im_GT = Geno_im_GT_init;
      }else{
        Geno_im_GT = StringSplit(Geno_im_GT_init[0], "|");
      }
      // Test if missing value
      if(Geno_im_GT[0]=="."){
        // Fill with missing values
        for (size_t a = 0; a < A; a++) Geno_m.at(i,a) = arma::datum::nan;
      }else{
        // Test if depths should be used
        if(has_ad_field){
          // Split allele depths
          std::vector<std::string> Geno_im_AD = StringSplit(Geno_im[AD_id], ",");
          int DP=0.0;
          // Test allele depth type
          if(ad_type_str=="alleles"){
            // Test if AD matches the number of alleles
            if(Geno_im_AD.size()!=A) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
              error_occurred = 1;
              continue;
            }
            // Increment depth
            for (size_t a = 0; a < A; ++a){
              double AD = std::stod(Geno_im_AD[a]);
              Geno_m.at(i, a) += AD;
              DP += AD;
            }
          }else if(ad_type_str=="haplotypes"){
            // Test if AD matches the number of GT copies
            if(Geno_im_AD.size()!=Geno_im_GT.size()) {
              // throw std::invalid_argument("Number of allele depths does not match the number of GT copies");
#ifdef _OPENMP
#pragma omp atomic write
#endif
              error_occurred = 1;
              continue;
            }
            // Increment depth
            for (size_t c = 0; c < Geno_im_GT.size(); ++c){
              int gt_idx = std::stoi(Geno_im_GT[c]);
              double AD = std::stod(Geno_im_AD[c]);
              Geno_m.at(i, gt_idx) += AD;
              DP += AD;
            }
          }
          // Standardize
          // for (size_t a = 0; a < A; ++a) Geno_m(i,a) /= DP;
          if (DP > 0.0) {
            for (size_t a = 0; a < A; ++a) Geno_m.at(i, a) /= DP;
          } else {
            for (size_t a = 0; a < A; ++a) Geno_m.at(i, a) = 0.0;
          }
        }else{
          // Increment dosage
          for (size_t c = 0; c < Geno_im_GT.size(); ++c){
            int gt_idx = std::stoi(Geno_im_GT[c]);
            Geno_m.at(i, gt_idx) += 1.0;
          }
        }
      }
    }
    // Fill field
    Geno_init[m] = Geno_m;
#ifdef _OPENMP
#pragma omp critical(alleles_list_update)
#endif
{
    Alleles_list[m] = std::move(Alleles);
}
  }
}
  if(error_occurred) throw std::invalid_argument("AlleleDepthType was misspecified or depth dimensions mismatch variant alleles.");
  // Print progress
  if(Verbose) Rcout << "Formatting variants: setting attributes\r";
  // Format as Rcpp list
  List Geno(M);
  Geno.attr("names") = Marker;
  // Loop through markers
  for (int m = 0; m < M; ++m) {
    // Get matrix and alleles for marker
    NumericMatrix Geno_m = wrap(Geno_init[m]);
    const std::vector<std::string>& Alleles = Alleles_list[m];
    // Generate allele names
    int A = Geno_m.ncol();
    CharacterVector AlleleNames(A);
    for (int a = 0; a < A; ++a) {
      if(Alleles[a]=="*"){
        AlleleNames[a] = "deletion";
      }else{
        AlleleNames[a] = Alleles[a];
      }
    }
    // Set row and column names
    Geno_m.attr("dimnames") = Rcpp::List::create(IndNames, AlleleNames);
    // Fill list
    Geno[m] = Geno_m;
  }
  if(Verbose){
    Rcout << "Formatting variants:                   \r";
    Rcout << "Formatting variants: DONE\n";
  }
  // Return genotyping list
  return Geno;
}

 //' Function to filter the genotyping list
 //'
 //' @param Geno
 //' List of genotying matrices of size "number of markers",
 //' with each matrix of dimension "number of individuals" x "number of alleles"
 //' whose elements consists of discrete or continuous dosages
 //' @param MaxMarkerMissing
 //' Maximum proportion of missing values for marker above which the marker is
 //' discarded
 //' @param MaxIndMissing
 //' Maximum proportion of missing values for individual above which the
 //' individual is discarded (applied after marker filtering)
 //' @param NbThreads
 //' Number of threads to be used (positive integer) with a default value of 0
 //' setting automatically all threads available
 //' @return Filtered genotyping list
// [[Rcpp::export(.FilterMissing)]]
List FilterMissing(const List& Geno, double MaxMarkerMissing,
                   double MaxIndMissing, int NbThreads = 0,
                   bool Verbose = true){
  // Print progress
  if(Verbose) Rcout << "Filtering for missing values: initializing\r";
  // Initial quantities
  int M = Geno.length();
  NumericMatrix Geno_1 = Geno[0];
  int N = Geno_1.nrow();
  arma::vec IndMissingCount(N,arma::fill::zeros);
  arma::uvec MarkerSelected(M,arma::fill::zeros);
  CharacterVector MarkerNames = Geno.attr("names");
  CharacterVector IndNames = rownames(Geno_1);
  arma::field<arma::mat> Geno_inter(M);
  std::vector<arma::uvec> PresentAlleles_list(M);
  arma::uvec MarkerFinal(M,arma::fill::zeros);
  // The number of thread is set to the number of core available by default.
  // Limit the max number of threads to the number of core available if a higher number is asked.
#ifdef _OPENMP
  int NbThreadsMax = omp_get_num_procs();
  if(NbThreads > NbThreadsMax || NbThreads == 0) NbThreads = NbThreadsMax;
  if(NbThreads < 0) NbThreads = 1;
#endif
  // Define vectors storing the memory address of matrices inside Geno
  std::vector<double*> GenoPtr(M);
  std::vector<int> LmVec(M);
  int Lm;
  for(int m=0; m < M; ++m){
    GenoPtr[m] = getNumMatrixAddr(Geno, m, &Lm);
    LmVec[m] = Lm;
  }
  // Print progress
  if(Verbose) Rcout << "Filtering for missing values: missing stats\r";
  // beginning of multi-thread section.
#ifdef _OPENMP
  #pragma omp parallel num_threads(NbThreads)
#endif
{
  // thread-local variable, will accumulate the results for each thread
  arma::vec IndMissingCount_local(N, arma::fill::zeros);
  // Loop through markers to calculate missing statistics
#ifdef _OPENMP
#pragma omp for
#endif
  for (int m = 0; m < M; ++m) {
    // Get number of alleles
    int Lm = LmVec[m];
    // Get genotyping matrix at marker
    // arma::mat advanced constructor allows to use the address of the matrix
    arma::mat Geno_m(GenoPtr[m], N, Lm, false, false);
    // Initialize IndMissing at marker
    arma::vec IndMissingCount_m(N,arma::fill::zeros);
    // Missing value count
    int NA_count = 0;
    // Loop through individuals
    for (int i = 0; i < N; i++) {
      // Increment if missing
      if(Geno_m.row(i).has_nan()){
        NA_count++;
        IndMissingCount_m[i] = 1;
      }
    }
    // Test MarkerSelected
    if(static_cast<double>(NA_count)/static_cast<double>(N)<=MaxMarkerMissing){
#ifdef _OPENMP
#pragma omp atomic write
#endif
      MarkerSelected[m] = 1;
      IndMissingCount_local += IndMissingCount_m;
    }
  }
  // Sum the thread-local results in the global result within the critical section (one thread at a time).
#ifdef _OPENMP
#pragma omp critical
#endif
{
  IndMissingCount += IndMissingCount_local;
}
}
  // Get indices of marker to conserve
  arma::uvec MarkerToConserve = arma::find(MarkerSelected==1);
  int M_new = MarkerToConserve.n_elem;
  // Get indices of individual to conserve
  arma::uvec IndToConserve = arma::find((IndMissingCount/static_cast<double>(M))<=MaxIndMissing);
  int N_new = IndToConserve.n_elem;
  // Loop through individuals to identify individuals to delete
  CharacterVector IndNames_new(N_new);
  for (int i = 0; i < N_new; ++i) IndNames_new[i] = IndNames[IndToConserve[i]];
  // Print progress
  if(Verbose) Rcout << "Filtering for missing values: updating Geno\r";
  // beginning of multi-thread section.
#ifdef _OPENMP
#pragma omp parallel num_threads(NbThreads)
#endif
{
  // Loop through markers to build filtered genotyping list
#ifdef _OPENMP
#pragma omp for
#endif
  for (int m = 0; m < M_new; ++m) {
    // Get marker to conserve
    int m_new = MarkerToConserve[m];
    // Get number of alleles
    int Lm = LmVec[m_new];
    // Get genotyping matrix at marker
    // arma::mat advanced constructor allows to use the address of the matrix
    arma::mat Geno_m(GenoPtr[m_new], N, Lm, false, false);
    // Subset rows to conserve
    arma::mat Geno_m_sub = Geno_m.rows(IndToConserve);
    // Sum over individuals
    arma::rowvec Geno_m_sum = arma::sum(Geno_m_sub.rows(arma::find_finite(Geno_m_sub.col(0))),0);
    // Identify alleles present in at least one individual
    arma::uvec PresentAlleles = arma::find(Geno_m_sum > 0.0);
    // Test if marker has at least two observed alleles
    int Lm_new = PresentAlleles.n_elem;
    if(Lm_new>1){
      arma::mat Geno_m_new = Geno_m_sub.cols(PresentAlleles);
      // arma::mat Geno_m_new(N_new,Lm_new);
      // for(int l = 0; l < Lm_new; l++){
      //   Geno_m_new.col(l) = Geno_m_sub.col(PresentAlleles[l]);
      // }
#ifdef _OPENMP
#pragma omp critical(geno_inter_update)
#endif
{      
      // Fill Geno field and present alleles
      MarkerFinal[m_new] = 1;
      PresentAlleles_list[m_new] = std::move(PresentAlleles);
      Geno_inter[m_new] = std::move(Geno_m_new);
}
    }
  }
}
  // Print progress
  if(Verbose) Rcout << "Filtering for missing values: setting attributes\r";
  // Format output
  arma::uvec MarkerFinalID = arma::find(MarkerFinal==1);
  int M_final = MarkerFinalID.n_elem;
  List Geno_filt(M_final);
  CharacterVector MarkerNames_filt(M_final);
  for (int m = 0; m < M_final; ++m) {
    // Get marker to conserve
    int m_new = MarkerFinalID[m];
    // Get matrix and alleles for marker
    NumericMatrix Geno_m = wrap(Geno_inter[m_new]);
    const arma::uvec& PresentAlleles = PresentAlleles_list[m_new];
    // Get initial matrix to define allele names
    NumericMatrix Geno_init_m = Geno[m_new];
    CharacterVector AlleleNames = colnames(Geno_init_m);
    int Lm = PresentAlleles.n_elem;
    CharacterVector AlleleNames_new(Lm);
    for(int l = 0; l < Lm; l++) AlleleNames_new[l] = AlleleNames[PresentAlleles[l]];
    // row and column names
    Geno_m.attr("dimnames") = Rcpp::List::create(IndNames_new, AlleleNames_new);
    // Fill Geno and marker names
    MarkerNames_filt[m] = MarkerNames[m_new];
    Geno_filt[m] = Geno_m;
  }
  Geno_filt.attr("names") = MarkerNames_filt;
  // Return genotyping list
  return Geno_filt;
}


