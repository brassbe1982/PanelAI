// ---------------------------------------------------------------------------
// Model B: OpenMP information for the thread count of the compiled
// likelihood (R/mcop_cpp.R, .mcop_threads()).
// ---------------------------------------------------------------------------
#include <Rcpp.h>
#ifdef _OPENMP
#include <omp.h>
#endif

// [[Rcpp::export(.mcop_omp_info)]]
Rcpp::List mcop_omp_info() {
#ifdef _OPENMP
  return Rcpp::List::create(Rcpp::_["openmp"] = true,
                            Rcpp::_["procs"] = omp_get_num_procs(),
                            Rcpp::_["thread_limit"] = omp_get_thread_limit());
#else
  return Rcpp::List::create(Rcpp::_["openmp"] = false, Rcpp::_["procs"] = 1,
                            Rcpp::_["thread_limit"] = 1);
#endif
}
