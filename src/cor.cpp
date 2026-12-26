// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include <cmath>
#include <vector>

// Pearson correlations of data without missing values, without dimnames. stats::cor(use =
// "pairwise.complete.obs") forms the mean and the sum of squares of a column again for each pair;
// here they are formed once. The arithmetic is otherwise the same (long double, same order), so
// the two agree to the last digit where the compiler keeps this order. The last digit matters for
// the bootstrap: it can decide in which local optimum the rotation of a replicate ends.
// A constant column gives NaN. The test compares the values, because rounding of the mean can
// make the sum of squares of a constant column larger than 0.
// [[Rcpp::export(.cor_complete, rng = false)]]
Rcpp::NumericMatrix cor_complete(const Rcpp::NumericMatrix& x) {
  const R_xlen_t n = x.nrow();
  const int p = x.ncol();
  std::vector<long double> dev(static_cast<std::size_t>(n) * p);
  std::vector<long double> sd(p);
  for (int j = 0; j < p; ++j) {
    const double* col = x.begin() + n * j;
    long double* d = dev.data() + n * j;
    long double mean = 0.0L;
    for (R_xlen_t i = 0; i < n; ++i) mean += col[i];
    mean /= n;
    long double ss = 0.0L;
    bool constant = true;
    for (R_xlen_t i = 0; i < n; ++i) {
      d[i] = col[i] - mean;
      ss += d[i] * d[i];
      constant = constant && col[i] == col[0];
    }
    sd[j] = constant ? R_NaN : std::sqrt(ss / (n - 1));
  }

  Rcpp::NumericMatrix R(p, p);
  for (int j = 0; j < p; ++j) {
    const long double* dj = dev.data() + n * j;
    for (int k = 0; k < j; ++k) {
      const long double* dk = dev.data() + n * k;
      long double r = 0.0L;
      for (R_xlen_t i = 0; i < n; ++i) r += dk[i] * dj[i];
      r = (r / (n - 1)) / (sd[k] * sd[j]);
      // rounding can give a value just outside [-1, 1]; NaN stays NaN
      if (r > 1.0L) r = 1.0L;
      if (r < -1.0L) r = -1.0L;
      R(k, j) = R(j, k) = static_cast<double>(r);
    }
    R(j, j) = 1.0;
  }
  return R;
}
