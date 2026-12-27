// Regression calibration of counts with overdispersion and a detection limit:
//   z_ij ~ N(mu_j, s_j^2), pi_ij = exp(z_ij); C_ij | pi ~ Beta-binomial(N_i, theta pi, theta (1 - pi)) (one coordinate of a Dirichlet-multinomial);
//   counts below L are recorded as 0.
// Gauss-Hermite quadrature on each (i, j). Returns E[z | C], E[z^2 | C] and the log-likelihood of every taxon.
// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
using namespace Rcpp;

static inline double lbb(double c, double N, double a, double b) {
  return R::lgammafn(c + a) + R::lgammafn(N - c + b) - R::lgammafn(N + a + b) - R::lgammafn(a) - R::lgammafn(b) + R::lgammafn(a + b) + R::lchoose(N, c);
}

// [[Rcpp::export]]
Rcpp::List dm_estep_cpp(const arma::mat& C, const arma::vec& N, const arma::vec& mu, const arma::vec& s, double theta, int L, const arma::vec& x, const arma::vec& lw) {
  const int n = C.n_rows, p = C.n_cols, K = x.n_elem;
  arma::mat E1(n, p), E2(n, p); arma::vec ll(p, arma::fill::zeros); std::vector<double> z(K), l(K);
  for (int j = 0; j < p; ++j) {
    for (int k = 0; k < K; ++k) z[k] = std::min(mu[j] + s[j] * x[k], -1e-6);
    for (int i = 0; i < n; ++i) {
      double m = R_NegInf;
      for (int k = 0; k < K; ++k) {
        const double pi = std::exp(z[k]), a = theta * pi, b = theta * (1 - pi); double v;
        if (C(i, j) > 0) v = lbb(C(i, j), N[i], a, b);
        else {                                               // a recorded zero: any count from 0 to L - 1
          double M = R_NegInf, acc = 0; double t[64]; const int T = std::min(L, 64);
          for (int c = 0; c < T; ++c) { t[c] = lbb(c, N[i], a, b); if (t[c] > M) M = t[c]; }
          for (int c = 0; c < T; ++c) acc += std::exp(t[c] - M);
          v = M + std::log(acc);
        }
        l[k] = v + lw[k]; if (l[k] > m) m = l[k];
      }
      double w = 0, a1 = 0, a2 = 0;
      for (int k = 0; k < K; ++k) { const double q = std::exp(l[k] - m); w += q; a1 += q * z[k]; a2 += q * z[k] * z[k]; }
      E1(i, j) = a1 / w; E2(i, j) = a2 / w; ll[j] += m + std::log(w);
    }
    Rcpp::checkUserInterrupt();
  }
  return Rcpp::List::create(_["E1"] = E1, _["E2"] = E2, _["ll"] = ll);
}
