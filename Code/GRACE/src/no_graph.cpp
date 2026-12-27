// The GRACE model without a graph: the same likelihood, sum-to-zero parameterisation, global scale, error variance and covariates as grace_gibbs_cpp, but the
// local scales lambda_j = exp(psi_j) are independent half-Cauchy(0, 1) variables, as in the horseshoe. Steps 1, 1b, 3 and 3b are those of grace_gibbs_cpp; the steps
// that need the graph are replaced:
//   2   lambda_j | beta: inverse gamma with an auxiliary variable (Makalic and Schmidt 2016)
//   2b  lambda_j | y with the standardised coefficient v_j held fixed: one slice move per coefficient (interweaving)
//   3c  all psi_j + a and log zeta2 - 2 a: leaves beta unchanged, one slice move for a
// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
using namespace Rcpp;

static arma::mat chol_ridge(const arma::mat& A, int& n_ridge) {
  arma::mat R; if (arma::chol(R, A)) return R;
  double ridge = 1e-12 * arma::mean(A.diag());
  for (int k = 0; k < 10; ++k) { arma::mat B = A; B.diag() += ridge; if (arma::chol(R, B)) { ++n_ridge; return R; } ridge *= 10.0; }
  stop("Cholesky factorisation failed: the matrix is not positive definite.");
}

// One slice move for a scalar that is now x0: stepping out with at most `steps` steps of size `width`, then shrinking.
template <class F> static double slice_move(F g, double x0, double width, int steps) {
  const double ly = g(x0) + std::log(R::unif_rand());
  double lo = x0 - width * R::unif_rand(), hi = lo + width; int J = (int)std::floor(steps * R::unif_rand()), M = steps - 1 - J;
  while (J-- > 0 && g(lo) > ly) lo -= width;
  while (M-- > 0 && g(hi) > ly) hi += width;
  for (int k = 0; k < 1000; ++k) { const double x = lo + R::unif_rand() * (hi - lo); if (g(x) >= ly) return x; if (x < x0) lo = x; else hi = x; }
  return x0;
}

static inline double log1p_exp(double x) { return x > 35.0 ? x : std::log1p(std::exp(x)); }

// [[Rcpp::export]]
List no_graph_gibbs_cpp(const arma::mat& XtX, const arma::vec& Xty, double yty, int n, const arma::mat& ZtZ, const arma::mat& ZtX, const arma::vec& Zty, double c_gamma,
                        double a_c, double zeta0, double a_sigma, double b_sigma, List init, int n_iter, int burn, int thin) {
  const int p = XtX.n_rows, nq = ZtZ.n_rows, S = (n_iter - burn) / thin;
  const double b_c = a_c / (1.0 + p * a_c), iz = 1.0 / (zeta0 * zeta0);
  arma::mat Ui(p, p); Ui.fill(-b_c); Ui.diag() += 1.0;
  const arma::mat XtXu = arma::symmatu(Ui * XtX * Ui), ZtXu = ZtX * Ui; const arma::vec Xtyu = Ui * Xty;
  arma::vec psi = as<arma::vec>(init["psi"]), beta = as<arma::vec>(init["beta"]), gamma = as<arma::vec>(init["gamma"]), eta(p, arma::fill::zeros), u2(p);
  double s2 = as<double>(init["sigma2"]), z2 = as<double>(init["zeta2"]), nu = as<double>(init["nu"]);
  arma::mat B(S, p), KP(S, p), GM(S, nq), par(S, 4); int n_ridge = 0, it = 0;

  for (int t = 1; t <= n_iter; ++t) {
    if (t % 200 == 0) checkUserInterrupt();
    // ---- 1. beta | rest, drawn as eta = U beta
    { arma::vec sd = std::sqrt(s2 * z2) * arma::exp(psi); arma::mat P = XtXu;
      for (int k = 0; k < p; ++k) for (int j = 0; j < p; ++j) P(j, k) *= sd[j] * sd[k] / s2;
      P.diag() += 1.0; arma::mat R = chol_ridge(P, n_ridge); arma::vec b = Xtyu; if (nq > 0) b -= ZtXu.t() * gamma;
      arma::vec v = arma::solve(arma::trimatl(R.t()), b % sd / s2, arma::solve_opts::fast);
      for (int j = 0; j < p; ++j) v[j] += R::norm_rand();
      eta = sd % arma::solve(arma::trimatu(R), v, arma::solve_opts::fast); u2 = arma::square(eta); }
    // ---- 1b. gamma | rest
    if (nq > 0) { arma::mat A = ZtZ; A.diag() += 1.0 / (c_gamma * c_gamma); arma::mat Rg = chol_ridge(A, n_ridge);
      arma::vec vg = arma::solve(arma::trimatl(Rg.t()), Zty - ZtXu * eta, arma::solve_opts::fast);
      for (int j = 0; j < nq; ++j) vg[j] += std::sqrt(s2) * R::norm_rand();
      gamma = arma::solve(arma::trimatu(Rg), vg, arma::solve_opts::fast); }
    // ---- 2. lambda_j | beta_j: 1/aux ~ Exp(1 + 1/lambda2), then 1/lambda2 ~ Exp(aux^-1 + eta2 / (2 sigma2 zeta2))
    for (int j = 0; j < p; ++j) {
      const double inv_aux = R::exp_rand() / (1.0 + std::exp(-2.0 * psi[j]));
      psi[j] = -0.5 * std::log(R::exp_rand() / (inv_aux + 0.5 * u2[j] / (s2 * z2)));
    }
    // ---- 2b. lambda_j | y, with v_j fixed
    arma::vec bv = Xtyu; if (nq > 0) bv -= ZtXu.t() * gamma;
    arma::vec r = XtXu * eta - bv;                       // gradient of the quadratic form
    for (int j = 0; j < p; ++j) {
      const double e0 = eta[j], q = XtXu(j, j), rj = r[j], p0 = psi[j];
      auto g = [&](double x) { const double d = e0 * std::expm1(x - p0); const double l = -(0.5 * q * d * d + rj * d) / s2 + x - log1p_exp(2.0 * x); return std::isfinite(l) ? l : -1e300; };
      const double x = slice_move(g, p0, 2.0, 10); const double d = e0 * std::expm1(x - p0);
      if (d != 0.0) { r += d * XtXu.col(j); eta[j] = e0 + d; } psi[j] = x;
    }
    u2 = arma::square(eta);
    // ---- 3. sigma2, zeta2, nu
    double Qb = 0.0; for (int j = 0; j < p; ++j) Qb += u2[j] * std::exp(-2.0 * psi[j]);
    double rss = yty - 2.0 * arma::dot(eta, Xtyu) + arma::dot(eta, XtXu * eta), gg = 0.0;
    if (nq > 0) { rss += -2.0 * arma::dot(gamma, Zty) + 2.0 * arma::dot(gamma, ZtXu * eta) + arma::dot(gamma, ZtZ * gamma); gg = arma::dot(gamma, gamma) / (c_gamma * c_gamma); }
    rss = std::max(rss, 0.0);
    s2 = (b_sigma + 0.5 * (rss + Qb / z2 + gg)) / R::rgamma(a_sigma + 0.5 * (n + p + nq), 1.0);
    z2 = (1.0 / nu + 0.5 * Qb / s2) / R::rgamma(0.5 * (p + 1), 1.0);
    // ---- 3b. zeta2 | y with v fixed, nu integrated out
    { const double qa = arma::dot(eta, XtXu * eta), qb = arma::dot(eta, bv), t1 = std::log(z2);
      auto g = [&](double x) { const double m = std::exp(0.5 * (x - t1)); const double l = -0.5 * (m * m * qa - 2.0 * m * qb) / s2 + 0.5 * x - std::log1p(std::exp(x) * iz); return std::isfinite(l) ? l : -1e300; };
      const double x = slice_move(g, t1, 2.0, 20); eta *= std::exp(0.5 * (x - t1)); u2 = arma::square(eta); z2 = std::exp(x); }
    // ---- 3c. psi + a, log zeta2 - 2 a: beta stays as it is
    { const double t1 = std::log(z2);
      auto g = [&](double a) { double l = p * a; for (int j = 0; j < p; ++j) l -= log1p_exp(2.0 * (psi[j] + a)); const double x = t1 - 2.0 * a; l += 0.5 * x - std::log1p(std::exp(x) * iz); return std::isfinite(l) ? l : -1e300; };
      const double a = slice_move(g, 0.0, 0.5, 20); psi += a; z2 = std::exp(t1 - 2.0 * a); }
    nu = (1.0 / z2 + iz) / R::rgamma(1.0, 1.0);
    beta = eta - b_c * arma::accu(eta);
    // ---- store
    if (t > burn && (t - burn) % thin == 0 && it < S) {
      for (int j = 0; j < p; ++j) KP(it, j) = 1.0 / (1.0 + n * z2 * std::exp(2.0 * psi[j]));
      B.row(it) = beta.t(); if (nq > 0) GM.row(it) = gamma.t();
      par(it, 0) = s2; par(it, 1) = z2; par(it, 2) = nu; par(it, 3) = arma::stddev(psi); ++it;
    }
  }
  return List::create(_["beta"] = B, _["kappa"] = KP, _["gamma"] = GM, _["par"] = par, _["n_ridge"] = n_ridge,
    _["state"] = List::create(_["psi"] = psi, _["beta"] = beta, _["gamma"] = gamma, _["sigma2"] = s2, _["zeta2"] = z2, _["nu"] = nu));
}
