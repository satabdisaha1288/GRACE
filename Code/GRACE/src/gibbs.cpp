// GRACE Gibbs sampler.
// Follows Section 2 of the paper and Sections 3-4 of its supplement:
//   beta | psi, zeta2, sigma2 ~ N(0, sigma2 zeta2 U^{-1} Lambda U^{-T}),  U = I + a_c 11'
//   psi  ~ intrinsic CAR on L(W) with 1'psi = 0 and the pseudo-determinant kept
//   omega_e ~ SBeta2(alpha_e, q_e, kappa_e), Metropolis-Hastings with (1 + delta r)^{1/2}
// The edge weights are updated one at a time (edge_blocks = 0), or in random groups (edge_blocks > 0): the same proposals, accepted or refused for a
// whole group with the square root of the ratio of the pseudo-determinants. Both leave the same posterior distribution unchanged; groups are faster for many edges.
// interweave = 1 adds two moves per iteration that keep the standardised coefficients v = U beta / (sqrt(sigma2 zeta2) exp(psi)) fixed instead of beta: an elliptical
// slice move for psi and a slice move for zeta2 (ancillarity-sufficiency interweaving, Yu and Meng 2011). Again the same posterior; much better mixing for weak signals.
// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include <algorithm>
using namespace Rcpp;

static const double W_FLOOR = 1e-10;   // numerical floor for an edge weight

// Upper Cholesky factor; adds a small ridge only if the plain factorisation fails.
static arma::mat chol_safe(const arma::mat& A, int& n_ridge) {
  arma::mat R;
  if (arma::chol(R, A)) return R;
  double ridge = 1e-12 * arma::mean(A.diag());
  for (int k = 0; k < 10; ++k) {
    arma::mat B = A;
    B.diag() += ridge;
    if (arma::chol(R, B)) { ++n_ridge; return R; }
    ridge *= 10.0;
  }
  stop("Cholesky factorisation failed: the matrix is not positive definite.");
}

// log-likelihood part of the psi target: -sum u2_j exp(-2 psi_j) / (2 s)
static double loglik_psi(const arma::vec& psi, const arma::vec& u2, double s) {
  double acc = 0.0;
  for (arma::uword j = 0; j < psi.n_elem; ++j) acc += u2[j] * std::exp(-2.0 * psi[j]);
  return -0.5 * acc / s;
}

// Log determinant of the leading n x n block of a symmetric positive definite matrix, by a Cholesky factorisation. Only the lower triangle of A is read;
// W is work space. Returns false if a pivot is not positive. Written out so that its speed does not depend on the BLAS library of the computer.
static bool logdet_chol(const arma::mat& A, int n, arma::mat& W, double& ld) {
  const int NB = 48;
  for (int j = 0; j < n; ++j) std::copy(A.colptr(j) + j, A.colptr(j) + n, W.colptr(j) + j);
  ld = 0.0;
  for (int k = 0; k < n; k += NB) {
    const int e = std::min(k + NB, n);
    for (int j = k; j < e; ++j) {                       // factorise the panel
      double* wj = W.colptr(j);
      for (int l = k; l < j; ++l) { const double* wl = W.colptr(l); const double c = wl[j]; for (int a = j; a < n; ++a) wj[a] -= c * wl[a]; }
      if (!(wj[j] > 0.0)) return false;
      ld += std::log(wj[j]);
      const double d = 1.0 / std::sqrt(wj[j]);
      for (int a = j; a < n; ++a) wj[a] *= d;
    }
    for (int j = e; j < n; ++j) {                       // subtract the panel from the rest, eight columns at a time
      double* wj = W.colptr(j);
      int l = k;
      for (; l + 8 <= e; l += 8) {
        const double *v0 = W.colptr(l), *v1 = W.colptr(l + 1), *v2 = W.colptr(l + 2), *v3 = W.colptr(l + 3),
                     *v4 = W.colptr(l + 4), *v5 = W.colptr(l + 5), *v6 = W.colptr(l + 6), *v7 = W.colptr(l + 7);
        const double c0 = v0[j], c1 = v1[j], c2 = v2[j], c3 = v3[j], c4 = v4[j], c5 = v5[j], c6 = v6[j], c7 = v7[j];
        for (int a = j; a < n; ++a)
          wj[a] -= c0 * v0[a] + c1 * v1[a] + c2 * v2[a] + c3 * v3[a] + c4 * v4[a] + c5 * v5[a] + c6 * v6[a] + c7 * v7[a];
      }
      for (; l < e; ++l) { const double* v = W.colptr(l); const double c = v[j]; for (int a = j; a < n; ++a) wj[a] -= c * v[a]; }
    }
  }
  return true;
}

// Inverse of the rooted Laplacian (padded with zeros at the root) under a stream of
// Sherman-Morrison updates, one per accepted edge. The updates are held back and applied 32 at a
// time: the arithmetic is the same as updating the whole matrix each time, but several times
// faster for large p because memory is read once per batch.
class LazyInverse {
  static const int B = 32;
  arma::mat G, V;
  double c[B];
  int nb, p;
  void flush() {
    for (int b = 0; b < p; ++b) {                       // lower triangle, eight updates at a time
      double* g = G.colptr(b);
      int l = 0;
      for (; l + 8 <= nb; l += 8) {
        const double *v0 = V.colptr(l), *v1 = V.colptr(l + 1), *v2 = V.colptr(l + 2), *v3 = V.colptr(l + 3),
                     *v4 = V.colptr(l + 4), *v5 = V.colptr(l + 5), *v6 = V.colptr(l + 6), *v7 = V.colptr(l + 7);
        const double k0 = c[l] * v0[b], k1 = c[l + 1] * v1[b], k2 = c[l + 2] * v2[b], k3 = c[l + 3] * v3[b],
                     k4 = c[l + 4] * v4[b], k5 = c[l + 5] * v5[b], k6 = c[l + 6] * v6[b], k7 = c[l + 7] * v7[b];
        for (int a = b; a < p; ++a)
          g[a] -= k0 * v0[a] + k1 * v1[a] + k2 * v2[a] + k3 * v3[a] + k4 * v4[a] + k5 * v5[a] + k6 * v6[a] + k7 * v7[a];
      }
      for (; l < nb; ++l) {
        const double* v = V.colptr(l); const double k = c[l] * v[b];
        for (int a = b; a < p; ++a) g[a] -= k * v[a];
      }
    }
    for (int bb = 0; bb < p; bb += 32)                  // copy to the upper triangle, in blocks
      for (int aa = bb; aa < p; aa += 32)
        for (int b = bb; b < std::min(bb + 32, p); ++b)
          for (int a = std::max(aa, b + 1); a < std::min(aa + 32, p); ++a) G(b, a) = G(a, b);
    nb = 0;
  }
public:
  LazyInverse(const arma::mat& Rinv, int p_) : G(p_, p_, arma::fill::zeros), V(p_, B), nb(0), p(p_) {
    G.submat(0, 0, p - 2, p - 2) = Rinv * Rinv.t();
  }
  double resistance(int i, int j) const {               // G_ii + G_jj - 2 G_ij
    double r = G(i, i) + G(j, j) - 2.0 * G(i, j);
    for (int l = 0; l < nb; ++l) { const double d = V(i, l) - V(j, l); r -= c[l] * d * d; }
    return r;
  }
  void update(int i, int j, double delta, double f) {   // edge weight changes by delta; f = 1 + delta r
    double* g = V.colptr(nb);
    const double *gi = G.colptr(i), *gj = G.colptr(j);
    for (int a = 0; a < p; ++a) g[a] = gi[a] - gj[a];
    for (int l = 0; l < nb; ++l) {
      const double* v = V.colptr(l); const double k = c[l] * (v[i] - v[j]);
      for (int a = 0; a < p; ++a) g[a] -= k * v[a];
    }
    c[nb++] = delta / f;
    if (nb == B) flush();
  }
};

// [[Rcpp::export]]
List grace_gibbs_cpp(const arma::mat& XtX, const arma::vec& Xty, double yty, int n,
                     const arma::mat& ZtZ, const arma::mat& ZtX, const arma::vec& Zty,
                     double c_gamma,
                     const arma::ivec& ei, const arma::ivec& ej,
                     const arma::vec& alpha, const arma::vec& q, const arma::vec& kap,
                     const arma::mat& H, double a_c, double zeta0,
                     double a_sigma, double b_sigma,
                     List init, int n_iter, int burn, int thin, int K, int t0,
                     const arma::vec& eps, double edge_fraction,
                     bool prior_only, bool keep_omega, int edge_blocks, int interweave,
                     const arma::mat& modes, const arma::vec& mode_width, arma::vec anchor) {
  const int p = H.n_rows, m = ei.n_elem, nq = ZtZ.n_rows, neps = eps.n_elem;
  const int S = (n_iter - burn) / thin;

  // U^{-1} = I - b_c 11'; cross-products of X~ = X U^{-1} are fixed, so they are formed once
  const double b_c = a_c / (1.0 + p * a_c);
  arma::mat Ui(p, p); Ui.fill(-b_c); Ui.diag() += 1.0;
  const arma::mat XtXu = arma::symmatu(Ui * XtX * Ui), ZtXu = ZtX * Ui;
  const arma::vec Xtyu = Ui * Xty;
  arma::vec eta(p, arma::fill::zeros);

  // ---- state -------------------------------------------------------------
  arma::vec w     = as<arma::vec>(init["omega"]);
  arma::vec psi   = as<arma::vec>(init["psi"]);
  arma::vec beta  = as<arma::vec>(init["beta"]);
  arma::vec gamma = as<arma::vec>(init["gamma"]);
  double s2 = as<double>(init["sigma2"]), z2 = as<double>(init["zeta2"]);
  double nu = as<double>(init["nu"]);
  arma::vec rho(m, arma::fill::ones), u2(p, arma::fill::zeros);
  psi -= arma::mean(psi);

  // ---- storage -----------------------------------------------------------
  arma::mat B(S, p), KP(S, p), GM(S, nq), OM;
  if (keep_omega) OM.set_size(S, m);
  arma::mat par(S, 4);                                // sigma2, zeta2, nu, sd(psi)
  arma::mat pip(m, neps, arma::fill::zeros), rel(m, neps, arma::fill::zeros);
  arma::vec score_mean(m, arma::fill::zeros), w_mean(m, arma::fill::zeros), deg(p);
  double n_prop = 0, n_acc = 0;
  int n_ridge = 0, it = 0;
  std::vector<int> ord; std::vector<double> wn; arma::mat Wk;             // used only when edges are updated in groups
  if (edge_blocks > 0) { ord.resize(m); wn.resize(m); Wk.set_size(p, p); for (int e = 0; e < m; ++e) ord[e] = e; }

  // modes: fixed directions h (columns, each orthogonal to the ones vector) for the moves in step 3c. anchor: fixed weights that sum to one (or zero: not set yet). They are
  // set once, from the first quarter of the burn-in, and do not change afterwards, so the draws that are kept come from one fixed Markov kernel.
  const int nm = modes.n_cols; arma::vec anchor_sum(p, arma::fill::zeros); const bool learn_anchor = nm > 0 && arma::accu(anchor) == 0.0 && burn >= 40;

  for (int t = 1; t <= n_iter; ++t) {
    if (t % 200 == 0) checkUserInterrupt();

    // ---- 1. beta | rest  (p-variate Gaussian) ----------------------------
    // Drawn as eta = U beta = sd % v with sd_j = sqrt(sigma2 zeta2) exp(psi_j). The precision of
    // v is I + sd X~'X~ sd / sigma2 with X~ = X U^{-1}, whose eigenvalues are all at least 1.
    // Working with beta directly mixes scales (1 + p c^2) max(exp(-2 psi)) and min(exp(-2 psi))
    // in one matrix, which exhausts double precision when c = 100.
    if (!prior_only) {
      arma::vec sd = std::sqrt(s2 * z2) * arma::exp(psi);
      arma::mat P = XtXu;
      for (int k = 0; k < p; ++k)
        for (int j = 0; j < p; ++j) P(j, k) *= sd[j] * sd[k] / s2;
      P.diag() += 1.0;
      arma::mat R = chol_safe(P, n_ridge);
      arma::vec b = Xtyu;
      if (nq > 0) b -= ZtXu.t() * gamma;
      arma::vec v = arma::solve(arma::trimatl(R.t()), b % sd / s2, arma::solve_opts::fast);
      for (int j = 0; j < p; ++j) v[j] += R::norm_rand();
      eta = sd % arma::solve(arma::trimatu(R), v, arma::solve_opts::fast);
      u2 = arma::square(eta);
      beta = eta - b_c * arma::accu(eta);              // U^{-1} eta

      // ---- 1b. gamma | rest  (covariates) --------------------------------
      if (nq > 0) {
        arma::mat A = ZtZ;
        A.diag() += 1.0 / (c_gamma * c_gamma);
        arma::mat Rg = chol_safe(A, n_ridge);
        arma::vec vg = arma::solve(arma::trimatl(Rg.t()), Zty - ZtXu * eta, arma::solve_opts::fast);
        for (int j = 0; j < nq; ++j) vg[j] += std::sqrt(s2) * R::norm_rand();
        gamma = arma::solve(arma::trimatu(Rg), vg, arma::solve_opts::fast);
      }
    }

    // ---- graph Laplacian; root it at node p-1 ----------------------------
    arma::mat L(p, p, arma::fill::zeros);
    for (int e = 0; e < m; ++e) {
      const int i = ei[e], j = ej[e];
      L(i, j) -= w[e]; L(j, i) -= w[e]; L(i, i) += w[e]; L(j, j) += w[e];
    }
    arma::mat Rl = chol_safe(L.submat(0, 0, p - 2, p - 2), n_ridge);
    arma::mat Rinv; if (edge_blocks == 0) Rinv = arma::inv(arma::trimatu(Rl));

    // ---- 2. psi | rest  (Algorithm S1) -----------------------------------
    const double s = s2 * z2;
    if ((t0 + t) % K != 0) {
      // Elliptical slice. The centred rooted draw has covariance L^+ = H Q^{-1} H'.
      arma::vec z(p - 1);
      for (int j = 0; j < p - 1; ++j) z[j] = R::norm_rand();
      arma::vec v(p, arma::fill::zeros);
      if (edge_blocks == 0) v.head(p - 1) = Rinv * z; else v.head(p - 1) = arma::solve(arma::trimatu(Rl), z, arma::solve_opts::fast);
      v -= arma::mean(v);
      const double ly = loglik_psi(psi, u2, s) + std::log(R::unif_rand());
      double ph = R::unif_rand() * 2.0 * M_PI, lo = ph - 2.0 * M_PI, hi = ph;
      arma::vec prop;
      for (int k = 0; k < 1000; ++k) {
        prop = psi * std::cos(ph) + v * std::sin(ph);
        if (loglik_psi(prop, u2, s) > ly) { psi = prop; break; }
        if (ph < 0) lo = ph; else hi = ph;
        ph = lo + R::unif_rand() * (hi - lo);
      }
    } else {
      // Coordinate-wise slice in theta, psi = H theta (stepping out, then shrinking).
      arma::mat LH = L * H;
      arma::vec Lpsi = L * psi, a(p);
      for (int r = 0; r < p - 1; ++r) {
        const int len = r + 2;                         // Helmert column r: first r+2 entries
        const double* h = H.colptr(r);
        const double Qrr = arma::dot(LH.col(r), H.col(r));
        const double g1 = arma::dot(H.col(r), Lpsi);   // slope of the quadratic at x = 0
        for (int j = 0; j < len; ++j) a[j] = u2[j] * std::exp(-2.0 * psi[j]);
        auto g = [&](double x) {                       // x = change in theta_r
          double acc = 0.0;
          for (int j = 0; j < len; ++j) acc += a[j] * std::exp(-2.0 * x * h[j]);
          return -0.5 * acc / s - 0.5 * Qrr * x * x - g1 * x;
        };
        const double ly = g(0.0) + std::log(R::unif_rand()), width = 1.0;
        double lo = -width * R::unif_rand(), hi = lo + width;
        int J = (int)std::floor(10.0 * R::unif_rand()), M = 9 - J;
        while (J-- > 0 && g(lo) > ly) lo -= width;
        while (M-- > 0 && g(hi) > ly) hi += width;
        double x = 0.0;
        for (int k = 0; k < 1000; ++k) {
          x = lo + R::unif_rand() * (hi - lo);
          if (g(x) >= ly) break;
          if (x < 0) lo = x; else hi = x;
          x = 0.0;
        }
        psi += x * H.col(r);
        Lpsi += x * LH.col(r);
      }
    }
    psi -= arma::mean(psi);                            // removes rounding drift only

    // ---- 2b. psi | v, rest: the data, not beta, inform psi ----------------
    arma::vec bv;                                      // X~'(y - Z gamma)
    if (interweave && !prior_only) {
      bv = Xtyu; if (nq > 0) bv -= ZtXu.t() * gamma;
      const arma::vec cv = eta % arma::exp(-psi);      // sqrt(sigma2 zeta2) v, fixed in this move
      auto ll = [&](const arma::vec& x) { const arma::vec h = cv % arma::exp(x); return -0.5 * (arma::dot(h, XtXu * h) - 2.0 * arma::dot(h, bv)) / s2; };
      arma::vec z(p - 1), v0(p, arma::fill::zeros);
      for (int j = 0; j < p - 1; ++j) z[j] = R::norm_rand();
      v0.head(p - 1) = arma::solve(arma::trimatu(Rl), z, arma::solve_opts::fast);
      v0 -= arma::mean(v0);
      const double ly = ll(psi) + std::log(R::unif_rand());
      double ph = R::unif_rand() * 2.0 * M_PI, lo = ph - 2.0 * M_PI, hi = ph;
      for (int k = 0; k < 1000; ++k) {
        const arma::vec prop = psi * std::cos(ph) + v0 * std::sin(ph);
        if (ll(prop) > ly) { psi = prop; break; }
        if (ph < 0) lo = ph; else hi = ph;
        ph = lo + R::unif_rand() * (hi - lo);
      }
      psi -= arma::mean(psi);
      eta = cv % arma::exp(psi); u2 = arma::square(eta);
    }

    // ---- 3. sigma2, zeta2, nu --------------------------------------------
    if (!prior_only) {
      double Qb = 0.0;
      for (int j = 0; j < p; ++j) Qb += u2[j] * std::exp(-2.0 * psi[j]);
      double rss = yty - 2.0 * arma::dot(eta, Xtyu) + arma::dot(eta, XtXu * eta), gg = 0.0;
      if (nq > 0) {
        rss += -2.0 * arma::dot(gamma, Zty) + 2.0 * arma::dot(gamma, ZtXu * eta) +
               arma::dot(gamma, ZtZ * gamma);
        gg = arma::dot(gamma, gamma) / (c_gamma * c_gamma);
      }
      rss = std::max(rss, 0.0);
      // gamma's prior variance is sigma2 c_gamma^2, so it enters the sigma2 update too
      s2 = (b_sigma + 0.5 * (rss + Qb / z2 + gg)) / R::rgamma(a_sigma + 0.5 * (n + p + nq), 1.0);
      z2 = (1.0 / nu + 0.5 * Qb / s2) / R::rgamma(0.5 * (p + 1), 1.0);
      nu = (1.0 / z2 + 1.0 / (zeta0 * zeta0)) / R::rgamma(1.0, 1.0);

      // ---- 3b. zeta2 | v, rest, with nu integrated out (half-Cauchy prior), then nu ----
      if (interweave) {
        const double qa = arma::dot(eta, XtXu * eta), qb = arma::dot(eta, bv), t1 = std::log(z2), iz = 1.0 / (zeta0 * zeta0);
        // x = log zeta2; eta is multiplied by exp((x - t1) / 2)
        auto g = [&](double x) { const double m = std::exp(0.5 * (x - t1)); return -0.5 * (m * m * qa - 2.0 * m * qb) / s2 + 0.5 * x - std::log1p(std::exp(x) * iz); };
        const double ly = g(t1) + std::log(R::unif_rand()), width = 2.0;
        double lo = t1 - width * R::unif_rand(), hi = lo + width, x = t1;
        int J = (int)std::floor(20.0 * R::unif_rand()), M = 19 - J;
        while (J-- > 0 && g(lo) > ly) lo -= width;
        while (M-- > 0 && g(hi) > ly) hi += width;
        for (int k = 0; k < 1000; ++k) {
          x = lo + R::unif_rand() * (hi - lo);
          if (g(x) >= ly) break;
          if (x < t1) lo = x; else hi = x;
          x = t1;
        }
        eta *= std::exp(0.5 * (x - t1)); u2 = arma::square(eta); z2 = std::exp(x);
        nu = (1.0 / z2 + iz) / R::rgamma(1.0, 1.0);
        beta = eta - b_c * arma::accu(eta);
      }
    }

    // ---- 3c. psi and zeta2 together, along the slowest directions of the graph, given v ----
    // Where parts of the graph hang together by weak edges only, the prior leaves the common level of a part almost free, and zeta2 makes up for it. For a direction h the move is
    // psi + a h and log zeta2 - 2 a c with c = anchor'h, so that the scales of the relevant taxa stay about where they are. A slice move for a; unit Jacobian; nu integrated out.
    if (nm > 0 && !prior_only) {
      if (!interweave) { bv = Xtyu; if (nq > 0) bv -= ZtXu.t() * gamma; }
      if (learn_anchor && t <= burn / 4) {
        if (t > burn / 8) for (int j = 0; j < p; ++j) anchor_sum[j] += 1.0 - 1.0 / (1.0 + n * z2 * std::exp(2.0 * psi[j]));
        if (t == burn / 4) { anchor = arma::square(anchor_sum); anchor /= arma::accu(anchor); }
      }
      const double iz = 1.0 / (zeta0 * zeta0);
      for (int k = 0; k < nm; ++k) {
        const arma::vec h = modes.col(k); const double c = arma::dot(anchor, h), lz = std::log(z2);
        const arma::vec Lh = L * h, d = h - c; const double g1 = arma::dot(Lh, psi), g2 = arma::dot(Lh, h);
        arma::vec e2(p);
        auto g = [&](double a) { for (int j = 0; j < p; ++j) e2[j] = eta[j] * std::exp(a * d[j]); const double x = lz - 2.0 * a * c;
          const double r = -0.5 * (arma::dot(e2, XtXu * e2) - 2.0 * arma::dot(e2, bv)) / s2 - a * g1 - 0.5 * a * a * g2 + 0.5 * x - std::log1p(std::exp(x) * iz); return std::isfinite(r) ? r : -1e300; };
        const double ly = g(0.0) + std::log(R::unif_rand()), width = mode_width[k];
        double lo = -width * R::unif_rand(), hi = lo + width, a = 0.0;
        int J = (int)std::floor(8.0 * R::unif_rand()), M = 7 - J;
        while (J-- > 0 && g(lo) > ly) lo -= width;
        while (M-- > 0 && g(hi) > ly) hi += width;
        for (int kk = 0; kk < 1000; ++kk) { a = lo + R::unif_rand() * (hi - lo); if (g(a) >= ly) break; if (a < 0) lo = a; else hi = a; a = 0.0; }
        if (a != 0.0) { for (int j = 0; j < p; ++j) eta[j] *= std::exp(a * d[j]); psi += a * h; z2 = std::exp(lz - 2.0 * a * c); }
      }
      psi -= arma::mean(psi); u2 = arma::square(eta); beta = eta - b_c * arma::accu(eta);
      nu = (1.0 / z2 + iz) / R::rgamma(1.0, 1.0);
    }

    // ---- 4. omega, rho | psi  (MH with the pseudo-determinant ratio) ------
    if (edge_blocks == 0) {
      LazyInverse G(Rinv, p);
      for (int e = 0; e < m; ++e) {
        if (edge_fraction < 1.0 && R::unif_rand() > edge_fraction) continue;
        const int i = ei[e], j = ej[e];
        rho[e] = R::rgamma(alpha[e] + q[e], 1.0) / (1.0 + w[e] / kap[e]);
        const double D = 0.5 * (psi[i] - psi[j]) * (psi[i] - psi[j]);
        const double ws = std::max(R::rgamma(alpha[e], 1.0) / (rho[e] / kap[e] + D), W_FLOOR);
        const double r_e = G.resistance(i, j), delta = ws - w[e];
        const double f = 1.0 + delta * r_e;
        n_prop += 1.0;
        if (f > 0.0 && R::unif_rand() < std::sqrt(f)) {
          G.update(i, j, delta, f);
          w[e] = ws;
          n_acc += 1.0;
        }
      }
    } else {
      // Groups: a new random partition of the edges in each sweep. Each group is proposed from the same conditional distributions as above and accepted
      // as a whole with probability min(1, sqrt(det L* / det L)), where L is the Laplacian without the row and column of the root.
      int M = m;
      if (edge_fraction < 1.0) { M = 0; for (int e = 0; e < m; ++e) if (R::unif_rand() <= edge_fraction) ord[M++] = e; }
      for (int e = M - 1; e > 0; --e) { const int k = std::min((int)(R::unif_rand() * (e + 1)), e); std::swap(ord[e], ord[k]); }
      double ld = 0.0, ld_new = 0.0;
      if (!logdet_chol(L, p - 1, Wk, ld)) ld = 2.0 * arma::accu(arma::log(Rl.diag()));
      for (int g = 0; g < edge_blocks; ++g) {
        const int from = (int)((double)M * g / edge_blocks), to = (int)((double)M * (g + 1) / edge_blocks);
        if (from == to) continue;
        for (int h = from; h < to; ++h) {
          const int e = ord[h], i = ei[e], j = ej[e];
          rho[e] = R::rgamma(alpha[e] + q[e], 1.0) / (1.0 + w[e] / kap[e]);
          const double D = 0.5 * (psi[i] - psi[j]) * (psi[i] - psi[j]);
          wn[h] = std::max(R::rgamma(alpha[e], 1.0) / (rho[e] / kap[e] + D), W_FLOOR);
          const double delta = wn[h] - w[e];
          L(i, j) -= delta; L(j, i) -= delta; L(i, i) += delta; L(j, j) += delta;
        }
        n_prop += to - from;
        if (logdet_chol(L, p - 1, Wk, ld_new) && std::log(R::unif_rand()) < 0.5 * (ld_new - ld)) {
          for (int h = from; h < to; ++h) w[ord[h]] = wn[h];
          ld = ld_new; n_acc += to - from;
        } else {
          for (int h = from; h < to; ++h) {
            const int e = ord[h], i = ei[e], j = ej[e]; const double delta = wn[h] - w[e];
            L(i, j) += delta; L(j, i) += delta; L(i, i) -= delta; L(j, j) -= delta;
          }
        }
      }
    }

    // ---- 5. store --------------------------------------------------------
    if (t > burn && (t - burn) % thin == 0 && it < S) {
      for (int j = 0; j < p; ++j) KP(it, j) = 1.0 / (1.0 + n * z2 * std::exp(2.0 * psi[j]));
      deg.zeros();
      for (int e = 0; e < m; ++e) { deg[ei[e]] += w[e]; deg[ej[e]] += w[e]; }
      for (int e = 0; e < m; ++e) {
        const double sc = 0.5 * w[e] * (1.0 / deg[ei[e]] + 1.0 / deg[ej[e]]);
        score_mean[e] += sc; w_mean[e] += w[e];
        // relevant edge: present, and both endpoints have 1 - kappa >= 0.5 in this draw
        const bool both = KP(it, ei[e]) <= 0.5 && KP(it, ej[e]) <= 0.5;
        for (int k = 0; k < neps; ++k) if (sc > eps[k]) { pip(e, k) += 1.0; if (both) rel(e, k) += 1.0; }
      }
      B.row(it) = beta.t();
      if (nq > 0) GM.row(it) = gamma.t();
      par(it, 0) = s2; par(it, 1) = z2; par(it, 2) = nu; par(it, 3) = arma::stddev(psi);
      if (keep_omega) OM.row(it) = w.t();
      ++it;
    }
  }

  const double Sd = std::max(it, 1);
  return List::create(
    _["beta"] = B, _["kappa"] = KP, _["gamma"] = GM, _["par"] = par,
    _["pip"] = pip / Sd, _["rel"] = rel / Sd, _["score_mean"] = score_mean / Sd, _["omega_mean"] = w_mean / Sd,
    _["omega"] = OM, _["accept"] = n_acc / std::max(n_prop, 1.0), _["n_ridge"] = n_ridge,
    _["state"] = List::create(_["omega"] = w, _["psi"] = psi, _["beta"] = beta,
                              _["gamma"] = gamma, _["sigma2"] = s2, _["zeta2"] = z2,
                              _["nu"] = nu));
}
