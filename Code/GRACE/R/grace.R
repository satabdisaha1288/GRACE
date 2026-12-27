#' @useDynLib GRACE, .registration = TRUE
#' @importFrom Rcpp evalCpp
NULL

# p x (p-1) Helmert basis of the space orthogonal to the ones vector
helmert_basis <- function(p) {
  H <- matrix(0, p, p - 1)
  for (r in seq_len(p - 1)) {
    H[seq_len(r), r] <- 1 / sqrt(r * (r + 1))
    H[r + 1, r] <- -r / sqrt(r * (r + 1))
  }
  H
}

# The `m` slowest directions of the prior: eigenvectors of the Laplacian of the prior mean graph with the smallest eigenvalues above zero, and the first step size of the slice moves.
slow_directions <- function(edges, p, m) { m <- min(m, p - 1); if (m < 1) return(list(h = matrix(0, p, 0), width = numeric(0)))
  L <- matrix(0, p, p); L[cbind(edges$j, edges$k)] <- -edges$mean; L <- L + t(L); diag(L) <- -rowSums(L); e <- eigen(L, symmetric = TRUE); i <- p - seq_len(m)
  h <- sweep(e$vectors[, i, drop = FALSE], 2, colMeans(e$vectors[, i, drop = FALSE])); list(h = h, width = pmin(1 / sqrt(pmax(e$values[i], 1e-12)), 2 * sqrt(p))) }

#' Fit GRACE
#'
#' Log-contrast regression y = X beta + Z gamma + error with sum(beta) = 0. X and y are
#' centred, and X is divided by one overall scale, so the zero-sum constraint is unchanged on
#' the original scale. Nothing else is standardised.
#'
#' @param X n x p matrix of log-compositions (or variable-corrected CLR).
#' @param y Response.
#' @param W p x p candidate graph supplied to the prior.
#' @param Z Optional n x q covariate matrix (standardise continuous columns first).
#' @param prior Edge prior: see [edge_prior()]. "none": the same model without a graph, that is, independent half-Cauchy local scales (the horseshoe). W is then not used,
#'   and the fit has no edges.
#' @param edges Optional data frame from [edge_prior()], to use custom hyperparameters.
#' @param p0_frac Prior guess for the share of active features (paper: 0.10).
#' @param c_con Constraint constant c.
#' @param a_sigma,R2 sigma^2 ~ IG(a_sigma, (1 - R2) Var(y)).
#' @param c_gamma Prior scale for gamma (sd = sigma * c_gamma).
#' @param n_iter,burn,thin,chains,seed MCMC settings.
#' @param K Every K-th iteration uses the coordinate-wise slice move for psi.
#' @param eps Edge-score thresholds for the PIPs; the first is the default.
#' @param edge_fraction Share of edges updated in each sweep (random scan). 1 updates all; a
#'   smaller value is still a valid sampler and saves time when all p(p-1)/2 pairs are kept.
#' @param edge_blocks 0 updates the edges one at a time. A positive number updates them in that many random groups per sweep, each accepted or
#'   refused as a whole. The posterior is the same; with many candidate edges (p above about 100) it is much faster.
#' @param slow_modes Number of further moves per iteration, along the directions in which the graph constrains psi least, together with zeta. The posterior is the same. They are
#'   needed when parts of the graph hang together by weak edges only: 60 for p = 300.
#' @param interweave TRUE adds two moves per iteration that update psi and zeta with the standardised coefficients held fixed. The posterior is the same; the
#'   chains mix much better when the signals are weak.
#' @param cores Chains run in parallel on this many cores.
#' @param keep_omega Also return the draws of every edge weight (`omega_draws`; large when all pairs are kept).
#' @return Object of class "grace". Coefficients are on the original scale of X.
#' @export
grace <- function(X, y, W, Z = NULL, prior = "moderate", edges = NULL, p0_frac = 0.10,
                  c_con = 100, a_sigma = 2.2, R2 = 0.5, c_gamma = 2.5,
                  n_iter = 40000, burn = 20000, thin = 10, chains = 2, seed = 629,
                  K = 10, eps = c(1e-3, 1e-4, 5e-4, 5e-3, 1e-2, 5e-2),
                  edge_fraction = 1, edge_blocks = 0, interweave = FALSE, slow_modes = 0, cores = 1, keep_omega = FALSE) {
  X <- as.matrix(X); y <- as.numeric(y)
  n <- nrow(X); p <- ncol(X)
  no_graph <- identical(prior, "none") && is.null(edges); if (no_graph) W <- matrix(0, p, p)
  stopifnot(length(y) == n, nrow(as.matrix(W)) == p, burn < n_iter, K >= 2,
            edge_fraction > 0, edge_fraction <= 1, edge_blocks >= 0)
  if (anyNA(X) || anyNA(y)) stop("X and y must have no missing values.")
  if (no_graph) edges <- data.frame(j = integer(0), k = integer(0), alpha = numeric(0), q = numeric(0), kappa = numeric(0), mean = numeric(0), observed = logical(0)) else
    if (is.null(edges)) edges <- edge_prior(W, prior) else prior <- "custom"

  # the prior is only defined on a connected candidate graph
  A <- matrix(0, p, p); A[cbind(edges$j, edges$k)] <- 1
  n_comp <- if (no_graph) 1 else length(unique(graph_components(A)))
  if (n_comp > 1)
    stop("The candidate graph has ", n_comp, " separate pieces, but the model needs a ",
         "connected graph. Use prior = 'moderate', 'weak' or 'weak_dense' (all pairs are candidate edges), ",
         "or add bridges with connect_graph().")

  x_mean <- colMeans(X); y_mean <- mean(y)
  Xc <- sweep(X, 2, x_mean); yc <- y - y_mean
  s_X <- sqrt(sum(Xc^2) / (n * p)); Xs <- Xc / s_X
  if (is.null(Z)) { Zc <- matrix(0, n, 0); z_mean <- numeric(0) } else {
    Z <- as.matrix(Z); stopifnot(nrow(Z) == n)
    z_mean <- colMeans(Z); Zc <- sweep(Z, 2, z_mean)
  }
  zeta0 <- p0_frac / (1 - p0_frac) / sqrt(n)
  b_sigma <- (1 - R2) * stats::var(yc)
  a_c <- (sqrt(1 + p * c_con^2) - 1) / p
  if (!no_graph) { H <- helmert_basis(p); md <- slow_directions(edges, p, slow_modes) }

  set.seed(seed)
  chain_seeds <- sample.int(1e6, chains)
  run <- function(ch) {
    set.seed(chain_seeds[ch])
    init <- list(omega = pmax(edges$mean, 1e-10), psi = stats::rnorm(p, 0, 0.1),
                 beta = numeric(p), gamma = numeric(ncol(Zc)), sigma2 = b_sigma,
                 zeta2 = zeta0^2 * exp(stats::runif(1, 0, 3)), nu = 1)
    if (no_graph) { o <- no_graph_gibbs_cpp(crossprod(Xs), drop(crossprod(Xs, yc)), sum(yc^2), n, crossprod(Zc), crossprod(Zc, Xs), drop(crossprod(Zc, yc)), c_gamma,
                                            a_c, zeta0, a_sigma, b_sigma, init[-1], n_iter, burn, thin)
      none <- matrix(0, 0, length(eps)); return(c(o, list(pip = none, rel = none, score_mean = numeric(0), omega_mean = numeric(0), omega = matrix(0, 0, 0), accept = NA_real_))) }
    grace_gibbs_cpp(crossprod(Xs), drop(crossprod(Xs, yc)), sum(yc^2), n,
                    crossprod(Zc), crossprod(Zc, Xs), drop(crossprod(Zc, yc)), c_gamma,
                    edges$j - 1L, edges$k - 1L, edges$alpha, edges$q, edges$kappa,
                    H, a_c, zeta0, a_sigma, b_sigma, init, n_iter, burn, thin, K, 0L,
                    eps, edge_fraction, FALSE, keep_omega, as.integer(edge_blocks), as.integer(interweave), md$h, md$width, numeric(p))
  }
  sec <- system.time(out <- if (cores > 1 && .Platform$OS.type == "unix")
    parallel::mclapply(seq_len(chains), run, mc.cores = min(cores, chains))
    else lapply(seq_len(chains), run))[["elapsed"]]
  bad <- vapply(out, inherits, logical(1), "try-error")
  if (any(bad)) stop("A chain failed: ", out[[which(bad)[1]]])

  stack <- function(name) do.call(rbind, lapply(out, `[[`, name))
  avg <- function(name) Reduce(`+`, lapply(out, `[[`, name)) / chains
  beta <- stack("beta") / s_X
  colnames(beta) <- colnames(X)
  kappa <- stack("kappa")
  gamma <- stack("gamma"); colnames(gamma) <- colnames(Zc)
  par <- stack("par"); colnames(par) <- c("sigma2", "zeta2", "nu", "sd_psi")
  pip <- avg("pip"); rel <- avg("rel"); colnames(pip) <- colnames(rel) <- paste0("eps_", format(eps, scientific = TRUE, trim = TRUE))

  # convergence: split R-hat and effective sample size per coefficient, and for the scales
  by_chain <- function(f) lapply(out, function(o) as.matrix(f(o)))
  diag_beta <- mcmc_diag(by_chain(function(o) o$beta))
  diag_par <- mcmc_diag(by_chain(function(o) log(o$par[, c(1, 2, 4)])))
  diag_kappa <- mcmc_diag(by_chain(function(o) stats::qlogis(pmin(pmax(o$kappa, 1e-12), 1 - 1e-12))))

  structure(list(
    coefficients = colMeans(beta), kappa = colMeans(kappa),
    sign_error = wrong_sign(beta), selected = select_features(list(kappa = colMeans(kappa), sign_error = wrong_sign(beta))),
    beta = beta, kappa_draws = kappa, gamma = gamma, par = par,
    edges = cbind(edges, omega = drop(avg("omega_mean")), score = drop(avg("score_mean"))), pip = pip, relevant = rel, eps = eps,
    relevant_by_chain = vapply(out, function(o) o$rel[, 1], numeric(nrow(edges))),       # at eps[1], to see how far the chains agree
    omega_draws = if (keep_omega) stack("omega"),
    x_mean = x_mean, y_mean = y_mean, z_mean = z_mean, s_X = s_X, zeta0 = zeta0,
    settings = list(prior = prior, p0_frac = p0_frac, zeta0 = zeta0, c_con = c_con, a_sigma = a_sigma, b_sigma = b_sigma, R2 = R2, c_gamma = c_gamma,
                    edge_prior = if (!no_graph) edge_prior_summary(edges), n_iter = n_iter, burn = burn, thin = thin, K = K, eps = eps, edge_fraction = edge_fraction, edge_blocks = edge_blocks, interweave = interweave, slow_modes = slow_modes, seed = seed),
    n = n, p = p, prior = prior, chains = chains, seed = seed, chain_seeds = chain_seeds, seconds = sec,
    accept = mean(vapply(out, `[[`, 0, "accept")), n_ridge = sum(vapply(out, `[[`, 0L, "n_ridge")),
    diagnostics = list(beta = diag_beta, kappa = diag_kappa,
                       scales = `rownames<-`(diag_par, c("log_sigma2", "log_zeta2", "log_sd_psi")))),
    class = "grace")
}

#' Selected features
#'
#' A feature is selected when both hold: it is shrunk by less than half, 1 - mean(kappa) >= 0.5 (Carvalho, Polson and Scott 2010), and the sign of its coefficient is clear,
#' that is, the posterior probability of the other sign is at most 0.10 (the 80% credible interval excludes zero). The second condition is needed because linked features share
#' their shrinkage: a feature without an effect that is linked to a relevant one gets a high score 1 - mean(kappa), although its coefficient stays near zero.
#' This function is the only place where the rule is defined.
#' @param fit A [grace()] fit, or a list with `kappa` (posterior means) and `sign_error`.
#' @param score Smallest value of 1 - mean(kappa).
#' @param sign_error Largest posterior probability that the coefficient has the other sign; 1 turns this condition off.
#' @return Logical vector, one value per feature.
#' @export
select_features <- function(fit, score = 0.5, sign_error = 0.10) {
  e <- if (is.null(fit$sign_error)) wrong_sign(fit$beta) else fit$sign_error      # fits made before version 0.2.1 hold the draws only
  unname((1 - fit$kappa) >= score & e <= sign_error)
}
wrong_sign <- function(beta) unname(pmin(colMeans(beta < 0), colMeans(beta > 0)))

# The edge prior in a few lines: how many edges have each shape, and their total prior mean
edge_prior_summary <- function(e) { g <- split(e, list(observed = e$observed, alpha = e$alpha), drop = TRUE)
  do.call(rbind, lapply(unname(g), function(x) data.frame(supplied = x$observed[1], alpha = x$alpha[1], q = x$q[1], edges = nrow(x), kappa_min = min(x$kappa), kappa_max = max(x$kappa), total_prior_mean = sum(x$mean)))) }

#' Posterior edge probabilities as a matrix
#'
#' `type = "edge"` is Pr(edge score > eps | y), the edge probability. It says that two taxa have similar shrinkage, and
#' two irrelevant taxa are as similar as two relevant ones. `type = "relevant"` is the joint posterior probability that the edge is present
#' and that both taxa are relevant (1 - kappa >= 0.5), which is the target of the paper: outcome-relevant modules.
#' @param fit A [grace()] fit.
#' @param eps Edge-score threshold; must be one of those used in the fit.
#' @param type "edge" or "relevant".
#' @return Symmetric p x p matrix; pairs that were not candidate edges have PIP 0.
#' @export
pip_matrix <- function(fit, eps = fit$eps[1], type = c("edge", "relevant")) {
  type <- match.arg(type)
  k <- which(abs(fit$eps - eps) < 1e-12)
  if (!length(k)) stop("eps must be one of: ", paste(fit$eps, collapse = ", "))
  P <- matrix(0, fit$p, fit$p)
  ij <- cbind(fit$edges$j, fit$edges$k)
  P[ij] <- (if (type == "edge") fit$pip else fit$relevant)[, k]
  P + t(P)
}

#' @exportS3Method stats::predict
predict.grace <- function(object, newX, newZ = NULL, ...) {
  out <- object$y_mean + drop(sweep(as.matrix(newX), 2, object$x_mean) %*% object$coefficients)
  if (ncol(object$gamma)) {
    if (is.null(newZ)) stop("newZ is needed: the model was fitted with covariates.")
    out <- out + drop(sweep(as.matrix(newZ), 2, object$z_mean) %*% colMeans(object$gamma))
  }
  unname(out)
}

#' @exportS3Method base::print
print.grace <- function(x, ...) {
  cat(sprintf("GRACE fit: n = %d, p = %d, %d candidate edges, %s prior, %d chain(s), %.0f s\n",
              x$n, x$p, nrow(x$edges), x$prior, x$chains, x$seconds))
  cat(sprintf("Selected features: %d; edges with PIP >= 0.5: %d; edge acceptance %.2f\n",
              sum(select_features(x)), sum(x$pip[, 1] >= 0.5), x$accept))
  cat(sprintf("Largest R-hat: beta %.3f, scales %.3f; smallest ESS: beta %.0f, scales %.0f\n",
              max(x$diagnostics$beta[, "rhat"]), max(x$diagnostics$scales[, "rhat"]),
              min(x$diagnostics$beta[, "ess"]), min(x$diagnostics$scales[, "ess"])))
  invisible(x)
}

#' @exportS3Method base::summary
summary.grace <- function(object, ...) {
  q <- t(apply(object$beta, 2, stats::quantile, c(0.025, 0.5, 0.975)))
  data.frame(feature = if (is.null(colnames(object$beta))) seq_len(object$p) else colnames(object$beta),
             mean = object$coefficients, lower = q[, 1], median = q[, 2], upper = q[, 3],
             kappa = object$kappa, sign_error = if (is.null(object$sign_error)) wrong_sign(object$beta) else object$sign_error, selected = select_features(object),
             rhat = object$diagnostics$beta[, "rhat"], row.names = NULL)
}

#' Split R-hat and effective sample size
#' @param chains List of draws x parameters matrices, one per chain.
#' @return Matrix with columns rhat and ess.
#' @export
mcmc_diag <- function(chains) {
  half <- floor(nrow(chains[[1]]) / 2)
  parts <- unlist(lapply(chains, function(M)
    list(M[seq_len(half), , drop = FALSE], M[half + seq_len(half), , drop = FALSE])), FALSE)
  t(vapply(seq_len(ncol(chains[[1]])), function(j) {
    d <- vapply(parts, function(M) M[, j], numeric(half))
    B <- half * stats::var(colMeans(d)); Wv <- mean(apply(d, 2, stats::var))
    if (!is.finite(Wv) || Wv == 0) return(c(rhat = NA_real_, ess = NA_real_))
    v <- (half - 1) / half * Wv + B / half
    # Geyer's initial positive sequence on the averaged autocovariances
    ac <- rowMeans(apply(d, 2, function(z)
      stats::acf(z, lag.max = min(half - 1, 1000), type = "covariance", plot = FALSE)$acf[, 1, 1]))
    r <- 1 - (Wv - ac) / v; r[1] <- 1
    pairs <- r[seq(1, length(r) - 1, 2)] + r[seq(2, length(r), 2)]
    stop_at <- which(pairs < 0)[1]
    if (!is.na(stop_at)) pairs <- pairs[seq_len(stop_at - 1)]
    tau <- max(-1 + 2 * sum(cummin(pairs)), 1 / log10(length(d) + 10))
    c(rhat = sqrt(v / Wv), ess = length(d) / tau)
  }, c(rhat = 0, ess = 0)))
}
