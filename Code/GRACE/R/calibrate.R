#' Calibrated log compositions from counts
#'
#' Replaces the pseudocount. The log relative abundance of taxon j is normal over the people, the counts are Dirichlet-multinomial given the relative abundances, and counts
#' below a detection limit are recorded as zero. The means and standard deviations of the taxa, the overdispersion theta and the detection limit (the smallest positive count) are
#' estimated by EM from the training rows only. Every count, also those of the test rows, is then replaced by the expected log relative abundance given that count and the
#' library size. The outcome is not used.
#' @param counts Count matrix, one row per sample.
#' @param train Rows from which the parameters are estimated.
#' @param K Quadrature nodes.
#' @param iter Largest number of EM steps.
#' @return List with `X` (centred log ratios of the calibrated values), `theta`, `L`, `mu`, `s` and the number of `iterations`.
#' @export
calibrate_counts <- function(counts, train = seq_len(nrow(counts)), K = 24, iter = 25) {
  C <- as.matrix(counts); storage.mode(C) <- "double"; N <- rowSums(C); g <- gauss_hermite(K); Ct <- C[train, , drop = FALSE]; Nt <- N[train]; n <- length(train)
  if (!any(Ct > 0)) stop("No positive counts in the training rows.")
  L <- as.integer(min(Ct[Ct > 0])); Z <- log((Ct + 0.5) / Nt); mu <- colMeans(Z); s <- pmin(pmax(apply(Z, 2, stats::sd), 0.3), 2); theta <- 300
  sub <- if (length(Ct) > 3e4) unique(round(seq(1, ncol(C), length.out = 100))) else seq_len(ncol(C))        # theta: from 100 taxa when there are many
  for (t in seq_len(iter)) {
    f <- dm_estep_cpp(Ct, Nt, mu, s, theta, L, g$x, g$lw); m1 <- colMeans(f$E1); v <- colMeans(f$E2) - m1^2
    v <- (n * v + 10 * stats::median(v)) / (n + 10)                                                          # variances are shrunk a little towards their median
    d <- max(abs(m1 - mu)); mu <- m1; s <- sqrt(pmax(v, 1e-3))
    if (t %% 3 == 1 || t == iter) {
      o <- stats::optimize(function(lt) sum(dm_estep_cpp(Ct[, sub, drop = FALSE], Nt, mu[sub], s[sub], exp(lt), L, g$x, g$lw)$ll), log(theta) + c(-1.2, 1.2), maximum = TRUE, tol = 0.02)
      step <- abs(o$maximum - log(theta)); theta <- exp(o$maximum); if (d < 0.01 && step < 0.02) break
    }
  }
  X <- dm_estep_cpp(C, N, mu, s, theta, L, g$x, g$lw)$E1; dimnames(X) <- dimnames(C)
  list(X = X - rowMeans(X), theta = theta, L = L, mu = mu, s = s, iterations = t)
}
gauss_hermite <- function(K) { i <- seq_len(K - 1); J <- matrix(0, K, K); J[cbind(i, i + 1)] <- J[cbind(i + 1, i)] <- sqrt(i); e <- eigen(J, symmetric = TRUE); list(x = e$values, lw = log(e$vectors[1, ]^2)) }
