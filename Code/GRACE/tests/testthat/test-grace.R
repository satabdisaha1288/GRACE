set.seed(1)
chain_graph <- function(p) { W <- matrix(0, p, p); W[abs(row(W) - col(W)) == 1] <- 0.4; W }

test_that("edge priors have the stated means and candidate sets", {
  W <- chain_graph(8); W[1, 5] <- W[5, 1] <- 0.2
  for (pr in c("strong", "moderate", "weak", "weak_dense")) {
    e <- edge_prior(W, pr)
    expect_equal(e$alpha * e$kappa / (e$q - 1), e$mean)
    expect_equal(nrow(e), if (pr == "strong") 8 else 28)
  }
  d <- edge_prior(W, "weak_dense")
  expect_equal(sum(d$mean[!d$observed]), 2 * 0.4)
})

test_that("communities do not depend on, or change, the random stream", {
  W <- chain_graph(12)
  set.seed(1); a <- observed_communities(W); u <- runif(1)
  set.seed(1); runif(1) -> v; set.seed(99); b <- observed_communities(W)
  expect_identical(a, b); expect_identical(u, v)
})

test_that("a disconnected graph is refused, and bridges connect it", {
  W <- chain_graph(10); W[5, 6] <- W[6, 5] <- 0
  X <- matrix(rnorm(300), 30); y <- rnorm(30)
  expect_error(grace(X, y, W, prior = "strong", n_iter = 20, burn = 10, thin = 1), "separate pieces")
  S <- -abs(outer(1:10, 1:10, "-"))
  Wc <- connect_graph(W, S)
  expect_equal(length(unique(graph_components(Wc))), 1)
  expect_equal(nrow(attr(Wc, "bridges")), 1)
})

test_that("the fit respects the zero-sum constraint, is reproducible and predicts", {
  p <- 12; n <- 120
  X <- matrix(rnorm(n * p), n); X <- X - log(rowSums(exp(X)))
  beta <- c(1.5, 1, -1, -1.5, rep(0, p - 4))
  y <- 3 + drop(X %*% beta) + rnorm(n, 0, 0.3)
  Z <- cbind(age = rnorm(n)); y <- y + 0.8 * Z[, 1]
  f <- grace(X, y, chain_graph(p), Z = Z, n_iter = 3000, burn = 1000, thin = 2, seed = 5)
  g <- grace(X, y, chain_graph(p), Z = Z, n_iter = 3000, burn = 1000, thin = 2, seed = 5)
  expect_identical(f$beta, g$beta)
  expect_lt(max(abs(rowSums(f$beta))), 0.02)
  expect_equal(unname(f$coefficients), beta, tolerance = 0.15)
  expect_equal(unname(colMeans(f$gamma)), 0.8, tolerance = 0.15)
  expect_lt(sqrt(mean((predict(f, X, Z) - y)^2)), 0.4)
  expect_equal(which(f$selected), 1:4)
  expect_equal(f$sign_error, unname(pmin(colMeans(f$beta < 0), colMeans(f$beta > 0))))
  old <- f; old$sign_error <- NULL; old$selected <- NULL                       # a fit of version 0.2.0
  expect_identical(select_features(old), f$selected); expect_identical(summary(old)$selected, f$selected)
  P <- pip_matrix(f)
  expect_true(isSymmetric(P) && all(P >= 0 & P <= 1))
})

test_that("a feature needs a high score and a clear sign", {
  x <- list(kappa = c(0.2, 0.2, 0.7, 0.5, 0.51), sign_error = c(0.01, 0.30, 0.01, 0.10, 0.10))
  expect_equal(select_features(x), c(TRUE, FALSE, FALSE, TRUE, FALSE))
  expect_equal(select_features(x, sign_error = 1), c(TRUE, TRUE, FALSE, TRUE, FALSE))
})

test_that("metrics match hand calculations", {
  m <- regression_metrics(c(1, 2), c(1, 4), c(1, 0, 0), c(1, 2, 0), c(TRUE, FALSE, FALSE))
  expect_equal(m$rmse, sqrt(2)); expect_equal(m$est_error, 2); expect_equal(m$est_rmse, 2 / sqrt(3))
  expect_equal(m$mcc, 0.5)
  P <- matrix(0, 50, 50); P[18:23, 18:23] <- 1; P[40:45, 40:45] <- 1
  g <- graph_metrics(P)
  expect_equal(c(g$edge_mcc, g$auroc, g$aupr, g$pip_block, g$pip_cross), c(1, 1, 1, 1, 0))
})

test_that("simulated data have the intended structure", {
  d <- make_sim_design(p_max = 60)
  s <- simulate_grace(d, n = 40, p = 60, overlap = "low", scenario = "zi30", seed = 3)
  expect_equal(which(s$beta_true != 0), c(18:23, 40:45))
  expect_equal(sum(s$beta_true), 0)
  expect_equal(rowSums(s$X), rep(0, 40))
  expect_equal(dim(s$dat1), c(20, 61))
  h <- simulate_grace(d, n = 40, p = 60, overlap = "high", scenario = "zi30", seed = 3)
  expect_identical(s$y, h$y); expect_identical(s$X, h$X)                       # only the supplied graph differs
  G <- supplied_graphs(d, 60); inside <- sapply(G, function(W) sum(W[18:23, 18:23] > 0.5) / 2)
  expect_equal(unname(inside[c("high", "low")]), c(10, 0))
  for (W in G[c("high", "low")]) expect_equal(sort(W), sort(d$W_xy))
})

test_that("the same seed gives the same data on every computer", {        # MASS::mvrnorm() would give other data on another kind of processor
  y <- simulate_grace(make_sim_design(), 400, 100, "high", "clr", seed = 100001000)$y
  expect_equal(y[1:3], c(8.93750509, 1.45637909, -0.48881052), tolerance = 1e-7)
})

test_that("the coefficient draw is stable when local scales differ by many orders of magnitude", {
  p <- 40; n <- 60; set.seed(2)
  X <- scale(matrix(rnorm(n * p), n), scale = FALSE); y <- drop(X[, 1] - X[, 2]) + rnorm(n); y <- y - mean(y)
  e <- edge_prior(chain_graph(p), "strong"); H <- GRACE:::helmert_basis(p)
  psi <- c(9, 9, rep(-9, p - 2)); psi <- psi - mean(psi); z2 <- exp(-2 * max(psi)); s2 <- 1
  a_c <- (sqrt(1 + p * 1e4) - 1) / p
  init <- list(omega = e$mean, psi = psi, beta = numeric(p), gamma = numeric(0), sigma2 = s2, zeta2 = z2, nu = 1)
  # one-sweep draws of beta from the same state, against the exact conditional mean
  B <- t(replicate(4000, GRACE:::grace_gibbs_cpp(crossprod(X), drop(crossprod(X, y)), sum(y^2), n,
    matrix(0, 0, 0), matrix(0, 0, p), numeric(0), 1, e$j - 1L, e$k - 1L, e$alpha, e$q, e$kappa, H, a_c, 0.01,
    2.2, 1, init, 1L, 0L, 1L, 10L, 0L, 1e-3, 1, FALSE, FALSE, 0L, 0L, matrix(0, p, 0), numeric(0), numeric(p))$beta[1, ]))
  Vi <- function(M) { U <- diag(p) + a_c; L <- diag(exp(psi) * sqrt(z2 * s2)); A <- X %*% solve(U) %*% L
    list(mean = solve(U) %*% L %*% solve(diag(p) + crossprod(A) / s2, crossprod(A, y) / s2),
         cov = solve(U) %*% L %*% solve(diag(p) + crossprod(A) / s2) %*% L %*% solve(U)) }
  ex <- Vi()
  z <- (colMeans(B) - ex$mean) / sqrt(diag(ex$cov) / nrow(B))
  expect_lt(max(abs(z)), 4.5)
  expect_equal(var(B[, 1]), ex$cov[1, 1], tolerance = 0.12)
})

test_that("a relevant edge is present and joins two relevant taxa", {
  d <- make_sim_design(p_max = 60); s <- simulate_grace(d, n = 200, p = 60, overlap = "high", seed = 1, snr = 6)
  f <- grace(as.matrix(s$dat1[, -1]), s$dat1$y, s$W_x, n_iter = 1500, burn = 500, thin = 2, chains = 1, keep_omega = TRUE)
  E <- f$edges; O <- f$omega_draws; deg <- sapply(1:60, function(v) rowSums(O[, E$j == v | E$k == v, drop = FALSE]))
  sc <- 0.5 * O * (1 / deg[, E$j] + 1 / deg[, E$k]); on <- f$kappa_draws <= 0.5
  expect_equal(unname(f$pip[, 1]), colMeans(sc > 1e-3)); expect_equal(unname(f$relevant[, 1]), colMeans(sc > 1e-3 & on[, E$j] & on[, E$k]))
  expect_true(all(f$relevant <= f$pip)); expect_equal(rowMeans(f$relevant_by_chain), unname(f$relevant[, 1]))
})

test_that("pairs that the graph leaves out get no, half as much, or as much total weight as the graph", {
  d <- make_sim_design(p_max = 60)
  share <- sapply(c("strong", "moderate", "weak"), function(pr) { E <- edge_prior(d$W_xy, pr); expect_equal(E$mean, E$alpha * E$kappa / (E$q - 1)); sum(E$mean[!E$observed]) / sum(E$mean[E$observed]) })
  expect_equal(unname(share), c(0, 0.5, 1))
})

test_that("the adjusted Rand index agrees with igraph and handles graphs without edges", {
  set.seed(1); a <- sample(1:4, 60, TRUE); b <- sample(1:7, 60, TRUE)
  expect_equal(adjusted_rand(a, b), igraph::compare(a, b, "adjusted.rand"))
  expect_equal(adjusted_rand(a, seq_along(a)), 0)
  expect_equal(adjusted_rand(a, a), 1)
  expect_equal(graph_metrics(matrix(0, 60, 60), W_true = make_sim_design(60)$W_xy)$ari, 0)
  P <- matrix(0, 60, 60); P[18:23, 18:23] <- P[40:45, 40:45] <- 0.3; diag(P) <- 0; g <- graph_metrics(P, W_true = make_sim_design(60)$W_xy)       # right modules, all probabilities below 0.5
  expect_equal(c(g$ari, g$ari_same_cut, g$ari_best, g$edge_mcc_best), c(0, 1, 1, 1))
})

test_that("the best cutoff is found and is never worse than 0.5", {
  P <- matrix(0, 60, 60); for (b in list(18:23, 40:45)) P[b, b] <- 0.2; diag(P) <- 0
  g <- graph_metrics(P); expect_equal(g$edge_mcc, 0); expect_equal(g$edge_mcc_best, 1); expect_true(g$best_cut <= 0.2)
})

test_that("without data the edge weights follow their prior, one at a time and in groups", {
  p <- 8; e <- edge_prior(chain_graph(p), "moderate"); H <- GRACE:::helmert_basis(p)
  init <- list(omega = e$mean, psi = seq(-0.2, 0.2, length.out = p), beta = numeric(p), gamma = numeric(0), sigma2 = 1, zeta2 = 0.01, nu = 1)
  for (b in c(0L, 1L, 5L)) { set.seed(3)
    o <- GRACE:::grace_gibbs_cpp(diag(p), numeric(p), 1, 50L, matrix(0, 0, 0), matrix(0, 0, p), numeric(0), 1, e$j - 1L, e$k - 1L, e$alpha, e$q, e$kappa,
                                 H, 1, 0.01, 2.2, 1, init, 60000L, 1000L, 20L, 10L, 0L, 1e-3, 1, TRUE, TRUE, b, 0L, matrix(0, p, 0), numeric(0), numeric(p))
    u <- vapply(seq_len(nrow(e)), function(k) { t <- o$omega[, k] / e$kappa[k]; stats::pbeta(t / (1 + t), e$alpha[k], e$q[k]) }, numeric(nrow(o$omega)))   # uniform if correct
    expect_equal(mean(u), 0.5, tolerance = 0.02); expect_equal(mean(u < 0.1), 0.1, tolerance = 0.06); expect_equal(mean(u > 0.9), 0.1, tolerance = 0.06) }
})

test_that("calibration learns from the training rows only and keeps the order of the counts", {
  d <- make_sim_design(p_max = 60); s <- simulate_grace(d, n = 200, p = 60, scenario = "zi30", seed = 4); C <- s$X_counts; tr <- 1:100
  a <- calibrate_counts(C, tr); D <- C; D[101:200, ] <- D[200:101, ]; b <- calibrate_counts(D, tr)
  expect_equal(a$theta, b$theta); expect_equal(a$X[tr, ], b$X[tr, ]); expect_equal(a$X[101:200, ], b$X[200:101, ])                    # test rows change nothing
  expect_equal(rowSums(a$X), rep(0, 200)); expect_equal(unname(s$X), unname(a$X))                                                   # this is the input of the methods
  expect_true(abs(log(a$theta / s$theta[["true"]])) < log(3)); o <- order(C[1:200, 5] / rowSums(C)); expect_gt(cor(C[, 5] / rowSums(C), a$X[, 5], method = "spearman"), 0.85)
  h <- simulate_grace(d, n = 200, p = 60, scenario = "zi30half", seed = 4); expect_identical(h$y, s$y); expect_identical(h$X_counts, C); expect_equal(h$X, log(C + 0.5) - rowMeans(log(C + 0.5)))
})

test_that("correlated communities, the co-occurrence graph and the data without signal", {
  d <- make_sim_design(p_max = 100); g <- sim_groups(d, 100); s <- simulate_grace(d, n = 2000, p = 100, overlap = "cooc", scenario = "mod", seed = 2); W <- s$W_x
  expect_true(isSymmetric(W) && all(diag(W) == 0) && all(W >= 0)); expect_true(all(rowSums(W > 0) >= 5)); expect_true(all(W[18:23, 18:23][upper.tri(diag(6))] > 0.3))
  expect_identical(W, cooccurrence_graph(exp(s$X)[1:1000, ])); expect_equal(sort(unique(lengths(g$groups[g$true]))), 6); expect_equal(anyDuplicated(unlist(g$groups)), 0)
  R <- cor(s$X)[18:23, 18:23]; expect_equal(mean(R[upper.tri(R)]), 0.6, tolerance = 0.08); b <- s$beta_true
  l <- simulate_grace(d, n = 2000, p = 100, overlap = "low", scenario = "mod", seed = 2); expect_identical(l$y, s$y); expect_identical(l$X, s$X)
  expect_equal(var(drop(s$X %*% b)) / s$sigma_y^2, 5, tolerance = 0.12)
  z <- simulate_grace(d, n = 2000, p = 100, seed = 2, snr = 0); expect_true(all(z$beta_true == 0)); expect_lt(max(abs(cor(z$X, z$y))), 0.12)
})

test_that("group probabilities count draws in which a member is relevant", {
  f <- list(kappa_draws = rbind(c(0.1, 0.9, 0.9), c(0.9, 0.2, 0.9), c(0.9, 0.9, 0.9), c(0.1, 0.1, 0.9)))
  expect_equal(group_probability(f, list(1:2, 3, 1)), c(0.75, 0, 0.5))
})

test_that("GRACE without a graph needs no graph, respects the constraint and finds the taxa", {
  d <- make_sim_design(p_max = 60); s <- simulate_grace(d, n = 400, p = 60, seed = 1); X <- as.matrix(s$dat1[, -1])
  f <- grace(X, s$dat1$y, s$W_x, prior = "none", n_iter = 4000, burn = 1000, thin = 3, seed = 2)
  g <- grace(X, s$dat1$y, matrix(0, 60, 60), prior = "none", n_iter = 4000, burn = 1000, thin = 3, seed = 2)
  expect_identical(f$beta, g$beta); expect_equal(nrow(f$edges), 0); expect_lt(max(abs(rowSums(f$beta))), 0.05)
  expect_gt(mcc(f$selected, s$beta_true != 0), 0.8)
})
