# Data generator for the simulation study.

#' True outcome graph and coefficient scales
#'
#' Two signal modules (taxa 18-23 and 40-45) are densely connected, and all other weights decay quickly with the distance between labels. The log
#' coefficient scales psi are one draw from the intrinsic Gaussian field on this graph; the draw is stored in the package, so the true
#' coefficients are the same on every computer.
#' @param p_max Largest p that will be simulated (at most 300).
#' @return List with the true graph `W_xy`, `psi` and the two `blocks`.
#' @export
make_sim_design <- function(p_max = 300) {
  stopifnot(p_max >= 45, p_max <= 300)
  blocks <- list(18:23, 40:45)
  psi <- readRDS(system.file("extdata", "psi_p300.rds", package = "GRACE"))[seq_len(p_max)]
  list(W_xy = outcome_graph(p_max, blocks), psi = psi, blocks = blocks, p_max = p_max)
}

outcome_graph <- function(p, blocks) {
  D <- abs(outer(seq_len(p), seq_len(p), "-"))
  W <- exp(-2 * D)
  for (b in blocks) W[b, b] <- exp(-0.05 * D[b, b])
  diag(W) <- 0
  W[W < 1e-6] <- 0
  W
}

#' Supplied graphs: high overlap, low overlap and hub structure
#'
#' `high` and `low` are the true outcome graph with some node labels exchanged: in every six-taxon signal module, `6 - keep` taxa change places
#' with irrelevant taxa. They have the same weights, density and degrees as the true graph and differ only in how many members of each module are
#' relevant to the outcome. `hub` is a distortion of the true graph around high-degree nodes: half of the edges are dropped, 40 percent of the nodes
#' become hubs that receive new edges with weights drawn from the existing ones, and half of the weights are multiplied by log-normal noise (sd 1.2).
#' @param design Output of [make_sim_design()].
#' @param p Number of features.
#' @param keep Members of each module that stay correct in `high` and `low`.
#' @param seed Seed for the exchanged taxa. They come from the first 100, so the graphs are nested in p.
#' @param hub_seed Seed for the hub graph.
#' @return Named list of p x p weight matrices.
#' @export
supplied_graphs <- function(design, p, keep = c(high = 5, low = 1), seed = 2026, hub_seed = 123) {
  W <- design$W_xy[seq_len(p), seq_len(p)]
  state <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv())
  on.exit(if (is.null(state)) rm(".Random.seed", envir = globalenv()) else assign(".Random.seed", state, envir = globalenv()))
  set.seed(seed)
  leave <- lapply(design$blocks, sample)
  picked <- sample(setdiff(seq_len(min(p, 100)), unlist(design$blocks)), length(unlist(design$blocks))); n1 <- length(design$blocks[[1]])
  enter <- list(picked[seq_len(n1)], picked[-seq_len(n1)])
  G <- lapply(keep, function(k) {                    # a lower overlap exchanges the same taxa and more
    perm <- seq_len(p)
    for (b in seq_along(design$blocks)) { r <- length(leave[[b]]) - k
      if (r > 0) { out <- leave[[b]][seq_len(r)]; inn <- enter[[b]][seq_len(r)]; perm[out] <- inn; perm[inn] <- out } }
    W[perm, perm]
  })
  G$hub <- hub_graph(outcome_graph(600, design$blocks), hub_seed)[seq_len(p), seq_len(p)]
  G
}

# Built on 600 nodes and then cut to p, so the graphs are nested in p.
hub_graph <- function(W, seed, hub_frac = 0.40, add_per_hub = 40, drop_prop = 0.50, jitter_sdlog = 1.2) {
  set.seed(seed)
  g <- igraph::graph_from_adjacency_matrix(W, mode = "undirected", weighted = TRUE, diag = FALSE)
  g <- igraph::delete_edges(g, sample(igraph::E(g), round(drop_prop * igraph::ecount(g))))
  p <- nrow(W); hubs <- sample(p, round(hub_frac * p)); pool <- igraph::E(g)$weight
  for (h in hubs) {
    cand <- as.integer(igraph::neighbors(igraph::complementer(g, loops = FALSE), h, mode = "out"))
    k <- min(add_per_hub, length(cand)); if (!k) next
    to <- sample(cand, k); w <- sample(pool, k, replace = TRUE)
    g <- igraph::add_edges(g, c(rbind(rep(h, k), to)), attr = list(weight = w)); pool <- c(pool, w)
  }
  w <- igraph::E(g)$weight; i <- sample(length(w), round(0.5 * length(w)))
  w[i] <- w[i] * exp(stats::rnorm(length(i), 0, jitter_sdlog)); igraph::E(g)$weight <- w
  as_graph(igraph::as_adjacency_matrix(g, attr = "weight", sparse = FALSE))
}

#' Groups of six taxa in the simulations
#'
#' The two signal modules and all other taxa in consecutive groups of six (the last one can be smaller; groups below three are dropped). In the scenarios with correlated
#' communities, every second irrelevant group is a correlated community, like the two signal modules.
#' @param design Output of [make_sim_design()].
#' @param p Number of features.
#' @return List with `groups` (column numbers), `true` (is it a signal module?) and `correlated`.
#' @export
sim_groups <- function(design, p) {
  rest <- setdiff(seq_len(p), unlist(design$blocks)); g <- split(rest, cumsum(c(TRUE, diff(rest) != 1)))                       # runs of neighbouring taxa
  g <- unlist(lapply(g, function(r) split(r, ceiling(seq_along(r) / 6))), recursive = FALSE, use.names = FALSE); g <- g[lengths(g) >= 3]
  list(groups = c(design$blocks, g), true = rep(c(TRUE, FALSE), c(length(design$blocks), length(g))), correlated = c(rep(TRUE, length(design$blocks)), seq_along(g) %% 2 == 1))
}

#' Simulate one data set
#'
#' X, y and the coefficients do not depend on `overlap`, so all supplied graphs are compared on the same data. The same seed gives the same data on every computer (up to rounding).
#'
#' Scenarios. "clr": no count noise. "zi10" to "zi40": counts with 10 to 40 percent zeros. "mod" and "modzi20": the same two, but the taxa of a community are correlated (0.6): the
#' two signal modules and every second one of the other groups of six ([sim_groups()]). The input of the methods is then
#' the log composition ("clr", "mod") or, for counts, the calibrated log composition ([calibrate_counts()], parameters from the training half). With the ending "half" (e.g. "zi20half")
#' it is the CLR of the counts + 0.5, and with "pc" the sample-specific pseudocount that uses the true overdispersion.
#' With "mix" in front ("mixclr", "mixzi20") the coefficients have the same sizes, but both signal modules have three positive and three negative ones
#' (18-23: + - + - + -, 40-45: - - + + - +), so that the sign of a coefficient does not tell the module. X and the counts are the same as without "mix".
#' @param design Output of [make_sim_design()].
#' @param n,p Sample size (train + test) and number of features.
#' @param overlap Supplied graph: "high", "low", "hub", or "cooc": the co-occurrence graph of the training half ([cooccurrence_graph()]).
#' @param scenario See above.
#' @param seed Seed.
#' @param snr Signal-to-noise ratio Var(X beta) / Var(error). 0: no taxon matters, with the error variance of ratio 5.
#' @param signal Multiplier of the effect sizes.
#' @param rho Correlation inside the correlated communities.
#' @return List with y, X (input of the methods), X_counts, beta_true, W_xy (true graph), W_x (supplied graph),
#'   sigma_y, theta (overdispersion: true, and as learned), and dat1/dat2 (first and second half: train and test).
#' @export
simulate_grace <- function(design, n = 400, p = 100, overlap = "high", scenario = "clr", seed = 1, snr = 5, signal = 0.5, rho = 0.6) {
  input <- if (grepl("half$", scenario)) "half" else if (grepl("pc$", scenario)) "pseudocount" else "calibrated"
  mixed <- grepl("^mix", scenario); base <- sub("^mix", "", sub("(half|pc)$", "", scenario)); modules <- grepl("^mod", base); counts_from <- sub("^mod$", "clr", sub("^modzi", "zi", base))
  zi <- list(clr = c(1.2e4, 1.2e5, 3000), zi40 = c(5000, 5e4, 450), zi30 = c(8000, 8e4, 600),
             zi20 = c(10000, 1e5, 1000), zi10 = c(15000, 1.5e5, 2500))[[counts_from]]
  if (is.null(zi)) stop("Unknown scenario: ", scenario)
  if (counts_from == "clr" && input != "calibrated") stop("The scenario without count noise has only one input.")
  stopifnot(p <= design$p_max, overlap %in% c("high", "low", "hub", "cooc"), snr >= 0)
  G <- if (overlap != "cooc") supplied_graphs(design, p)
  set.seed(seed)
  lambda <- exp(design$psi)
  s1 <- design$blocks[[1]]; s2 <- design$blocks[[2]]; act <- c(s1, s2)
  beta <- numeric(p)
  beta[s1] <-  signal * c(2.18, 1.99, 2.12, 1.81, 1.86, 2.34) * lambda[s1]
  beta[s2] <- -signal * c(2.41, 1.65, 2.51, 1.95, 1.93, 1.85) * lambda[s2]
  beta[act] <- round(beta[act] - mean(beta[act]), 2)
  beta[max(act)] <- beta[max(act)] - sum(beta[act])
  if (mixed) { beta[act] <- abs(beta[act]) * c(1, -1, 1, -1, 1, -1, -1, -1, 1, 1, -1, 1); beta[max(act)] <- beta[max(act)] - sum(beta[act]) }

  Sigma <- 0.2^abs(outer(seq_len(p), seq_len(p), "-"))
  if (modules) { g <- sim_groups(design, p); in_module <- matrix(FALSE, p, p); for (j in g$groups[g$correlated]) in_module[j, j] <- TRUE
    Sigma <- (1 - rho) * diag(p) + rho * in_module }                                            # independent communities with one common correlation
  v <- sum((beta %*% Sigma) * beta); sigma_y <- sqrt(v / (if (snr > 0) snr else 5))              # sum(beta) = 0, so v is Var(X beta)
  if (snr == 0) beta <- numeric(p)
  # Cholesky factor, not MASS::mvrnorm(): that uses eigenvectors, whose signs depend on the processor, so the same seed would give other data on another kind of cluster node
  X_pos <- exp(matrix(stats::rnorm(n * p), n, p) %*% chol(Sigma))
  X_rel <- X_pos / rowSums(X_pos)
  X_log <- log(X_rel)

  # counts: negative binomial library sizes, Dirichlet-multinomial sampling, detection limit 5
  N <- stats::rnbinom(n, size = zi[2], mu = zi[1]) + 1L
  theta <- zi[3]
  counts <- t(vapply(seq_len(n), function(i) {
    cnt <- stats::rmultinom(1, N[i], gtools::rdirichlet(1, theta * X_rel[i, ]))
    cnt[cnt < 5L] <- 0L
    cnt[, 1]
  }, integer(p)))
  y <- drop(X_log %*% beta) + stats::rnorm(n, 0, sigma_y)

  half <- n / 2; tr <- seq_len(half); learned <- NA_real_; centre <- function(M) M - rowMeans(M)
  X <- if (counts_from == "clr") X_log else switch(input,
    calibrated = { cal <- calibrate_counts(counts, tr); learned <- cal$theta; cal$X },
    half = centre(log(counts + 0.5)),
    pseudocount = centre(log(counts + (N + theta + 1) / (2 * theta + 2))))
  dat <- data.frame(y = y, X = X)
  W_x <- if (overlap == "cooc") cooccurrence_graph((if (counts_from == "clr") X_rel else counts)[tr, ]) else G[[overlap]]
  list(n = n, p = p, y = y, X = X, X_counts = counts, beta_true = beta, W_xy = design$W_xy[seq_len(p), seq_len(p)], W_x = W_x,
       scenario = scenario, overlap = overlap, snr = snr, sigma_y = sigma_y, theta = c(true = theta, learned = learned), seed = seed, dat1 = dat[tr, ], dat2 = dat[(half + 1):n, ])
}
