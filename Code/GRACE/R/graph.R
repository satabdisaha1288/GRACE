#' Check and tidy a candidate graph
#'
#' Symmetrises the matrix, zeroes the diagonal, and drops names.
#' @param W p x p non-negative weight matrix.
#' @return A symmetric matrix with zero diagonal.
#' @export
as_graph <- function(W) {
  W <- unname(as.matrix(W))
  if (nrow(W) != ncol(W)) stop("W must be square.")
  if (anyNA(W) || any(W < 0)) stop("W must be non-negative with no missing values.")
  W <- (W + t(W)) / 2
  diag(W) <- 0
  W
}

#' Connected components of a graph
#' @param W p x p weight matrix.
#' @return Integer vector of component labels.
#' @export
graph_components <- function(W) {
  g <- igraph::graph_from_adjacency_matrix(as_graph(W) > 0, mode = "undirected")
  as.integer(igraph::components(g)$membership)
}

#' Join the pieces of a disconnected graph
#'
#' The intrinsic CAR prior with the single constraint sum(psi) = 0 needs a connected
#' candidate graph. This adds the smallest number of bridging edges that connects it:
#' the maximum spanning tree across components under a similarity matrix.
#' This is a modelling choice, so it is never applied silently.
#'
#' @param W p x p candidate graph.
#' @param S p x p similarity used to choose the bridges (larger = closer), for example the
#'   phylogenetic covariance.
#' @param weight Weight given to each bridge. Default: the smallest positive weight in W.
#' @return W with bridges added; attribute "bridges" lists them.
#' @export
connect_graph <- function(W, S, weight = NULL) {
  W <- as_graph(W)
  S <- as.matrix(S)
  stopifnot(all(dim(S) == dim(W)))
  if (is.null(weight)) weight <- min(W[W > 0])
  comp <- graph_components(W)
  bridges <- NULL
  while (length(unique(comp)) > 1) {
    cand <- S
    cand[outer(comp, comp, "==")] <- -Inf
    k <- arrayInd(which.max(cand), dim(cand))
    W[k[1], k[2]] <- W[k[2], k[1]] <- weight
    bridges <- rbind(bridges, data.frame(j = min(k), k = max(k), weight = weight))
    comp[comp == comp[k[2]]] <- comp[k[1]]
  }
  attr(W, "bridges") <- bridges
  W
}

# Louvain gives different answers from run to run. Keep the partition with the highest
# modularity over several runs from a fixed seed, and leave the caller's random stream alone.
louvain_fixed <- function(W, runs = 20, seed = 1) {
  old <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv())
  on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv())
          else assign(".Random.seed", old, envir = globalenv()))
  set.seed(seed)
  g <- igraph::graph_from_adjacency_matrix(W, mode = "undirected", weighted = TRUE, diag = FALSE)
  if (igraph::ecount(g) == 0) return(seq_len(nrow(W)))
  fits <- lapply(seq_len(runs), function(i) igraph::cluster_louvain(g))
  as.integer(igraph::membership(fits[[which.max(vapply(fits, igraph::modularity, 0))]]))
}

#' Preliminary communities of the supplied graph
#'
#' Louvain on the edges at or above the 25th percentile of positive weights, with isolated
#' nodes given their own label. Used only by the moderate edge prior.
#' @param W p x p candidate graph.
#' @param drop Quantile of positive weights below which edges are ignored.
#' @return Integer vector of labels.
#' @export
observed_communities <- function(W, drop = 0.25) {
  W <- as_graph(W)
  if (!any(W > 0)) return(rep(1L, nrow(W)))
  W[W < stats::quantile(W[upper.tri(W) & W > 0], drop)] <- 0
  louvain_fixed(W)
}

#' Scaled Beta2 hyperparameters for every candidate edge
#'
#' The edge prior sets how much the supplied graph is trusted. `q = 2.1` and `kappa = (q - 1) / alpha * mean` throughout.
#' * `strong`: supplied edges alpha 10, mean W. Pairs that the graph leaves out are fixed at zero.
#' * `moderate`: supplied edges alpha 5, mean 0.5 W within a preliminary community, and alpha 1, mean 2 W between communities. The pairs that
#'   the graph leaves out have alpha 0.5 and together half the total mean of the supplied edges.
#' * `weak`: supplied edges alpha 0.75, mean 0.3 W. The pairs that the graph leaves out have alpha 0.5 and together the same total mean as the
#'   supplied edges.
#' * `weak_dense`: as `weak`, but the pairs that the graph leaves out share a total mean of 2 x median weight.
#' * `uninformative`: every pair has alpha 0.5 and the same mean; together they have the total prior mean of `weak`. The supplied graph has no influence on where the edges are.
#' * `fixed`: the supplied weights are taken as given (alpha = q = 1e5: each weight stays within about 1 percent of W). For comparison only.
#'
#' @param W p x p candidate graph.
#' @param prior One of the names above.
#' @param comm Community labels for `moderate`; computed if NULL.
#' @param q Tail parameter.
#' @return Data frame with one row per candidate edge: j < k, alpha, q, kappa, mean, observed.
#' @export
edge_prior <- function(W, prior = c("moderate", "strong", "weak", "weak_dense", "fixed", "uninformative"),
                       comm = NULL, q = 2.1) {
  prior <- match.arg(prior)
  W <- as_graph(W)
  p <- nrow(W)
  idx <- which(upper.tri(W), arr.ind = TRUE)
  w <- W[idx]
  obs <- w > 0
  med <- stats::median(w[obs])
  if (prior == "fixed") {
    alpha <- rep(1e5, length(w)); q <- 1e5; mean <- w
  } else if (prior == "strong") {
    alpha <- rep(10, length(w)); mean <- w
  } else if (prior == "moderate") {
    if (is.null(comm)) comm <- observed_communities(W)
    same <- comm[idx[, 1]] == comm[idx[, 2]]
    alpha <- ifelse(same, 5, 1); mean <- ifelse(same, 0.5, 2) * w
  } else {
    alpha <- rep(0.75, length(w)); mean <- 0.3 * w
  }
  if (prior == "uninformative")                       # total prior mean of `weak`: 0.3 W for the supplied edges and the same again for all other pairs
    return(data.frame(j = idx[, 1], k = idx[, 2], alpha = 0.5, q = q, kappa = (q - 1) / 0.5 * 0.6 * sum(w) / length(w), mean = 0.6 * sum(w) / length(w), observed = obs))
  # total prior mean shared by the pairs that the graph leaves out
  left_out <- switch(prior, fixed = 0, strong = 0, moderate = 0.5 * sum(mean), weak = sum(mean), weak_dense = 2 * med)
  keep <- if (left_out > 0) rep(TRUE, length(w)) else obs
  alpha[!obs] <- 0.5; mean[!obs] <- left_out / max(sum(!obs), 1)
  data.frame(j = idx[keep, 1], k = idx[keep, 2], alpha = alpha[keep], q = q,
             kappa = (q - 1) / alpha[keep] * mean[keep], mean = mean[keep],
             observed = obs[keep])
}
