#' Co-occurrence graph
#'
#' Similarity of two taxa: Spearman correlation of their shares of the reads over the samples. All zeros of a taxon are one tied rank, so two rare taxa are not similar only because
#' both are mostly absent. Every taxon is linked to its k most similar taxa, symmetrised by the maximum; the weight is the correlation. No outcome is used.
#' @param counts Counts or relative abundances, one row per sample.
#' @param k Neighbours of each taxon.
#' @return Symmetric weight matrix. `taxon_similarity` returns the full correlation matrix.
#' @export
cooccurrence_graph <- function(counts, k = 5) {
  S <- taxon_similarity(counts); diag(S) <- -Inf; p <- ncol(S); W <- matrix(0, p, p, dimnames = dimnames(S))
  for (i in seq_len(p)) { j <- order(S[i, ], decreasing = TRUE)[seq_len(k)]; W[i, j] <- pmax(S[i, j], 0) }
  pmax(W, t(W))
}
#' @rdname cooccurrence_graph
#' @export
taxon_similarity <- function(counts) { S <- suppressWarnings(stats::cor(counts / rowSums(counts), method = "spearman")); S[is.na(S)] <- 0; S }

#' Group-level probabilities
#'
#' Probability that at least one member of a group is relevant: 1 - kappa >= 0.5 for some member in the same posterior draw.
#' @param fit A [grace()] fit.
#' @param groups List of column numbers.
#' @return One probability per group.
#' @export
group_probability <- function(fit, groups) { R <- 1 - fit$kappa_draws >= 0.5; vapply(groups, function(j) mean(rowSums(R[, j, drop = FALSE]) > 0), 0) }
