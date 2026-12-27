#' Matthews correlation coefficient
#' @param pred,truth Logical vectors.
#' @return MCC, or 0 when it is undefined because one class is empty.
#' @export
mcc <- function(pred, truth) {
  TP <- as.numeric(sum(pred & truth)); FP <- as.numeric(sum(pred & !truth))
  FN <- as.numeric(sum(!pred & truth)); TN <- as.numeric(sum(!pred & !truth))
  den <- sqrt((TP + FP) * (TP + FN) * (TN + FP) * (TN + FN))
  if (den == 0) 0 else (TP * TN - FP * FN) / den
}

#' Prediction, estimation and selection metrics
#'
#' One definition for every method, so that all are on the same scale.
#' @param y_test,y_pred Observed and predicted responses in the test set.
#' @param beta_hat,beta_true Coefficients on the original scale of X.
#' @param selected Logical vector of selected features.
#' @return One-row data frame. `est_error` is the L2 norm of beta_hat - beta_true;
#'   `est_rmse` is the same error divided by sqrt(p).
#' @export
regression_metrics <- function(y_test, y_pred, beta_hat = NULL, beta_true = NULL, selected) {
  stopifnot(length(y_test) == length(y_pred))
  out <- data.frame(rmse = sqrt(mean((y_test - y_pred)^2)), n_selected = sum(selected))
  if (!is.null(beta_true)) {
    truth <- beta_true != 0
    err <- sum((beta_hat - beta_true)^2)
    out <- cbind(out, data.frame(
      est_error = sqrt(err), est_rmse = sqrt(err / length(beta_true)), mcc = mcc(selected, truth),
      TP = sum(selected & truth), FP = sum(selected & !truth),
      FN = sum(!selected & truth), TN = sum(!selected & !truth)))
  }
  out
}

#' Adjusted Rand index of two partitions
#'
#' Also defined when every item is a group of its own, as in a graph without edges (the index is then 0, or 1 if the partitions agree).
#' @param a,b Group labels of the same items.
#' @return The index.
#' @export
adjusted_rand <- function(a, b) {
  stopifnot(length(a) == length(b))
  pairs <- function(n) sum(n * (n - 1) / 2)
  A <- pairs(table(a)); B <- pairs(table(b)); both <- pairs(table(a, b)); all <- pairs(length(a))
  expected <- A * B / all; largest <- (A + B) / 2
  if (largest == expected) 1 else (both - expected) / (largest - expected)
}

#' Graph recovery metrics
#'
#' The target is the set of pairs inside the same true signal block.
#' @param P Symmetric matrix of edge probabilities or scores in \eqn{[0, 1]}.
#' @param blocks List of index vectors, one per true block.
#' @param W_true True outcome graph; its edges above `true_cut` define the true communities.
#' @param cut Cutoff for the binary graph in `n_edges`, `edge_mcc` and `ari`.
#' @param cuts Cutoffs tried for `edge_mcc_best`, the largest MCC over these cutoffs; `best_cut` is where it occurs. The true blocks are used
#'   to choose it, so it measures how well the probabilities can separate the blocks, not the error of a graph drawn without knowing them.
#' @param true_cut Cutoff on W_true for the community comparison.
#' @return One-row data frame. The adjusted Rand index compares the communities of the true graph with those of the graph at the fixed cutoff `cut` (`ari`), of the graph
#'   whose MCC is `edge_mcc_best` (`ari_same_cut`), and the largest value over the cutoffs (`ari_best`).
#' @export
graph_metrics <- function(P, blocks = list(18:23, 40:45), W_true = NULL, cut = 0.5,
                          true_cut = 0.5, cuts = seq(0.05, 0.95, 0.05)) {
  p <- nrow(P); ut <- upper.tri(P)
  lab <- matrix(0L, p, p)
  for (b in seq_along(blocks)) lab[blocks[[b]], blocks[[b]]] <- 1L
  truth <- lab[ut] == 1L; score <- P[ut]
  A <- P >= cut & P > 0
  by_cut <- vapply(cuts, function(k) mcc(score >= k, truth), 0)
  out <- data.frame(
    pip_block = mean(score[truth]), pip_cross = mean(score[!truth]), n_edges = sum(A[ut]),
    edge_mcc = mcc(A[ut], truth), edge_mcc_best = max(by_cut), best_cut = cuts[which.max(by_cut)],
    auroc = PRROC::roc.curve(score[truth], score[!truth])$auc,
    aupr = PRROC::pr.curve(score[truth], score[!truth])$auc.davis.goadrich)
  if (!is.null(W_true)) {
    true_groups <- louvain_fixed((W_true > true_cut) * 1); ari_at <- function(k) adjusted_rand(true_groups, louvain_fixed(P * (P >= k & P > 0)))
    out$ari <- ari_at(cut); out$ari_same_cut <- ari_at(out$best_cut); out$ari_best <- max(vapply(cuts, ari_at, 0))
  }
  out
}
