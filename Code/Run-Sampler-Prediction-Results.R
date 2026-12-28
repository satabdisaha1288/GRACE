# What is a supplied graph worth? Prediction, estimation and selection of taxa.
#
# Setting: 100 taxa, no zero inflation, signal-to-noise ratio 5, 200 training and 200 test samples.
# GRACE is fitted to the same data four times: with a graph that overlaps strongly with the outcome-relevant
# modules, with a hub graph, with a graph that hardly overlaps, and without a graph.
#
# Run from the main folder of the repository:
#   Rscript Code/Run-Sampler-Prediction-Results.R              3 replicates, one fit at a time
#   Rscript Code/Run-Sampler-Prediction-Results.R 10 4         10 replicates, 4 fits side by side

library(GRACE)

args  <- as.integer(commandArgs(trailingOnly = TRUE))
n_rep <- if (length(args) >= 1) args[1] else 3
cores <- if (length(args) >= 2 && .Platform$OS.type == "unix") args[2] else 1

p      <- 100
snr    <- 5
graphs <- c("high", "hub", "low", "none")
labels <- c(high = "High\noverlap", hub = "Hub\ngraph", low = "Low\noverlap", none = "No\ngraph")
design <- make_sim_design()          # true coefficients and the two outcome-relevant modules (taxa 18-23 and 40-45)

# ---- one data set, one fit ----------------------------------------------------------------------
fit_one <- function(rep, graph) {
  # The data depend on the seed only, so all four fits of a replicate use the same data.
  # These seeds give the data sets of the paper (replicates 1 to 30).
  sim <- simulate_grace(design, n = 400, p = p, overlap = if (graph == "none") "high" else graph,
                        scenario = "clr", seed = p * 1e6 + rep * 1e3, snr = snr)
  X_train <- as.matrix(sim$dat1[, -1]); y_train <- sim$dat1$y      # X: log relative abundances
  X_test  <- as.matrix(sim$dat2[, -1]); y_test  <- sim$dat2$y

  # prior = "strong" trusts the supplied graph most; prior = "none" is the same model without a graph
  fit <- grace(X_train, y_train, W = sim$W_x, prior = if (graph == "none") "none" else "strong",
               n_iter = 40000, burn = 20000, thin = 10, chains = 2, seed = 629000 + rep,
               edge_blocks = 20, interweave = TRUE, slow_modes = 60)

  m <- regression_metrics(y_test, predict(fit, X_test), fit$coefficients, sim$beta_true, fit$selected)
  data.frame(replicate = rep, graph = graph,
             prediction_error = m$rmse, estimation_error = m$est_error, selection_mcc = m$mcc,
             taxa_selected = m$n_selected, true_positives = m$TP, false_positives = m$FP,
             largest_rhat = max(fit$diagnostics$beta[, "rhat"]), minutes = fit$seconds / 60)
}

jobs    <- expand.grid(graph = graphs, replicate = seq_len(n_rep), stringsAsFactors = FALSE)
results <- parallel::mclapply(seq_len(nrow(jobs)), function(i) {
  r <- fit_one(jobs$replicate[i], jobs$graph[i])
  message(sprintf("replicate %d, graph %-4s: prediction error %.2f, estimation error %.2f, MCC %.2f (%.1f min)",
                  r$replicate, r$graph, r$prediction_error, r$estimation_error, r$selection_mcc, r$minutes))
  r
}, mc.cores = cores, mc.preschedule = FALSE)
failed <- vapply(results, inherits, logical(1), "try-error")
if (any(failed)) stop("A fit failed: ", results[[which(failed)[1]]])
results <- do.call(rbind, results)

# ---- results ------------------------------------------------------------------------------------
dir.create("Results", showWarnings = FALSE)
write.csv(results, file.path("Results", "prediction_results.csv"), row.names = FALSE)

measures <- c(prediction_error = "Prediction error", estimation_error = "Estimation error", selection_mcc = "MCC of selection")
means <- aggregate(results[names(measures)], results["graph"], mean)
means <- means[match(graphs, means$graph), ]
cat("\nMeans over", n_rep, "replicate(s)\n")
print(means, digits = 3, row.names = FALSE)
if (max(results$largest_rhat) > 1.1) cat("Some fits have an R-hat above 1.1: use longer chains for them.\n")

# ---- figure: every replicate (points, joined within a replicate) and the mean (black bar) ---------
png(file.path("Results", "prediction_results.png"), width = 7.2, height = 3.5, units = "in", res = 300)
par(mfrow = c(1, 3), oma = c(2, 0, 0, 0), mar = c(5, 4, 2, 0.6), mgp = c(2.5, 0.7, 0), las = 1, bty = "l", cex.axis = 0.95, cex.lab = 1.1)
for (v in names(measures)) {
  M <- tapply(results[[v]], list(results$replicate, results$graph), mean)[, graphs, drop = FALSE]
  r <- range(M); r <- r + c(-1, 1) * max(0.08 * diff(r), 0.01)
  plot(NA, xlim = c(0.5, 4.5), ylim = r, xaxt = "n", xlab = "", ylab = measures[[v]])
  axis(1, 1:4, labels[graphs], tick = FALSE, line = 0.7)
  digits <- if (v == "selection_mcc") "%.3f" else "%.2f"
  axis(1, 1:4, sprintf(digits, colMeans(M)), tick = FALSE, line = 2.4, font = 2)      # the means, as in the table of the README
  mtext("Mean", side = 1, line = 3.1, at = 0.45, adj = 1, cex = 0.63, font = 2)
  shift <- if (nrow(M) > 1) seq(-0.12, 0.12, length.out = nrow(M)) else 0      # a small shift, so that equal values stay visible
  for (i in seq_len(nrow(M))) lines(1:4 + shift[i], M[i, ], col = "grey75")
  points(rep(1:4, each = nrow(M)) + shift, M, pch = 21, bg = "grey60", col = "grey30", cex = 1.1)
  segments(1:4 - 0.3, colMeans(M), 1:4 + 0.3, colMeans(M), lwd = 3)
  mtext(if (v == "selection_mcc") "higher is better" else "lower is better", side = 3, adj = 0, line = 0.4, cex = 0.7, col = "grey30")
}
par(fig = c(0, 1, 0, 1), oma = rep(0, 4), mar = rep(0, 4), new = TRUE)      # one legend below the three panels
plot.new()
legend("bottomleft", "One replicate (the line joins fits to the same data)", bty = "n", cex = 1.1, inset = c(0.09, 0.01),
       seg.len = 2.2, lty = 1, col = "grey60", pch = 21, pt.bg = "grey60")
legend("bottomright", "Mean of the replicates", bty = "n", cex = 1.1, inset = c(0.09, 0.01), seg.len = 2.2, lty = 1, lwd = 3)
invisible(dev.off())
cat("Written: Results/prediction_results.csv and Results/prediction_results.png\n")
