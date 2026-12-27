# What does the outcome teach about the graph? Recovery of the outcome-relevant modules.
#
# Setting: 100 taxa, no zero inflation, signal-to-noise ratio 5, 200 training samples.
# GRACE is fitted with the weak edge prior, which lets the outcome change the supplied graph most. The learned graph
# is compared with the two true modules (taxa 18-23 and 40-45), and so is the supplied graph on its own.
#
# Run from the main folder of the repository:
#   Rscript Code/Run-Sampler-Graph-Results.R              1 replicate, one fit at a time
#   Rscript Code/Run-Sampler-Graph-Results.R 10 4         10 replicates, 4 fits side by side

library(GRACE)

args  <- as.integer(commandArgs(trailingOnly = TRUE))
n_rep <- if (length(args) >= 1) args[1] else 1
cores <- if (length(args) >= 2 && .Platform$OS.type == "unix") args[2] else 1

p      <- 100
snr    <- 5
graphs <- c(high = "High overlap", hub = "Hub", low = "Low overlap")
design <- make_sim_design()

# ---- one data set, one fit ----------------------------------------------------------------------
fit_one <- function(rep, graph) {
  sim <- simulate_grace(design, n = 400, p = p, overlap = graph, scenario = "clr", seed = p * 1e6 + rep * 1e3, snr = snr)
  fit <- grace(as.matrix(sim$dat1[, -1]), sim$dat1$y, W = sim$W_x, prior = "weak",
               n_iter = 40000, burn = 20000, thin = 10, chains = 2, seed = 629000 + rep,
               edge_blocks = 20, interweave = TRUE, slow_modes = 60)

  # learned: posterior probability that an edge is present and that both of its taxa are relevant to the outcome
  learned  <- pip_matrix(fit, type = "relevant")
  supplied <- as_graph(sim$W_x) / max(sim$W_x)
  one <- function(P, which) {
    g <- graph_metrics(P, blocks = design$blocks, W_true = sim$W_xy)
    data.frame(replicate = rep, graph = graph, which = which,
               mcc_best_cutoff = g$edge_mcc_best, best_cutoff = g$best_cut, ari_same_cutoff = g$ari_same_cut,
               auroc = g$auroc, aupr = g$aupr)
  }
  message(sprintf("replicate %d, graph %-4s finished (%.1f min)", rep, graph, fit$seconds / 60))
  list(metrics = cbind(rbind(one(supplied, "supplied"), one(learned, "learned")),
                       largest_rhat = max(fit$diagnostics$beta[, "rhat"]), minutes = fit$seconds / 60),
       supplied = supplied, learned = learned)
}

jobs <- expand.grid(graph = names(graphs), replicate = seq_len(n_rep), stringsAsFactors = FALSE)
fits <- parallel::mclapply(seq_len(nrow(jobs)), function(i) fit_one(jobs$replicate[i], jobs$graph[i]),
                           mc.cores = cores, mc.preschedule = FALSE)
failed <- vapply(fits, inherits, logical(1), "try-error")
if (any(failed)) stop("A fit failed: ", fits[[which(failed)[1]]])
results <- do.call(rbind, lapply(fits, `[[`, "metrics"))

# ---- results ------------------------------------------------------------------------------------
dir.create("Results", showWarnings = FALSE)
write.csv(results, file.path("Results", "graph_results.csv"), row.names = FALSE)
means <- aggregate(results[c("mcc_best_cutoff", "ari_same_cutoff", "auroc", "aupr")], results[c("which", "graph")], mean)
means <- means[order(match(means$graph, names(graphs)), means$which == "learned"), c(2, 1, 3:6)]
cat("\nRecovery of the two modules, means over", n_rep, "replicate(s)\n")
print(means, digits = 2, row.names = FALSE)
cat("The MCC is taken at the cutoff that separates the true modules best, so it is not the error of a graph drawn without knowing them.\n")
if (max(results$largest_rhat) > 1.1) cat("Some fits have an R-hat above 1.1: use longer chains for them.\n")

# ---- figure: supplied and learned graphs of replicate 1 -------------------------------------------
# Supplied: edge weights divided by the largest weight. Learned: posterior probability of a relevant edge.
shade <- grey(seq(1, 0, length.out = 101))
ticks <- c(1, 25, 50, 75, 100)
png(file.path("Results", "graph_results.png"), width = 7.2, height = 4.9, units = "in", res = 300)
layout(rbind(c(1:3, 7), c(4:6, 7)), widths = c(1, 1, 1, 0.42))
par(mar = c(3.4, 3.6, 2.6, 0.4), mgp = c(2.2, 0.6, 0), las = 1, tcl = -0.3, pty = "s")
for (w in c("supplied", "learned")) for (g in names(graphs)) {
  k <- which(jobs$graph == g & jobs$replicate == 1)
  image(1:p, 1:p, fits[[k]][[w]], zlim = c(0, 1), col = shade, useRaster = TRUE, axes = FALSE, xlab = "Taxon", ylab = "Taxon")
  axis(1, ticks); axis(2, ticks); box()
  for (b in design$blocks) rect(min(b) - 1.5, min(b) - 1.5, max(b) + 1.5, max(b) + 1.5, border = "#D55E00", lwd = 1.5)   # true modules
  best <- with(fits[[k]]$metrics, mcc_best_cutoff[which == w])
  mtext(sprintf("%s\n%s graph, MCC %.2f", graphs[[g]], w, best), side = 3, adj = 0, line = 0.4, cex = 0.68)
}
par(mar = c(9, 0.8, 9, 3.2), pty = "m")
image(1, seq(0, 1, 0.01), matrix(seq(0, 1, 0.01), 1), col = shade, axes = FALSE, xlab = "", ylab = ""); axis(4); box()
mtext("Weight or\nprobability", side = 3, adj = 0, line = 0.6, cex = 0.68)
invisible(dev.off())
cat("Written: Results/graph_results.csv and Results/graph_results.png\n")
