# Diagnose mixing under empirical_geometric prior on a small fast dataset.
# Reports per-move acceptance rates so we can confirm whether the `mh_p`
# multiplicative move is the bottleneck.

suppressPackageStartupMessages({
  devtools::load_all(quiet = TRUE)
  library(ape)
})

set.seed(2026)

# Forward-simulate JC(k) characters down `tree`, parents before children.
# `k` is recycled over characters; the root state is uniform on 0..k-1 and
# `nodeStates = TRUE` also returns the states at every node (rows by node).
# Copied verbatim into data-raw scripts, which cannot source the test helpers.
.SimulateJC <- function(tree, nChar, k = 2L, nodeStates = FALSE) {
  tree <- TreeTools::Preorder(tree)
  edge <- tree$edge
  nTip <- length(tree$tip.label)
  k <- rep_len(as.integer(k), nChar)
  states <- matrix(0L, nTip + tree$Nnode, nChar)
  states[nTip + 1L, ] <- as.integer(floor(runif(nChar) * k))
  for (e in seq_len(nrow(edge))) {
    parent <- edge[e, 1]
    child <- edge[e, 2]
    pChange <- (1 - 1 / k) * (1 - exp(-k * tree$edge.length[e] / (k - 1)))
    change <- runif(nChar) < pChange
    shift <- 1L + as.integer(floor(runif(nChar) * (k - 1L)))
    states[child, ] <- ifelse(
      change, (states[parent, ] + shift) %% k, states[parent, ]
    )
  }
  rownames(states) <- c(tree$tip.label, rep("", tree$Nnode))
  # Return:
  if (nodeStates) states else states[seq_len(nTip), , drop = FALSE]
}

nTip <- 12L
nCharTotal <- 120L
true_tree <- rtree(nTip, tip.label = paste0("t", seq_len(nTip)))
true_tree$edge.length <- runif(nrow(true_tree$edge), 0.05, 0.25)
true_tree <- TreeTools::Preorder(true_tree)

kTrueAll <- sample(c(2L, 3L, 4L, 5L), nCharTotal, replace = TRUE,
                    prob = c(0.40, 0.30, 0.20, 0.10))
simMat <- matrix(NA_integer_, nTip, nCharTotal,
                   dimnames = list(true_tree$tip.label, NULL))
simMat[] <- .SimulateJC(true_tree, nCharTotal, k = kTrueAll)
variable <- apply(simMat, 2, function(x) length(unique(x)) > 1)
simMat <- simMat[, variable, drop = FALSE]
pd <- TreeTools::MatrixToPhyDat(simMat)
mkd <- MkPrimeData(pd)
start_tree <- TreeTools::NJTree(pd, edgeLengths = TRUE)

cat(sprintf("Variable characters: %d\n", ncol(simMat)))
cat("kObs distribution: "); print(table(mkd$kObs))

cat("\n=== Running empirical_geometric arm (long enough to develop ESS) ===\n")
set.seed(7)
t0 <- Sys.time()
res <- RunMkPrime(
  mkd, start_tree,
  model = MkPrimeModel(coding = "variable",
                        kPrimePrior = "empirical_geometric",
                        expSteps = sum(true_tree$edge.length)),
  mcmc = MkPrimeMCMC(nIter = 30000L, thin = 30L,
                     maxWarmup = 8000L, minWarmup = 8000L,
                     autoTune = FALSE,
                     nRuns = 2L, nChains = 2L,
                     progressFn = function(...) invisible())
)
cat(sprintf("Wall time: %s\n", format(Sys.time() - t0, digits = 3)))
saveRDS(res, "data-raw/diagnose_eg_res.rds")

cat("\n--- Per-move acceptance ---\n")
print(res$acceptance)

cat("\n--- p posterior ---\n")
pcols <- grep("^p$|^p_", colnames(res$samples), value = TRUE)
if (length(pcols)) {
  p_samples <- res$samples[, pcols[1], drop = TRUE]
  cat(sprintf("  mean=%.4f  sd=%.4f  range=[%.4f, %.4f]\n",
              mean(p_samples), sd(p_samples),
              min(p_samples), max(p_samples)))
} else {
  cat("  p column not found in samples\n")
}

cat("\n--- Convergence ---\n")
cat(sprintf("  Stop reason: %s\n", res$stop_reason %||% "(unknown)"))
if (!is.null(res$ess_min)) {
  cat(sprintf("  Min ESS: %.1f\n", res$ess_min))
}
cat(sprintf("  Samples kept: %d\n", nrow(res$samples)))
