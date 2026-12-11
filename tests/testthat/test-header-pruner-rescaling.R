# MkPrime::Pruner on a character whose likelihood is below 1e-308 (#535):
# a persistent, incrementally updated Pruner must stay finite through
# topology changes, reallocations and checkpoint / reject round trips, and
# agree bit for bit with the one-shot MkPrime::log_likelihood().

.AsPhylo <- function(x, nTip) {
  structure(
    list(
      edge = cbind(x$parent, x$child), edge.length = x$edge_length,
      Nnode = max(x$parent) - nTip, tip.label = paste0("t", seq_len(nTip))
    ),
    class = "phylo"
  )
}

# Per-character log-likelihoods by JC(k) pruning with every node
# renormalised, averaged over rate multipliers `rates`.
.LogSpaceJc <- function(x, states, k, rates) {
  tree <- Postorder(.AsPhylo(x, nrow(states)))
  nTip <- nrow(states)
  nNode <- max(tree$edge)
  catLL <- vapply(rates, function(rate) {
    cl <- rep(list(matrix(1, ncol(states), k)), nNode)
    for (i in seq_len(nTip)) {
      cl[[i]][] <- 0
      cl[[i]][cbind(seq_len(ncol(states)), states[i, ] + 1L)] <- 1
    }
    logS <- matrix(0, nNode, ncol(states))
    for (e in seq_len(nrow(tree$edge))) {
      p <- tree$edge[e, 1]
      ch <- tree$edge[e, 2]
      decay <- exp(-k * tree$edge.length[e] * rate / (k - 1))
      pt <- matrix((1 - decay) / k, k, k) + diag(decay, k)
      cl[[p]] <- cl[[p]] * (cl[[ch]] %*% pt)
      m <- apply(cl[[p]], 1, max)
      cl[[p]] <- cl[[p]] / m
      logS[p, ] <- logS[p, ] + logS[ch, ] + log(m)
    }
    root <- nTip + 1L
    log(rowMeans(cl[[root]])) + logS[root, ]
  }, numeric(ncol(states)))
  catLL <- matrix(catLL, ncol = length(rates))
  mx <- apply(catLL, 1, max)
  # Return:
  mx + log(rowMeans(exp(catLL - mx)))
}

# The (tree, rates) that header_pruner_trace() evaluates at each step.
.ProposedStates <- function(tree, rates, steps) {
  cur <- list(tree = tree, rates = rates)
  lapply(steps, function(step) {
    new <- cur
    if (!is.null(step[["parent"]])) {
      new$tree <- step[c("parent", "child", "edge_length")]
    }
    if (!is.null(step[["edge"]])) {
      new$tree$edge_length[step[["edge"]]] <- step[["length"]]
    }
    if (!is.null(step[["rates"]])) new$rates <- step[["rates"]]
    if (step[["accept"]]) cur <<- new
    new
  })
}

test_that("a persistent Pruner stays finite and exact below 1e-308 (#535)", {
  nTip <- 400L
  k <- 10L
  set.seed(535)
  tree <- Preorder(PectinateTree(nTip))
  tree$edge.length <- rexp(nrow(tree$edge))
  states <- cbind(
    sample(0:(k - 1L), nTip, replace = TRUE),
    rep(0:1, each = nTip / 2)
  )
  storage.mode(states) <- "integer"
  tr0 <- list(parent = tree$edge[, 1], child = tree$edge[, 2],
              edge_length = tree$edge.length)

  # Swap the tips at either end of the caterpillar: new topology, same
  # node count, same edge positions.
  swapped <- tr0
  swapped$child[match(c(1L, nTip), tr0$child)] <- c(nTip, 1L)
  # Collapse an internal edge: one node fewer, so the Pruner reallocates.
  collapsed <- CollapseNode(tree, nTip + 2L)
  collapsed <- list(parent = collapsed$edge[, 1],
                    child = collapsed$edge[, 2],
                    edge_length = collapsed$edge.length)
  deep <- which(tr0$child == nTip)  # every internal node lies above it
  # Two recomputed nodes; the scaled subtree beneath them is reused.
  shallow <- which(tr0$child == 2L)
  Shallow <- function(len) list(edge = shallow, length = len, accept = TRUE)

  steps <- list(
    list(edge = deep, length = 3, accept = FALSE), Shallow(0.3),
    c(swapped, accept = FALSE), Shallow(0.4),
    c(collapsed, accept = FALSE), Shallow(0.5),
    c(swapped, accept = TRUE),
    list(rates = c(0.5, 1.5), accept = FALSE), Shallow(0.6),
    list(rates = c(0.5, 1.5), accept = TRUE),
    list(edge = deep, length = 0.05, accept = FALSE), Shallow(0.7),
    list(edge = deep, length = 0.05, accept = TRUE),
    c(tr0, accept = FALSE), Shallow(0.8)
  )
  trace <- header_pruner_trace("jc", states, k, 0L, 0, 0, 1, tr0, steps)

  ref <- vapply(.ProposedStates(tr0, 1, steps), function(s) {
    .LogSpaceJc(s$tree, states, k, s$rates)
  }, numeric(ncol(states)))
  # Below the smallest subnormal, log(2^-1074): unscaled, it would be -Inf
  expect_true(all(ref[1, ] < -1074 * log(2)))
  expect_equal(trace$initial, sum(.LogSpaceJc(tr0, states, k, 1)),
               tolerance = 1e-10)
  expect_equal(trace$cached, colSums(ref), tolerance = 1e-10)
  isShallow <- vapply(steps, function(s) identical(s[["edge"]], shallow), TRUE)
  expect_equal(trace$recomputed[isShallow] <= 2, rep(TRUE, 6))
  # EvoTempo checks its cached likelihood against a one-shot call bitwise
  expect_identical(trace$cached, trace$fresh)
  rejected <- !is.na(trace$after_reject)
  expect_identical(trace$after_reject[rejected], trace$before[rejected])
})
