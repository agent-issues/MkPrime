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

# Log-likelihood by JC(k) pruning with every node renormalised, averaged
# over rate multipliers `rates`.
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
  sum(mx + log(rowMeans(exp(catLL - mx))))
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

  # Swap two tips at opposite ends of the caterpillar: new topology,
  # same node count.
  swapped <- tr0
  swapped$child[match(c(1L, nTip), tr0$child)] <- c(nTip, 1L)
  # Collapse an internal edge: one node fewer, so the Pruner reallocates.
  collapsed <- CollapseNode(tree, nTip + 2L)
  collapsed <- list(parent = collapsed$edge[, 1],
                    child = collapsed$edge[, 2],
                    edge_length = collapsed$edge.length)
  deepEdge <- which(tr0$child == nTip)

  steps <- list(
    list(edge = deepEdge, length = 3, accept = FALSE),
    c(swapped, accept = FALSE),
    c(collapsed, accept = FALSE),
    c(swapped, accept = TRUE),
    list(rates = c(0.5, 1.5), accept = TRUE),
    list(edge = deepEdge, length = 0.05, accept = FALSE),
    list(edge = deepEdge, length = 0.05, accept = TRUE),
    c(tr0, accept = FALSE)
  )
  trace <- header_pruner_trace("jc", states, k, 0L, 0, 0, 1, tr0, steps)

  proposed <- list(
    replace(tr0, "edge_length", list(replace(tr0$edge_length, deepEdge, 3))),
    swapped, collapsed, swapped, swapped
  )
  final <- replace(swapped, "edge_length",
                   list(replace(swapped$edge_length, deepEdge, 0.05)))
  proposed <- c(proposed, list(final, final, tr0))
  rates <- rep(list(1, c(0.5, 1.5)), c(4, 4))
  ref <- mapply(.LogSpaceJc, proposed, rates = rates,
                MoreArgs = list(states = states, k = k))

  expect_true(all(ref < -745))  # the one-shot sum is below 1e-308
  expect_equal(trace$cached, ref, tolerance = 1e-10)
  # EvoTempo checks its cached likelihood against a one-shot call bitwise
  expect_identical(trace$cached, trace$fresh)
  rejected <- !is.na(trace$after_reject)
  expect_identical(trace$after_reject[rejected], trace$before[rejected])
})
