# MkPrime::Pruner when a proposal reallocates its conditional likelihoods
# (a new number of rate categories, or of nodes): reject() must restore the
# state at checkpoint() (#662), and tip partials must survive (#663).

# `deep` is an edge below every internal node. `ladder` holds the other tips'
# edges, from the root down: changing the i-th recomputes only the i nodes
# above it, from the restored CLs of the node below.
.PectinateCase <- function(nTip, k, nChar) {
  tree <- Preorder(PectinateTree(nTip))
  tree$edge.length <- rexp(nrow(tree$edge))
  deep <- which(tree$edge[, 2] == nTip)
  states <- matrix(sample.int(k, nTip * nChar, TRUE) - 1L, nTip)
  # An unlikely change in the deepest cherry: lengthening its edge raises
  # every CL above it, so shifts fall and some nodes are no longer scaled
  tree$edge.length[deep + -1:0] <- 1e-20
  states[nTip - 1L, ] <- 0L
  states[nTip, ] <- 1L
  AsList <- function(tr) {
    list(parent = tr$edge[, 1], child = tr$edge[, 2],
         edge_length = tr$edge.length)
  }
  # Return:
  list(
    k = k, states = states, tree = AsList(tree),
    collapsed = AsList(CollapseNode(tree, nTip + 2L)),
    deep = deep,
    ladder = match(seq_len(nTip - 2L), tree$edge[, 2]),
    partials = runif(k * nChar)
  )
}

.PrunerCases <- function() {
  set.seed(662)
  # The likelihood of the second underflows, so its CLs carry shifts
  list(.PectinateCase(12L, 3L, 6L), .PectinateCase(400L, 10L, 2L))
}

# Rejects `proposal` twice, then reads every restored node, and finally
# recomputes them all.
.ExpectRestored <- function(case, proposal) {
  steps <- c(
    list(
      c(proposal, accept = FALSE),
      list(edge = case$ladder[2], length = 0.3, accept = TRUE),
      c(proposal, accept = FALSE)
    ),
    lapply(case$ladder, function(edge) {
      list(edge = edge, length = 0.4, accept = TRUE)
    }),
    list(list(rates = 1.1, accept = TRUE))
  )
  trace <- header_pruner_trace("jc", case$states, case$k, 0L, 0, 0, 1,
                               case$tree, steps)
  expect_true(all(is.finite(trace$cached)))
  expect_identical(trace$cached, trace$fresh)
  expect_identical(trace$before[1], trace$initial)
  expect_identical(trace$after_reject[c(1, 3)], trace$before[c(1, 3)])
  expect_identical(trace$recomputed[3 + seq_along(case$ladder)],
                   seq_along(case$ladder))
}

test_that("reject() undoes an evaluation followed by new rate categories", {
  for (case in .PrunerCases()) {
    .ExpectRestored(case, list(edge = case$deep, length = 3,
                               then = list(rates = c(0.5, 1.5))))
  }
})

test_that("reject() undoes an evaluation followed by a new node count", {
  for (case in .PrunerCases()) {
    .ExpectRestored(case, list(edge = case$deep, length = 3,
                               then = case$collapsed))
  }
})

test_that("reject() undoes tip partials followed by a reallocation", {
  for (case in .PrunerCases()) {
    tip <- list(tip = 5L, partials = case$partials)
    .ExpectRestored(case, c(tip, list(then = list(rates = c(0.5, 1.5)))))
    .ExpectRestored(case, c(tip, list(then = case$collapsed)))
  }
})

test_that("tip partials survive a reallocation", {
  for (case in .PrunerCases()) {
    steps <- list(
      list(tip = 5L, partials = case$partials, accept = TRUE),
      c(case$collapsed, accept = FALSE),
      list(rates = c(0.5, 1.5), accept = TRUE),
      c(case$collapsed, accept = TRUE),
      c(case$tree, accept = TRUE)
    )
    trace <- header_pruner_trace("jc", case$states, case$k, 0L, 0, 0, 1,
                                 case$tree, steps)
    expect_false(trace$initial == trace$cached[1])
    expect_identical(trace$cached, trace$fresh)
    expect_identical(trace$after_reject[2], trace$before[2])
  }
})
