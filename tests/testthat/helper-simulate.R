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
