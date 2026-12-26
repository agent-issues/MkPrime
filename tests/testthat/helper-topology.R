# Canonical topology key: sorted non-trivial splits identified by tip names.
# Invariant under root placement and node renumbering, so it compares a rooted
# and an unrooted representation of the same topology.
.TopologyKey <- function(edge, tips) {
  # Nnode from the edge count, never nTip - 1: the state keeps the input tree's
  # rooting, and a wrong Nnode sends TreeTools' rerooting into an endless loop.
  tree <- structure(list(edge = edge, tip.label = tips,
                         Nnode = nrow(edge) - length(tips) + 1L,
                         edge.length = rep(1, nrow(edge))),
                    class = "phylo")
  splits <- as.logical(TreeTools::as.Splits(tree))
  tipNames <- colnames(splits)
  rowKeys <- apply(splits, 1, function(r) {
    sideA <- sort(tipNames[r])
    sideB <- sort(tipNames[!r])
    if (sideA[1] < sideB[1]) paste(sideA, collapse = ",")
    else paste(sideB, collapse = ",")
  })
  # Return:
  paste(sort(rowKeys), collapse = "|")
}

# Apply the SPR that gibbs_spr commits (regraft (u -> v) onto candRow at tau),
# then canonicalize — the R-side mirror of gibbs_spr_finish's proposal build.
.ApplySpr <- function(tree, pruneRow, candRow, tau) {
  edge <- tree$edge
  len  <- tree$edge.length
  u <- edge[pruneRow, 1L]
  v <- edge[pruneRow, 2L]
  parentRow <- which(edge[, 2L] == u)
  sibRow    <- which(edge[, 1L] == u & edge[, 2L] != v)
  sibNode   <- edge[sibRow, 2L]
  lMerge    <- len[parentRow] + len[sibRow]
  b    <- edge[candRow, 2L]
  lReg <- len[candRow]
  edge[parentRow, 2L] <- sibNode
  len[parentRow]      <- lMerge
  edge[candRow, 2L]   <- u
  len[candRow]        <- tau * lReg
  edge[sibRow, ]      <- c(u, b)
  len[sibRow]         <- (1 - tau) * lReg
  tree$edge        <- edge
  tree$edge.length <- len
  attr(tree, "order") <- NULL
  Preorder(tree)
}
