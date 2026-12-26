# NNI (moveType 5), TBR (17) and pSPR (20) hold the prior at beta = 0 on the
# bifurcating rooted trees a production run stores: topology and edge
# fractions jointly, which the topology-only detailed-balance tests cannot
# check (#324).

test_that("nni holds the prior at beta = 0", {
  skip_under_memcheck()
  set.seed(3245L)
  p <- .PriorInvarianceP(moveType = 5L, nMove = 25L, nReps = 1000L,
                         rooted = TRUE)
  expect_true(all(p > 1e-4), info = paste(signif(p, 2), collapse = ", "))
})

test_that("tbr holds the prior at beta = 0", {
  skip_under_memcheck()
  set.seed(3247L)
  p <- .PriorInvarianceP(moveType = 17L, nMove = 25L, nReps = 1000L,
                         rooted = TRUE)
  expect_true(all(p > 1e-4), info = paste(signif(p, 2), collapse = ", "))
})

test_that("pspr holds the prior at beta = 0", {
  skip_under_memcheck()
  set.seed(3240L)
  p <- .PriorInvarianceP(moveType = 20L, nMove = 25L, nReps = 1000L,
                         rooted = TRUE)
  expect_true(all(p > 1e-4), info = paste(signif(p, 2), collapse = ", "))
})

# pSPR draws its target with parsimony weights, whose normaliser differs
# between the forward and reverse candidate sets.  Few or conflicting
# characters leave the weights nearly equal and the ratio near 1; sixty that
# agree on t1 + t2 make it matter: without it, the split's p < 1e-20 (#671).
test_that("pspr holds the prior when the characters agree on a split", {
  skip_under_memcheck()
  set.seed(6710L)
  mat <- matrix(rep(c(1, 1, 0, 0, 0, 0), 60L), nrow = 6L,
                dimnames = list(paste0("t", 1:6), NULL))
  p <- .PriorInvarianceP(
    moveType = 20L, nMove = 40L, nReps = 400L, rooted = TRUE,
    model = MkPrimeModel(expSteps = 1),
    mkd = MkPrimeData(TreeTools::MatrixToPhyDat(mat)), cherry = c("t1", "t2")
  )
  expect_true(all(p > 1e-4), info = paste(signif(p, 2), collapse = ", "))
})
