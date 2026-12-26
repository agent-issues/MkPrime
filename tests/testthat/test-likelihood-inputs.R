# MkpLogLikelihood() is exported, so it must reject inputs that the MCMC's own
# checks keep from the kernels.

.InputTree <- function() {
  ape::read.tree(
    text = "((t1:0.1,t2:0.2):0.1,t3:0.2,(t4:0.1,t5:0.3):0.1);")
}

.InputData <- function() {
  mat <- cbind(c(0, 0, 0, 1, 1), c(0, 1, 2, 2, 1), c(0, 0, 1, 1, 1))
  rownames(mat) <- paste0("t", 1:5)
  MkPrimeData(MatrixToPhyDat(mat), neomorphic = 1L, knownStates = c(`2` = 4L))
}

.SinglesTree <- function() {
  ape::read.tree(text = paste0(
    "((((t1:0.1,t2:0.2):0.02):0.03):0.05,t3:0.2,",
    "((t4:0.1,((t5:0.1):0.1):0.1):0.05):0.05);"))
}

test_that("MkpLogLikelihood rejects single-child nodes (#595)", {
  singles <- .SinglesTree()
  expect_equal(MkpLogLikelihood(ape::collapse.singles(singles), .InputData()),
               MkpLogLikelihood(.InputTree(), .InputData()))
  # Without the check, only coding = "none" stays within its buffers.
  expect_error(MkpLogLikelihood(singles, .InputData(), coding = "none"),
               "single child")
})

test_that("MkpLogLikelihood rejects trees too short for its coding (#597)", {
  tree <- .InputTree()
  mkd <- .InputData()
  for (scale in c(0, 1e-20)) {
    short <- tree
    short$edge.length <- tree$edge.length * scale
    expect_error(MkpLogLikelihood(short, mkd), "machine precision")
  }
  # Rounding alone gives transformational characters a finite, wrong value.
  mat <- mkd$matrix[, 3, drop = FALSE]
  short$edge.length <- tree$edge.length * 1e-17
  expect_error(MkpLogLikelihood(short, MkPrimeData(MatrixToPhyDat(mat)), p = 0.5),
               "machine precision")
  short$edge.length[] <- 0
  expect_identical(MkpLogLikelihood(short, mkd, coding = "none"), -Inf)
  oneZero <- tree
  oneZero$edge.length[1] <- 0
  expect_true(is.finite(MkpLogLikelihood(oneZero, mkd)))
})

test_that("MkpLogLikelihood validates kPrime (#597)", {
  LogLik <- function(kPrime) {
    MkpLogLikelihood(.InputTree(), .InputData(), kPrime = kPrime)
  }
  expect_identical(LogLik(c(2, 4, 3)), LogLik(c(2L, 4L, 3L)))
  for (bad in list(c(2, 4), c(2, 4, 3, 3), c(2, 4, 2.5), c(2, 4, NA),
                   c(2, 4, 1e10), c("2", "4", "3"))) {
    expect_error(LogLik(bad), "one whole number per character")
  }
  expect_error(LogLik(c(2, 4, 1)), "[Cc]haracter 3")
  expect_error(LogLik(c(3, 4, 2)), "[Cc]haracter 1")
  expect_error(LogLik(c(2, 5, 2)), "[Cc]haracter 2")
  expect_error(LogLik(c(3, 5, 1)), "[Cc]haracters 1, 2, and 3")
})
