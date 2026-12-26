
test_that("MkPrimeData classifies all characters as transformational by default", {
  mat <- matrix(c(0, 1, 0, 1, 2,
                  0, 0, 1, 1, 2,
                  1, 1, 0, 0, 1),
                nrow = 5, ncol = 3,
                dimnames = list(paste0("t", 1:5), NULL))
  pd <- MatrixToPhyDat(mat)
  mkd <- MkPrimeData(pd)

  expect_s3_class(mkd, "MkPrimeData")
  expect_equal(mkd$nTip, 5L)
  expect_equal(mkd$nChar, 3L)
  expect_equal(mkd$type, rep("transformational", 3))
  expect_equal(mkd$kObs, c(3L, 3L, 2L))
  expect_true(all(is.na(mkd$known_k)))
})


test_that("MkPrimeData classifies neomorphic characters", {
  mat <- matrix(c(0, 1, 0, 1, 0,
                  0, 0, 1, 1, 1,
                  0, 1, 0, 1, 0),
                nrow = 5, ncol = 3,
                dimnames = list(paste0("t", 1:5), NULL))
  pd <- MatrixToPhyDat(mat)
  mkd <- MkPrimeData(pd, neomorphic = c(1L, 3L))

  expect_equal(mkd$type, c("neomorphic", "transformational", "neomorphic"))
  expect_equal(mkd$kObs, c(2L, 2L, 2L))
})


test_that("MkPrimeData classifies known state space characters", {
  mat <- matrix(c(0, 1, 0, 1, 2,
                  0, 0, 1, 1, 2),
                nrow = 5, ncol = 2,
                dimnames = list(paste0("t", 1:5), NULL))
  pd <- MatrixToPhyDat(mat)
  mkd <- MkPrimeData(pd, knownStates = c("2" = 5L))

  expect_equal(mkd$type, c("transformational", "known"))
  expect_equal(mkd$known_k, c(NA_integer_, 5L))
})


test_that("MkPrimeData handles missing data correctly", {
  mat <- matrix(c("0", "1", "0", "1", "2",
                  "?", "0", "1", "1", "2"),
                nrow = 5, ncol = 2,
                dimnames = list(paste0("t", 1:5), NULL))
  pd <- MatrixToPhyDat(mat)
  mkd <- MkPrimeData(pd)

  expect_true(is.na(mkd$matrix[1, 2]))
  # kObs should exclude missing data
  expect_equal(mkd$kObs[2], 3L)
})


test_that("MkPrimeData rejects non-phyDat input", {
  expect_error(MkPrimeData(matrix(1:10, 5, 2)), "phyDat")
})


test_that("MkPrimeData rejects invalid neomorphic indices", {
  mat <- matrix(c(0, 1, 0, 1, 0), nrow = 5, ncol = 1,
                dimnames = list(paste0("t", 1:5), NULL))
  pd <- MatrixToPhyDat(mat)
  expect_error(MkPrimeData(pd, neomorphic = 2L), "between 1 and")
  expect_error(MkPrimeData(pd, neomorphic = 0L), "between 1 and")
})


test_that("MkPrimeData aborts for non-binary neomorphic characters", {
  mat <- matrix(c(0, 1, 2, 1, 0), nrow = 5, ncol = 1,
                dimnames = list(paste0("t", 1:5), NULL))
  pd <- MatrixToPhyDat(mat)
  expect_error(MkPrimeData(pd, neomorphic = 1L), "kObs != 2")
})


test_that("MkPrimeData rejects knownStates < kObs", {
  mat <- matrix(c(0, 1, 2, 1, 0), nrow = 5, ncol = 1,
                dimnames = list(paste0("t", 1:5), NULL))
  pd <- MatrixToPhyDat(mat)
  expect_error(MkPrimeData(pd, knownStates = c("1" = 2L)), "less than")
})


test_that("MkPrimeData rejects unnamed knownStates", {
  mat <- matrix(c(0, 1, 0, 1, 0, 1, 1, 0, 0, 1), nrow = 5, ncol = 2,
                dimnames = list(paste0("t", 1:5), NULL))
  pd <- MatrixToPhyDat(mat)
  expect_error(MkPrimeData(pd, knownStates = rep(4L, 2)), "named")
  mkd <- MkPrimeData(pd, knownStates = setNames(rep(4L, 2), 1:2))
  expect_identical(mkd$type, c("known", "known"))
})


test_that("MkPrimeData rejects overlap between neomorphic and knownStates", {
  mat <- matrix(c(0, 1, 0, 1, 0), nrow = 5, ncol = 1,
                dimnames = list(paste0("t", 1:5), NULL))
  pd <- MatrixToPhyDat(mat)
  expect_error(
    MkPrimeData(pd, neomorphic = 1L, knownStates = c("1" = 2L)),
    "both"
  )
})


test_that("MkPrimeData integer matrix is 0-indexed", {
  mat <- matrix(c(0, 1, 2, 0, 1), nrow = 5, ncol = 1,
                dimnames = list(paste0("t", 1:5), NULL))
  pd <- MatrixToPhyDat(mat)
  mkd <- MkPrimeData(pd)
  expect_equal(range(mkd$matrix, na.rm = TRUE), c(0L, 2L))
})


# ===== AutoDetectNeomorphic =====

test_that("AutoDetectNeomorphic finds binary {0,1} characters", {
  tips <- paste0("t", 1:4)
  pd <- StringToPhyDat(setNames(c("01", "10", "01", "10"), tips),
                        tips = tips)
  neo <- AutoDetectNeomorphic(pd)
  expect_true(length(neo) > 0)
  # All detected characters should have exactly levels "0" and "1"
  mat <- MkPrime:::.PhyDatToIntMatrix(pd)
  lvls <- attr(pd, "levels")
  for (j in neo) {
    states <- unique(mat[, j][!is.na(mat[, j])])
    labels <- sort(lvls[states + 1L])
    expect_equal(labels, c("0", "1"))
  }
})

test_that("AutoDetectNeomorphic returns empty for non-binary data", {
  tips <- paste0("t", 1:4)
  pd <- StringToPhyDat(setNames(c("12", "23", "31", "12"), tips),
                        tips = tips)
  expect_length(AutoDetectNeomorphic(pd), 0L)
})

test_that("AutoDetectNeomorphic excludes chars with 0 and states > 1", {
  # MatrixToPhyDat gives cleaner control over states
  mat <- matrix(c(0, 1, 2, 0, 1), nrow = 5, ncol = 1,
                dimnames = list(paste0("t", 1:5), NULL))
  pd <- MatrixToPhyDat(mat)
  # This char has states {0, 1, 2} — not neomorphic
  expect_length(AutoDetectNeomorphic(pd), 0L)
})

test_that("AutoDetectNeomorphic works on real Nexus data", {
  skip_if_not(file.exists(
    system.file("datasets/Sun2018.nex", package = "TreeSearch")
  ))
  pd <- ReadAsPhyDat(
    system.file("datasets/Sun2018.nex", package = "TreeSearch")
  )
  neo <- AutoDetectNeomorphic(pd)
  # Should find a substantial number of neomorphic characters
  expect_true(length(neo) >= 100)
  # All detected chars should be binary {0,1} in levels
  mat  <- MkPrime:::.PhyDatToIntMatrix(pd)
  lvls <- attr(pd, "levels")
  lvls <- lvls[lvls != "-"]  # gap excluded, matching .PhyDatToIntMatrix indexing
  for (j in neo) {
    states <- unique(mat[, j][!is.na(mat[, j])])
    labels <- sort(lvls[states + 1L])
    expect_equal(labels, c("0", "1"))
  }
})

test_that("AutoDetectNeomorphic rejects non-phyDat input", {
  expect_error(AutoDetectNeomorphic("not_phyDat"), "phyDat")
})

test_that("MkPrimeData pluralises messages for several characters", {
  mat <- matrix(c(0, 1, 2, 1, 0), nrow = 5, ncol = 2,
                dimnames = list(paste0("t", 1:5), NULL))
  pd <- MatrixToPhyDat(mat)
  expect_error(MkPrimeData(pd, neomorphic = 1:2), "characters 1 and 2 have")
  expect_error(MkPrimeData(pd, neomorphic = 1L), "character 1 has")
  expect_error(MkPrimeData(pd, knownStates = c("1" = 2L, "2" = 2L)),
               "Characters 1 and 2:")
  mat2 <- matrix(c(0, 1, 0, 1, 0), nrow = 5, ncol = 2,
                 dimnames = list(paste0("t", 1:5), NULL))
  expect_error(
    MkPrimeData(MatrixToPhyDat(mat2), neomorphic = 1:2,
                knownStates = c("1" = 2L, "2" = 2L)),
    "Characters 1 and 2 appear in both"
  )
})

test_that("AutoDetectNeomorphic reads real state labels, not remapped codes", {
  mat <- cbind(c(0, 2, 0, 2, 0), c(1, 2, 1, 2, 1), c(0, 1, 0, 1, 0),
               c(0, 1, 0, 1, 2))
  dimnames(mat) <- list(paste0("t", 1:5), NULL)
  expect_equal(AutoDetectNeomorphic(MatrixToPhyDat(mat)), 3L)
})

test_that(".DropUninformable reports the user's column numbers", {
  mat <- cbind(rep(0, 5), c(0, 0, 1, 1, 1), rep(1, 5), c(0, 0, 0, 0, 1))
  dimnames(mat) <- list(paste0("t", 1:5), NULL)
  mkd <- suppressWarnings(MkPrimeData(MatrixToPhyDat(mat)))
  expect_equal(mkd$orig_col, c(2L, 4L))
  expect_message(.DropUninformable(mkd), "column 4", fixed = TRUE)
  expect_equal(.DropUninformable(mkd)$orig_col, 2L)
})

# ===== State labels and site patterns =====

.LabelMatrix <- function(...) {
  mat <- cbind(...)
  dimnames(mat) <- list(paste0("t", seq_len(nrow(mat))), NULL)
  mat
}

.ReorderLevels <- function(pd, labels) {
  cols <- match(labels, attr(pd, "levels"))
  attr(pd, "contrast") <- attr(pd, "contrast")[, cols, drop = FALSE]
  attr(pd, "levels") <- labels
  pd
}

test_that("State codes follow labels, not the order of `levels` (#594)", {
  pd <- MatrixToPhyDat(.LabelMatrix(c(0, 0, 0, 1, 1), c(0, 1, 2, 2, 1),
                                    c(1, 2, 2, 1, 1)))
  shuffled <- .ReorderLevels(pd, c("2", "1", "0"))
  mkd <- MkPrimeData(pd, neomorphic = 1L)
  mkdShuffled <- MkPrimeData(shuffled, neomorphic = 1L)
  expect_identical(unname(mkdShuffled$matrix[, 1]), c(0L, 0L, 0L, 1L, 1L))
  expect_identical(mkdShuffled$matrix, mkd$matrix)
  expect_identical(.DataFingerprint(mkdShuffled), .DataFingerprint(mkd))
  expect_identical(AutoDetectNeomorphic(shuffled), 1L)

  tree <- ape::read.tree(
    text = "((t1:0.1,t2:0.2):0.1,t3:0.2,(t4:0.1,t5:0.3):0.1);")
  LogLik <- function(x) {
    MkpLogLikelihood(tree, x, rate_loss = 3, coding = "none")
  }
  expect_identical(LogLik(mkdShuffled), LogLik(mkd))
})

test_that("Numeric state labels rank by value, ahead of others (#594)", {
  pd <- MatrixToPhyDat(.LabelMatrix(c(0, 1, 2, 2, 1)))
  attr(pd, "levels") <- c("2", "10", "x")
  expect_identical(unname(.PhyDatToIntMatrix(pd)[, 1]), c(0L, 1L, 2L, 2L, 1L))
  attr(pd, "levels") <- c("x", "10", "2")
  expect_identical(unname(.PhyDatToIntMatrix(pd)[, 1]), c(2L, 1L, 0L, 0L, 1L))
})

test_that("`?` listed among `levels` is missing data, not a state (#594)", {
  pd <- MatrixToPhyDat(.LabelMatrix(c("?", "0", "0", "1", "1")))
  contrast <- cbind(attr(pd, "contrast")[, c("0", "1")], 0)
  contrast[attr(pd, "allLevels") == "?", ] <- c(0, 0, 1)
  attr(pd, "contrast") <- contrast
  attr(pd, "levels") <- c("0", "1", "?")
  mkd <- MkPrimeData(pd)
  expect_identical(unname(mkd$kObs), 2L)
  expect_identical(unname(mkd$matrix[, 1]), c(NA, 0L, 0L, 1L, 1L))
  expect_identical(AutoDetectNeomorphic(pd), 1L)
})

test_that("Neomorphic characters not labelled 0 and 1 raise a warning (#594)", {
  pd <- MatrixToPhyDat(.LabelMatrix(rep(0, 5), c(1, 2, 1, 2, 2),
                                    c(0, 1, 0, 1, 1), c(0, 0, 2, 2, 2)))
  expect_warning(
    expect_warning(MkPrimeData(pd, neomorphic = 2:4), "invariant"),
    "characters 2 and 4 .*other than"
  )
  expect_warning(
    expect_no_warning(MkPrimeData(pd, neomorphic = 3L), message = "other than"),
    "invariant"
  )
})

test_that("Patterns expand by weight when `index` is absent (#596)", {
  pd <- MatrixToPhyDat(.LabelMatrix(c(0, 0, 1, 1), c(0, 1, 0, 1),
                                    c(0, 0, 1, 1)))
  full <- MkPrimeData(pd)$matrix
  attr(pd, "index") <- NULL
  expect_identical(MkPrimeData(pd)$matrix, full[, c(1, 3, 2)])
  attr(pd, "weight") <- c(1, 4)
  expect_identical(MkPrimeData(pd)$matrix, full[, c(1, 2, 2, 2, 2)])
  attr(pd, "weight") <- c(0L, 2L)
  expect_identical(MkPrimeData(pd)$matrix, full[, c(2, 2)])
})

test_that("Unusable pattern weights raise clear errors (#596)", {
  pd <- MatrixToPhyDat(.LabelMatrix(c(0, 0, 1, 1), c(0, 1, 0, 1),
                                    c(0, 0, 1, 1)))
  altered <- pd
  attr(altered, "weight") <- c(5L, 1L)
  expect_error(MkPrimeData(altered), "disagree")
  expect_error(AutoDetectNeomorphic(altered), "disagree")

  attr(pd, "index") <- NULL
  for (weight in list(c(1.5, 1), c(-1, 1), c(NA, 1), 1L, NULL)) {
    attr(pd, "weight") <- weight
    expect_error(MkPrimeData(pd), "whole-number")
  }
})
