test_that("ReadMkLog drops a row cut inside its last field", {
  f <- withr::local_tempfile(fileext = ".log")
  writeBin(charToRaw("Sample\ta\tb\n10\t1\t2\n20\t3\t0."), f)
  expect_warning(m <- ReadMkLog(f), "incomplete")
  expect_identical(rownames(m), "10")
})

test_that("ReadMkLog drops a row cut before its last field", {
  f <- withr::local_tempfile(fileext = ".log")
  writeBin(charToRaw("Sample\ta\tb\n10\t1\t2\n20\t3"), f)
  expect_warning(m <- ReadMkLog(f), "incomplete")
  expect_identical(nrow(m), 1L)
})

test_that(".DropTornTrees removes NULLs with a warning", {
  trees <- list(ape::read.tree(text = "(a,b);"), NULL)
  expect_warning(out <- .DropTornTrees(trees, "x.nwk"), "unparseable")
  expect_length(out, 1L)
  expect_silent(.DropTornTrees(trees[1]))
})
