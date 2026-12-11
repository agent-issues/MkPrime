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

test_that("ReadMkLog stops at a NUL-filled tail", {
  f <- withr::local_tempfile(fileext = ".log")
  writeBin(c(charToRaw("Sample\ta\n10\t1\n20\t2\n"), as.raw(c(0, 0, 0))), f)
  expect_silent(m <- ReadMkLog(f))
  expect_identical(rownames(m), c("10", "20"))
})
