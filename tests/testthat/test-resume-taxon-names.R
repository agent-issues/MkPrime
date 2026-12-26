# Newick cannot hold every taxon name as it stands (#689).
skip_under_memcheck()

AwkwardNames <- function() {
  c("Homo sapiens", " (lead", "trail) ", "a(b)c", "a:b", "a,c", "a;d", "a[b",
    "c]d", "e[f]g", "[h]", "it's", "cat's", "i'j'k", "'q'", "a_b", "x/y?#&",
    "caf\u00e9", "7")
}

# Leaf-to-leaf distances are invariant to how a tree is numbered.
TipDistances <- function(trees, taxa) {
  lapply(trees, function(tr) {
    expect_setequal(tr$tip.label, taxa)
    ape::cophenetic.phylo(tr)[taxa, taxa]
  })
}

NamedData <- function(taxa) {
  set.seed(1)
  mat <- matrix(sample(0:1, length(taxa) * 20, TRUE), length(taxa), 20,
                dimnames = list(taxa, NULL))
  list(tree = ape::rtree(length(taxa), tip.label = taxa),
       pd = MatrixToPhyDat(mat))
}

NamedMcmc <- function(dir, nIter, ...) {
  MkPrimeMCMC(nIter = nIter, thin = 5L, treeThin = 5L, minWarmup = 500L,
              maxWarmup = 500L, autoTune = FALSE, checkEvery = 500L,
              logFile = file.path(dir, "run.log"), maxTime = 60, ...)
}

test_that("tree files give back the names they could not hold", {
  file <- withr::local_tempfile()
  for (taxon in AwkwardNames()) {
    taxa <- c("t1", "t2", taxon, "t3")
    set.seed(1)
    tree <- ape::rtree(4, tip.label = taxa)
    ape::write.tree(tree, file)
    expect_equal(TipDistances(.ReadRunTrees(file, taxa), taxa),
                 TipDistances(list(tree), taxa), info = taxon)
  }
})

test_that("jobs with awkward taxon names resume (#689)", {
  taxa <- AwkwardNames()
  d <- NamedData(taxa)
  dir <- withr::local_tempdir()
  ckp <- file.path(dir, "run.ckp")
  set.seed(2)
  first <- allow_warning(
    RunMkPrime(d$pd, d$tree, mcmc = NamedMcmc(dir, 1000L, nRuns = 1L)),
    "maxWarmup"
  )
  drawn <- TipDistances(first$trees, taxa)
  expect_length(drawn, 100L)

  resumed <- ResumeMkPrime(ckp, d$pd, mcmc = list(nIter = 1500L))
  expect_length(resumed$trees, 200L)
  expect_equal(TipDistances(resumed$trees[1:100], taxa), drawn,
               tolerance = 1e-6)

  repeated <- RunMkPrime(d$pd, d$tree,
                         mcmc = NamedMcmc(dir, 1500L, nRuns = 1L))
  expect_length(repeated$trees, 200L)

  recovered <- MkPrimeRecover(file.path(dir, "run.log"))
  expect_equal(TipDistances(recovered$trees[1:100], taxa), drawn,
               tolerance = 1e-6)
})

test_that("parallel jobs with awkward taxon names resume (#689)", {
  skip_on_cran()
  skip_if_not_installed("callr")
  skip_if(requireNamespace("pkgload", quietly = TRUE) &&
            pkgload::is_dev_package("MkPrime"),
          "callr workers need an installed package")
  taxa <- AwkwardNames()
  d <- NamedData(taxa)
  dir <- withr::local_tempdir()
  set.seed(3)
  first <- allow_warning(
    RunMkPrime(d$pd, d$tree, mcmc = NamedMcmc(dir, 1000L, nRuns = 2L,
                                              nCore = 2L, pollInterval = 1L)),
    "maxWarmup"
  )
  resumed <- ResumeMkPrime(file.path(dir, "run.ckp"), d$pd,
                           mcmc = list(nIter = 1500L))
  expect_length(resumed$trees, 400L)
  expect_equal(TipDistances(resumed$trees[c(1:100, 201:300)], taxa),
               TipDistances(first$trees, taxa), tolerance = 1e-6)
})

test_that("an interrupted job recovers its taxon names (#689)", {
  taxa <- AwkwardNames()
  d <- NamedData(taxa)
  dir <- withr::local_tempdir()
  Interrupt <- function(info) if (info$iter >= 1000L) rlang::interrupt()
  set.seed(4)
  allow_warning(
    RunMkPrime(d$pd, d$tree, mcmc = NamedMcmc(
      dir, 1500L, nRuns = 1L, plotEvery = 500L, progressFn = Interrupt
    )),
    "maxWarmup|interrupted"
  )
  recovered <- MkPrimeRecover()
  expect_length(TipDistances(recovered$trees, taxa), 100L)
})

test_that("taxa that a tree file cannot tell apart are refused (#689)", {
  d <- NamedData(c("a b", "a_b", "x;y", "x:y", "t1"))
  dir <- withr::local_tempdir()
  expect_error(
    allow_warning(
      RunMkPrime(d$pd, d$tree, mcmc = NamedMcmc(dir, 1000L, nRuns = 1L)),
      "invariant"
    ),
    "\"a b\".*\"a_b\".*\"x;y\".*\"x:y\""
  )
  expect_length(list.files(dir), 0L)

  # A resume can still meet such a file.
  file <- file.path(dir, "run_trees.nwk")
  ape::write.tree(d$tree, file)
  expect_error(.ReadRunTrees(file, d$tree$tip.label), "Not told apart")

  res <- allow_warning(
    RunMkPrime(d$pd, d$tree, mcmc = NamedMcmc(dir, 1000L, nRuns = 1L,
                                              treeFile = FALSE)),
    "maxWarmup|invariant"
  )
  expect_setequal(res$trees[[1]]$tip.label, d$tree$tip.label)
})

test_that("a name with nothing left to write is refused", {
  expect_error(.WrittenLabels(c("t1", "( )")), "Not told apart")
})

test_that("a tree file that does not match its taxa is read as written", {
  file <- withr::local_tempfile()
  writeLines(c("((A_b:1,B:1):1,C:1);", "((A_b:1,B:1):1,D:1);",
               "((A_b:1,B:1):1,C:1"), file)
  trees <- allow_warning(.ReadTreeFile(file, c("A b", "B", "C")),
                         "no semicolon")
  expect_identical(trees[[1]]$tip.label, c("A b", "B", "C"))
  expect_identical(trees[[2]]$tip.label, c("A_b", "B", "D"))
  expect_null(trees[[3]])
  expect_identical(.ReadTreeFile(file.path(file, "absent"), "A b"), list())
})
