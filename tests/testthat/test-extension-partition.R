# #522: an extension's tree view carries one rate_log_sd, one rate scale and
# unscaled edge lengths, which describe every class only while the classes
# share their shape and rate.

test_that("an extension likelihood is refused beside unlinked classes", {
  d <- ExtRunData()
  model <- MkPrimeModel(
    extensions = MkPrimeExtension(function() toy_lik_extension_cpp())
  )
  RunWith <- function(unlink) {
    RunMkPrime(d$pd, d$tree, model = model, partition = rep(1:2, 10),
               unlink = unlink,
               mcmc = MkPrimeMCMC(nRuns = 1L, nIter = 20L, thin = 1L,
                                  minWarmup = 10L, maxWarmup = 10L,
                                  autoTune = FALSE, maxTime = 30))
  }
  expect_error(RunWith("shape"), "unlinked")
  expect_error(RunWith("ratemultiplier"), "unlinked")

  # Linked classes share every value the view carries.
  set.seed(5220L)
  res <- allow_warning(RunWith(character(0)), "maxWarmup|stabilis")
  expect_true("toy_lambda" %in% colnames(res$samples))
})

test_that("stepping-stone moves include the extension's", {
  model <- MkPrimeModel(
    extensions = MkPrimeExtension(function() toy_extension_cpp())
  )
  moves <- MkPrime:::.SteppingStoneMoves(14L, 5L, TRUE, MkPrimeMCMC(), model,
                                         fixTopology = FALSE, rateNeoLive = TRUE)
  names <- vapply(moves, `[[`, "", "name")
  expect_true(all(c("scale_param_toy_sigma", "scale_param_toy_rate") %in% names))
  expect_false(any(grepl("^joint_", names)))

  # Each stone samples the extension's parameters alongside the core's.
  d <- ExtRunData()
  set.seed(5221L)
  res <- mkp_stepping_stone(d$pd, d$tree, model = model, nStones = 2L,
                            nIter = 20L, warmup = 5L, burnin = 0L, nRuns = 1L,
                            verbose = FALSE)
  expect_true(is.finite(res$log_marginal))
})
