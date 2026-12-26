# #570: under marginal_k the per-(char, k') cache survives a move that cannot
# change it, and a rejection puts back the cache of the state it returns to.
# Neither may change what the chain computes, so each chain here has a twin on
# the same random numbers whose cache is emptied before every move.

.RestoreChain <- function(seed, extension = NULL) {
  set.seed(seed)
  tips <- paste0("t", 1:8)
  tree <- Preorder(ape::rtree(8L, rooted = FALSE, tip.label = tips,
                              br = function(n) runif(n, 0.05, 0.4)))
  mat <- cbind(matrix(rbinom(8L * 4L, 1, 0.5), 8L),
               matrix(sample(0:2, 8L * 8L, replace = TRUE), 8L))
  mat[1:3, ] <- c(rep(c(0, 1, 1), 4L), rep(0:2, 8L))
  rownames(mat) <- tips
  mkd <- MkPrimeData(MatrixToPhyDat(mat), neomorphic = 1:4)
  model <- MkPrime:::.FinalizeModel(
    MkPrimeModel(kPrimePrior = "geometric", likelihoodMode = "marginal_k",
                 kprimeTruncK = 60L),
    tree, mkd
  )
  state <- MkPrime:::.InitState(tree, mkd, model)
  state$p <- 0.4
  state$rate_neo <- 1.5
  dataPtr <- MkPrime:::.InitMcmcData(mkd, model)
  if (!is.null(extension)) attach_extensions_cpp(dataPtr, list(extension))
  NewState <- function(logPrior) {
    init_mcmc_state(
      tree$edge[, 1], tree$edge[, 2], state$rel_br_lengths, state$tree_length,
      state$rate_loss, 0.5, state$rate_neo, state$p, as.integer(state$kPrime),
      0, logPrior, extParams = if (is.null(extension)) numeric(0) else 0.5
    )
  }
  statePtr <- NewState(eval_log_prior_cpp(dataPtr, NewState(0)))
  fill_partition_cache(dataPtr, statePtr)
  allocate_cl_workspace(dataPtr, statePtr)
  # Return:
  list(dataPtr = dataPtr, statePtr = statePtr)
}

.IsWarm <- function(chain) get_marginal_cache_state(chain$statePtr)$charLLReady

# Fire a random schedule of `moves` (code, index) on `chain` and its twin,
# returning how often each move met a warm cache, was accepted and rejected.
.ExpectTwin <- function(moves, seed, nMove, extension = NULL) {
  chain <- .RestoreChain(seed, extension)
  twin <- .RestoreChain(seed, extension)
  schedule <- sample(rep_len(seq_along(moves), nMove))
  count <- matrix(0L, length(moves), 3L, dimnames = list(
    names(moves), c("warm", "accepted", "rejected")
  ))
  gap <- 0
  for (i in seq_along(schedule)) {
    move <- moves[[schedule[[i]]]]
    warm <- .IsWarm(chain)
    invalidate_marginal_cache(twin$statePtr)
    ok <- vapply(list(chain, twin), function(x) {
      set.seed(1000L * seed + i)
      do_move_cpp(x$dataPtr, x$statePtr, move[[1]], move[[2]], 0.6, 5, 3L, 1)
    }, logical(1))
    if (ok[[1]] != ok[[2]]) {
      fail(paste("Twins part at", names(moves)[[schedule[[i]]]]))
      break
    }
    at <- c(1L[warm], 3L - ok[[1]])
    count[schedule[[i]], at] <- count[schedule[[i]], at] + 1L
    invalidate_marginal_cache(twin$statePtr)
    cold <- eval_full_loglik_cpp(twin$dataPtr, twin$statePtr)
    gap <- max(gap, abs(c(get_state_log_lik(chain$statePtr),
                          get_state_log_lik(twin$statePtr)) - cold))
    if (.IsWarm(chain)) {
      # Read through the cache, as the next p-move would.
      gap <- max(gap, abs(
        eval_full_loglik_cpp(chain$dataPtr, chain$statePtr) - cold
      ))
    }
  }
  expect_lt(gap, 1e-8)
  # Return:
  count
}

.kRestoreMoves <- list(
  tree_length = c(0L, 0L), rate_loss = c(1L, 0L), rate_log_sd = c(2L, 0L),
  rate_neo = c(3L, 0L), beta_simplex = c(4L, 0L), nni = c(5L, 0L),
  spr = c(6L, 0L), weighted_branch = c(12L, 0L), weighted_spr = c(13L, 0L),
  weighted_swap = c(14L, 0L), tbr = c(17L, 0L), slice_tl = c(19L, 0L),
  slice_rl = c(19L, 1L), pspr = c(20L, 0L), joint_tl_rls = c(21L, 0L),
  joint_tl_rl = c(22L, 0L), dirichlet = c(23L, 0L),
  local_dirichlet = c(24L, 0L), mh_logit_p = c(30L, 0L),
  gibbs_p_marginal = c(35L, 0L), joint_tl_rn = c(33L, 0L),
  param_tl = c(40L, 0L), param_rl = c(40L, 1L), param_rls = c(40L, 2L),
  param_rn = c(40L, 3L)
)

test_that("the warm cache never changes a marginal_k chain (#570)", {
  count <- Reduce(`+`, lapply(1:4, function(seed) {
    .ExpectTwin(.kRestoreMoves, seed, 150L)
  }))
  # A rejection restores, so most moves should start warm, and the moves that
  # read or change the cache must each have gone both ways.
  expect_gt(sum(count[, "warm"]), 0.7 * sum(count[, -1]))
  both <- c("tree_length", "rate_loss", "rate_log_sd", "rate_neo", "nni",
            "beta_simplex", "mh_logit_p", "param_tl", "param_rl")
  expect_gt(min(count[both, c("accepted", "rejected")]), 0)
})

test_that("extension moves keep the marginal_k cache (#570)", {
  extScalar <- length(MkPrime:::.kScalarParams)
  moves <- c(.kRestoreMoves[c("tree_length", "rate_loss", "nni",
                              "beta_simplex", "mh_logit_p")],
             list(toy_lambda = c(40L, extScalar), toy_gibbs = c(41L, 0L)))
  count <- .ExpectTwin(moves, 5L, 60L, toy_lik_extension_cpp())
  expect_gt(min(count["toy_lambda", ]), 0)
  expect_gt(count["toy_gibbs", "accepted"], 0)
})

test_that("a rejection restores the marginal_k cache it displaced (#570)", {
  chain <- .RestoreChain(6L)
  Fire <- function(type, idx = 0L, beta = 1, tuning = 0.6) {
    do_move_cpp(chain$dataPtr, chain$statePtr, type, idx, tuning, 5, 3L, beta)
  }
  before <- get_marginal_cache_state(chain$statePtr)
  expect_true(before$charLLReady)
  for (type in c(0L, 2L, 3L, 4L, 5L)) {
    # A strongly tempered-up target rejects; an acceptance would refill.
    for (try in 1:200) if (!Fire(type, beta = 200, tuning = 2)) break
    expect_true(.IsWarm(chain))
  }
  # rate_loss leaves the cache warm whichever way it goes.
  for (beta in c(0, 200)) {
    Fire(1L, beta = beta)
    expect_true(.IsWarm(chain))
    Fire(40L, 1L, beta = beta)
    expect_true(.IsWarm(chain))
  }
})

test_that("no rate_loss move refills the marginal_k cache (#570)", {
  chain <- .RestoreChain(8L)
  Fire <- function(type, idx = 0L, beta = 1, tuning = 0.6) {
    do_move_cpp(chain$dataPtr, chain$statePtr, type, idx, tuning, 5, 3L, beta)
  }
  NCand <- function() get_marginal_cache_state(chain$statePtr)$charLLNCand
  # Return to a p that needs fewer candidates than the cache has gathered: a
  # refill would hold only those.
  filled <- NCand()
  P <- function() get_mcmc_state(chain$statePtr)$p
  p <- P()
  for (try in 1:500) {
    Fire(30L, beta = 0, tuning = 2)
    if (min(NCand() - filled) > 0L && P() > p) break
  }
  gathered <- NCand()
  expect_gt(min(gathered - filled), 0L)
  expect_gt(P(), p)
  for (move in .kRestoreMoves[c("rate_loss", "slice_rl", "param_rl")]) {
    for (beta in c(0, 1, 200)) {
      Fire(move[[1]], move[[2]], beta = beta)
      expect_identical(NCand(), gathered)
    }
  }
})

test_that("a p-move adds only the candidates its cache lacks (#570)", {
  chain <- .RestoreChain(7L)
  twin <- .RestoreChain(7L)
  NCand <- function() get_marginal_cache_state(chain$statePtr)$charLLNCand
  nPartial <- 0L
  gap <- 0
  for (i in 1:60) {
    # Every tenth move starts the cache afresh, so that it can fall short again.
    if (i %% 10L == 1L) {
      invalidate_marginal_cache(chain$statePtr)
      eval_full_loglik_cpp(chain$dataPtr, chain$statePtr)
    }
    held <- NCand()
    invalidate_marginal_cache(twin$statePtr)
    ok <- vapply(list(chain, twin), function(x) {
      set.seed(5700L + i)
      do_move_cpp(x$dataPtr, x$statePtr, 30L, 0L, 1.5, 5, 3L, 0)
    }, logical(1))
    expect_identical(ok[[1]], ok[[2]])
    added <- NCand() - held
    expect_gte(min(added), 0L)
    nPartial <- nPartial + (any(added > 0L) && any(added == 0L))
    invalidate_marginal_cache(twin$statePtr)
    cold <- eval_full_loglik_cpp(twin$dataPtr, twin$statePtr)
    warm <- eval_full_loglik_cpp(chain$dataPtr, chain$statePtr)
    gap <- max(gap, abs(c(warm, get_state_log_lik(chain$statePtr)) - cold))
  }
  expect_lt(gap, 1e-8)
  # Some moves pruned for a few characters while the cache served the others.
  expect_gt(nPartial, 0L)
})
