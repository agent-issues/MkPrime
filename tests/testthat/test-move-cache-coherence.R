# The log-likelihood a state carries must equal a fresh evaluation, whatever
# move ran before (#674). A move that leaves a cache stale is wrong only once a
# later move reads that cache, so each move below is alternated with the
# readers: beta_simplex and nni score through the node CL cache, while an
# integer walk on k' and a rate_loss scale each update the per-partition sums
# of one character type.

.kReaders <- c(beta_simplex = 4L, nni = 5L, kPrime = 7L, rate_loss = 1L)

.CoherenceData <- function() {
  set.seed(674L)
  tips <- paste0("t", 1:8)
  mat <- matrix(sample(0:2, 8 * 12, replace = TRUE), 8, 12,
                dimnames = list(tips, NULL))
  mat[, 1:4] <- rep(c(0, 0, 0, 1, 1, 0, 1, 1,
                      1, 0, 1, 0, 0, 1, 1, 0), 2)
  mat[1:6, 5:12] <- 0:2
  tree <- Preorder(ape::rtree(8L, rooted = FALSE, tip.label = tips,
                              br = function(n) runif(n, 0.05, 0.3)))
  list(tree = tree, mat = mat)
}

.CoherenceChain <- function(...) {
  d <- .CoherenceData()
  model <- MkPrimeModel(...)
  # Informative coding refuses characters whose k' is sampled.
  mkd <- if (identical(model$coding, "informative")) {
    MkPrimeData(MatrixToPhyDat(d$mat), neomorphic = 1:4,
                knownStates = setNames(rep(3L, 8L), 5:12))
  } else {
    MkPrimeData(MatrixToPhyDat(d$mat), neomorphic = 1:4)
  }
  model <- MkPrime:::.FinalizeModel(model, d$tree, mkd)
  state <- MkPrime:::.InitState(d$tree, mkd, model)
  trans <- mkd$type == "transformational"
  state$kPrime[trans] <- state$kPrime[trans] + 1L
  dataPtr <- MkPrime:::.InitMcmcData(mkd, model)
  state$log_prior <- eval_log_prior_cpp(dataPtr,
                                        MkPrime:::.InitMcmcChain(state))
  statePtr <- MkPrime:::.InitMcmcChain(state)
  fill_partition_cache(dataPtr, statePtr)
  allocate_cl_workspace(dataPtr, statePtr)
  # Return:
  list(dataPtr = dataPtr, statePtr = statePtr, trans = which(trans) - 1L,
       Cold = function() .ColdLogLik(dataPtr, statePtr))
}

.CoherencePartitioned <- function(hyperprior = FALSE) {
  d <- .CoherenceData()
  mkd <- MkPrimeData(MatrixToPhyDat(d$mat), neomorphic = 1:4)
  chain <- .PartitionedChain(
    d$tree, mkd, MkPrimeModel(kPrimePrior = "geometric"), rateNeo = 2,
    hyperprior = hyperprior
  )
  # Return:
  c(chain, list(trans = which(mkd$type == "transformational") - 1L,
                Cold = function() .PartitionedLogLik(chain)))
}

# Largest departure of the carried log-likelihood from a fresh one, over
# `nRound` rounds of cache-filling, `type`, and one reader in turn.
#
# A reader repeats at beta = 0 until accepted, so that what it scored reaches
# the state. `type` does likewise in one third of rounds, and otherwise runs
# once at beta = 1 or, to force rejection, 50. Both chains start with every
# sampled k' one above its floor.
.CoherenceDrift <- function(chain, type, idx = 0L, nRound = 48L) {
  Fire <- function(type, idx, beta, maxTry = if (beta == 0) 100L else 1L) {
    for (try in seq_len(maxTry)) {
      if (do_move_cpp(chain$dataPtr, chain$statePtr, type, idx, 0.8, 5, 3L,
                      beta)) {
        return(TRUE)
      }
    }
    # Return:
    FALSE
  }
  KPrime <- function() get_mcmc_state(chain$statePtr)$kPrime[chain$trans + 1L]
  NCached <- function() {
    st <- get_mcmc_state(chain$statePtr)
    # Return:
    st$diagNniPartial + st$diagBsPartial
  }
  drift <- 0
  Check <- function() {
    carried <- get_state_log_lik(chain$statePtr)
    fresh <- c(eval_full_loglik_cpp(chain$dataPtr, chain$statePtr),
               chain$Cold())
    drift <<- max(drift, abs(carried - fresh))
  }
  floorK <- KPrime() - 1L
  readers <- if (length(chain$trans)) .kReaders else .kReaders[-3]
  accepted <- logical(nRound)
  read <- cached <- setNames(integer(length(readers)), names(readers))
  for (i in seq_len(nRound)) {
    at <- (i - 1L) %% length(readers) + 1L
    reader <- readers[[at]]
    if (type == 26L) {
      # A block shift is refused if any k' would fall below its floor, and the
      # prior opposes a shift upwards.
      while (any(low <- KPrime() == floorK)) {
        Fire(7L, chain$trans[[which(low)[[1L]]]], 0)
      }
      Check()
    }
    if (reader %in% c(1L, 7L)) {
      # An accepted cached move empties the per-partition sums. Refilling them
      # rescores the state, so it must follow a check.
      fill_partition_cache(chain$dataPtr, chain$statePtr)
    } else {
      Fire(4L, 0L, 0)
      Check()
    }
    focal <- if (type == 7L) chain$trans[i %% length(chain$trans) + 1L] else idx
    beta <- c(0, 1, 50)[((i - 1L) %/% length(readers)) %% 3L + 1L]
    accepted[i] <- Fire(type, focal, beta)
    Check()
    nCached <- NCached()
    readOk <- Fire(reader, if (reader == 7L) chain$trans[[1L]] else 0L, 0)
    Check()
    if (accepted[i] && readOk) {
      read[at] <- read[at] + 1L
      cached[at] <- cached[at] + (NCached() > nCached)
    }
  }
  # Return:
  list(drift = drift, accepted = sum(accepted), rejected = sum(!accepted),
       read = read, cached = cached[c("beta_simplex", "nni")])
}

# Move code, then the scalar or class index of moves that take one.
.kMhMoves <- list(
  tree_length = 0L, rate_loss = 1L, rate_log_sd = 2L, rate_neo = 3L,
  beta_simplex = 4L, nni = 5L, spr = 6L, kPrime = 7L, scale_p = 8L,
  tbr = 17L, pspr = 20L, joint_tl_rls = 21L, joint_tl_rl = 22L,
  dirichlet_branch = 23L, local_dirichlet = 24L, block_kPrime = 26L,
  mh_logit_p = 30L, joint_tl_rn = 33L,
  scale_param_tl = c(40L, 0L), scale_param_rl = c(40L, 1L),
  scale_param_rls = c(40L, 2L), scale_param_rn = c(40L, 3L)
)
.kSelfAccepting <- list(
  gibbs_spr = 10L, gibbs_subtree_swap = 11L, weighted_branch_lengths = 12L,
  weighted_spr = 13L, weighted_subtree_swap = 14L, block_gibbs_branch = 15L,
  slice_tl = c(19L, 0L), slice_rl = c(19L, 1L), slice_rls = c(19L, 2L),
  slice_rn = c(19L, 3L), gibbs_kPrime = 25L
)

.ExpectCoherent <- function(NewChain, moves, rejects = TRUE, cached = TRUE) {
  for (name in names(moves)) {
    move <- moves[[name]]
    set.seed(6740L)
    result <- .CoherenceDrift(NewChain(), move[[1L]],
                              if (length(move) > 1L) move[[2L]] else 0L)
    expect_lt(result$drift, 1e-8, label = paste(name, "drift"))
    expect_gt(result$accepted, 0, label = paste(name, "acceptances"))
    expect_gt(min(result$read), 0, label = paste(name, "accepted, then read"))
    if (rejects) {
      expect_gt(result$rejected, 0, label = paste(name, "rejections"))
    }
    if (cached) {
      expect_gt(min(result$cached), 0, label = paste(name, "cached reads"))
    }
  }
}

test_that("Metropolis moves keep every likelihood cache coherent (#674)", {
  skip_under_memcheck()
  .ExpectCoherent(function() .CoherenceChain(kPrimePrior = "geometric"),
                  .kMhMoves)
})

test_that("Gibbs and slice moves keep every likelihood cache coherent (#674)", {
  skip_under_memcheck()
  .ExpectCoherent(function() .CoherenceChain(kPrimePrior = "geometric"),
                  .kSelfAccepting, rejects = FALSE)
})

test_that("moves of other priors and codings keep caches coherent (#674)", {
  skip_under_memcheck()
  BetaGeometric <- function() .CoherenceChain(kPrimePrior = "beta_geometric")
  .ExpectCoherent(
    BetaGeometric,
    list(slice_kprime_s = c(29L, 0L), slice_kprime_r = c(29L, 1L)),
    rejects = FALSE
  )
  # The node CL cache is never filled under qHeterogeneity.
  .ExpectCoherent(
    function() .CoherenceChain(kPrimePrior = "geometric",
                               qHeterogeneity = TRUE),
    list(beta_scale = 16L, scale_param_bs = c(40L, 4L)),
    cached = FALSE
  )
  .ExpectCoherent(
    function() .CoherenceChain(coding = "informative"),
    .kMhMoves[c("tree_length", "rate_loss", "rate_log_sd", "rate_neo",
                "beta_simplex", "nni", "spr", "dirichlet_branch")]
  )
})

# Nor is it filled when classes differ in shape or rate.
test_that("moves on partition classes keep caches coherent (#674)", {
  skip_under_memcheck()
  classMoves <- list(class_rate_log_sd_1 = c(31L, 1L),
                     class_rate_log_sd_2 = c(31L, 2L), class_w = 32L)
  .ExpectCoherent(.CoherencePartitioned, c(.kMhMoves, classMoves),
                  cached = FALSE)
  .ExpectCoherent(.CoherencePartitioned, .kSelfAccepting, rejects = FALSE,
                  cached = FALSE)
  .ExpectCoherent(function() .CoherencePartitioned(hyperprior = TRUE),
                  c(classMoves, list(hyper_tau = 34L)), cached = FALSE)
})
