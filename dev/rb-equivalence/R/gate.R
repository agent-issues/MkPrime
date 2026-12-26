# Equivalence gate for the MkPrime vs RevBayes oracle harness
# (agent-issues/MkPrime#216). Depends only on `posterior`, plus `TreeTools` to
# read splits from trees, so it can be tested and applied to recorded rds
# without building MkPrime.

# Every scalar both samplers must log. A missing column is an error, never a
# silently smaller comparison.
ExpectedScalars <- c("tree_length", "rate_log_sd", "rate_loss", "rate_neo")

if (!exists("%||%", mode = "function")) {
  `%||%` <- function(x, y) if (is.null(x)) y else x # nolint: object_name_linter.
}

# Strictly positive with heavy right tails under their LogNormal/Gamma
# priors: compared on the log scale, where a location shift is visible.
LogScaleScalars <- ExpectedScalars

#' Drop the first `frac` of a trace (data frame rows, vector or tree list).
DropBurnin <- function(x, frac = 0.25) {
  n <- if (is.data.frame(x)) nrow(x) else length(x)
  if (n < 4L) return(x)
  keep <- seq.int(floor(n * frac) + 1L, n)
  if (is.data.frame(x)) x[keep, , drop = FALSE] else x[keep]
}

#' Evenly spaced subsample of `n` elements (or rows).
Subsample <- function(x, n) {
  m <- if (is.data.frame(x)) nrow(x) else length(x)
  idx <- round(seq.int(1, m, length.out = n))
  if (is.data.frame(x)) x[idx, , drop = FALSE] else x[idx]
}

#' Stop unless every expected scalar is present in every run.
AssertScalarsPresent <- function(perRun, source, expected = ExpectedScalars) {
  if (!length(perRun)) stop(source, ": no runs")
  for (i in seq_along(perRun)) {
    missingCols <- setdiff(expected, names(perRun[[i]]))
    if (length(missingCols)) {
      stop(source, " run ", i, " lacks expected scalar(s): ",
           paste(missingCols, collapse = ", "))
    }
  }
  invisible(TRUE)
}

#' Iterations x chains matrix of one parameter, each chain thinned evenly to
#' the shortest chain's length (posterior needs equal-length chains).
DrawsMatrix <- function(chains) {
  nMin <- min(lengths(chains))
  if (nMin < 4L) stop("Too few draws per chain (", nMin, ")")
  do.call(cbind, lapply(chains, Subsample, n = nMin))
}

#' One sampler's own convergence on one parameter: rank-normalised split
#' R-hat and bulk ESS across its runs.
#' @param chains List of numeric vectors, one per run.
SamplerConvergence <- function(chains, targetRhat, targetEss) {
  mat <- DrawsMatrix(chains)
  rhat <- posterior::rhat(mat)
  ess <- posterior::ess_bulk(mat)
  list(rhat = rhat, ess = ess,
       passed = is.finite(rhat) && is.finite(ess) &&
         rhat < targetRhat && ess > targetEss)
}

#' Standardised mean-difference test between two samplers.
#'
#' delta = (mean_mk - mean_rb) / pooled posterior SD; its standard error comes
#' from each sampler's Monte Carlo SE of the mean. Fails when |z| exceeds the
#' Bonferroni-corrected two-sided critical value. `mdd` is the smallest shift
#' (in posterior SD) the test detects with probability `power`: a PASS says
#' nothing about shifts smaller than it, so `mdd > tolerance` means the cell
#' is underpowered, not equivalent.
#'
#' @param mkChains,rbChains Lists of numeric vectors, one per run.
#' @param logScale Compare on the log scale (strictly positive parameters).
#' @param alpha Family-wise false-fail rate over `nTests` tests.
MeanShiftTest <- function(mkChains, rbChains, logScale = FALSE,
                          alpha = 0.05, nTests = 1L, power = 0.8,
                          tolerance = 0.25) {
  if (logScale) {
    allDraws <- unlist(c(mkChains, rbChains))
    if (any(!is.finite(allDraws) | allDraws <= 0)) {
      stop("Non-positive draw in a log-scale parameter")
    }
    mkChains <- lapply(mkChains, log)
    rbChains <- lapply(rbChains, log)
  }
  mk <- DrawsMatrix(mkChains)
  rb <- DrawsMatrix(rbChains)
  pooledSd <- sqrt((stats::var(as.vector(mk)) + stats::var(as.vector(rb))) / 2)
  if (!is.finite(pooledSd) || pooledSd <= 0) stop("Zero posterior variance")
  seDiff <- sqrt(posterior::mcse_mean(mk)^2 + posterior::mcse_mean(rb)^2)
  delta <- (mean(mk) - mean(rb)) / pooledSd
  seDelta <- seDiff / pooledSd
  z <- delta / seDelta
  zCrit <- stats::qnorm(1 - alpha / (2 * nTests))
  mdd <- (zCrit + stats::qnorm(power)) * seDelta
  list(delta = delta, seDelta = seDelta, z = z, zCrit = zCrit, mdd = mdd,
       shifted = !is.finite(z) || abs(z) > zCrit,
       underpowered = !is.finite(mdd) || mdd > tolerance)
}

#' Mean absolute deviation from the median, logged, with its Monte Carlo SE.
#'
#' The SE uses the draws' own absolute deviations, so it reflects both their
#' autocorrelation and the weight of the tails. The type-1 median is always a
#' sampled value, so two equally common values do not give a zero SE. `floor`
#' is that median if no draw is below it, else `NA`.
LogSpread <- function(mat) {
  centre <- stats::quantile(mat, 0.5, type = 1, names = FALSE)
  dev <- abs(mat - centre)
  list(est = log(mean(dev)), se = posterior::mcse_mean(dev) / mean(dev),
       floor = if (centre == min(mat)) centre else NA_real_)
}

#' Test for a difference in posterior spread between two samplers.
#'
#' `ratio` is MkPrime's mean absolute deviation from its median over
#' RevBayes'. For posteriors of the same shape this is the ratio of their SDs;
#' unlike an SD ratio, its SE needs only a finite variance and it also responds
#' to heavier tails at equal SD. Fails when |z| of the log ratio exceeds the
#' Bonferroni-corrected critical value. `mdd` is the smallest ratio (> 1)
#' detected with probability `power`, so `mdd > tolerance` is underpowered.
#'
#' If at least half of each sampler's draws share one lowest value (as when CID
#' to the median tree is mostly 0), the spread is just the mean's distance from
#' it. The mean-shift test then settles whether there is enough power: a ratio
#' of two such means grows ever harder to resolve as the posterior concentrates.
#'
#' @inheritParams MeanShiftTest
#' @param logScale Compare logged draws: the ratio is then between log-SDs.
#' @param tolerance Numeric > 1 giving the ratio the test must be able to see.
ScaleShiftTest <- function(mkChains, rbChains, logScale = FALSE,
                           alpha = 0.05, nTests = 1L, power = 0.8,
                           tolerance = 1.25) {
  if (tolerance <= 1) stop("Scale tolerance is a ratio and must exceed 1")
  if (logScale) {
    mkChains <- lapply(mkChains, log)
    rbChains <- lapply(rbChains, log)
  }
  mk <- LogSpread(DrawsMatrix(mkChains))
  rb <- LogSpread(DrawsMatrix(rbChains))
  logRatio <- mk$est - rb$est
  se <- sqrt(mk$se^2 + rb$se^2)
  z <- logRatio / se
  zCrit <- stats::qnorm(1 - alpha / (2 * nTests))
  mdd <- exp((zCrit + stats::qnorm(power)) * se)
  atFloor <- isTRUE(mk$floor == rb$floor)
  list(ratio = exp(logRatio), z = z, zCrit = zCrit, mdd = mdd,
       shifted = !is.finite(z) || abs(z) > zCrit,
       underpowered = !is.finite(mdd) || (mdd > tolerance && !atFloor))
}

#' Splits of every tree in one run, keyed by tip name.
#'
#' @param trees List of `phylo` objects.
#' @param tips Character vector fixing the tip order the keys refer to.
#' @return List: `tree`, the index of the tree holding each split; `key`, a
#' string of `0`/`1` per tip, `0` for `tips[[1]]`; `n`, the number of trees.
TreeSplits <- function(trees, tips) {
  # In chunks: a long RevBayes run holds millions of splits.
  chunks <- split(seq_along(trees), (seq_along(trees) - 1L) %/% 5000L)
  perChunk <- lapply(chunks, function(i) {
    splits <- lapply(i, function(j) {
      tree <- trees[[j]]
      if (!setequal(tree$tip.label, tips)) {
        stop("Tip labels differ between trees: ",
             paste(union(setdiff(tree$tip.label, tips),
                         setdiff(tips, tree$tip.label)), collapse = ", "))
      }
      as.logical(TreeTools::as.Splits(tree, tipLabels = tips))
    })
    nSplits <- vapply(splits, NROW, integer(1))
    members <- do.call(rbind, splits)
    dimnames(members) <- NULL
    members <- members != members[, 1]
    size <- rowSums(members)
    informative <- size > 1L & size < length(tips) - 1L
    bits <- as.data.frame(members[informative, , drop = FALSE] + 0L)
    list(tree = rep(i, nSplits)[informative],
         key = do.call(paste0, unname(as.list(bits))))
  })
  list(tree = unlist(lapply(perChunk, `[[`, "tree"), use.names = FALSE),
       key = unlist(lapply(perChunk, `[[`, "key"), use.names = FALSE),
       n = length(trees))
}

#' Which trees hold each split that some, but not all, of the trees hold.
#'
#' @param mkTrees,rbTrees Lists of runs, each a list of `phylo` objects.
#' @return List of `mk` and `rb`, each a list with one entry per run: `n`, its
#' number of trees, and `hits`, a list giving the indices of the trees that hold
#' each split, named by the tips on the split's smaller side.
SplitIndicators <- function(mkTrees, rbTrees) {
  tips <- sort(mkTrees[[1]][[1]]$tip.label)
  SamplerSplits <- function(runs) {
    nMin <- min(lengths(runs))
    lapply(runs, function(trees) TreeSplits(Subsample(trees, nMin), tips))
  }
  mk <- SamplerSplits(mkTrees)
  rb <- SamplerSplits(rbTrees)
  runs <- c(mk, rb)
  keys <- unique(unlist(lapply(runs, function(run) unique(run$key))))
  count <- Reduce(`+`, lapply(runs, function(run) {
    tabulate(match(run$key, keys), length(keys))
  }))
  keys <- keys[count < sum(vapply(runs, `[[`, integer(1), "n"))]
  labels <- vapply(strsplit(keys, "", fixed = TRUE), function(bits) {
    inside <- bits == "1"
    if (2L * sum(inside) > length(bits)) inside <- !inside
    paste(tips[inside], collapse = "+")
  }, character(1))
  Indicators <- function(run) {
    column <- factor(match(run$key, keys), levels = seq_along(keys))
    list(n = run$n, hits = stats::setNames(split(run$tree, column), labels))
  }
  list(mk = lapply(mk, Indicators), rb = lapply(rb, Indicators))
}

#' Effective sample size of each split's presence/absence trace, at most the
#' number of trees; `NA` for a split that every tree, or no tree, holds.
#' @param which Integer vector selecting the splits to measure.
SplitEss <- function(runs, which = seq_along(runs[[1]]$hits)) {
  nDraws <- sum(vapply(runs, `[[`, integer(1), "n"))
  vapply(which, function(j) {
    traces <- vapply(runs, function(run) {
      replace(double(run$n), run$hits[[j]], 1)
    }, double(runs[[1]]$n))
    min(posterior::ess_mean(traces), nDraws)
  }, double(1))
}

#' Compare the frequency of each split between two samplers.
#'
#' z = (freq_mk - freq_rb) / SE, where the SE takes both samplers to share the
#' mean of the two frequencies and allows for autocorrelation through each
#' split's own ESS. `mdd` is the smallest frequency difference detected with
#' probability `power`.
#'
#' Splits are `tested` if that mean is between `minFreq` and `1 - minFreq`,
#' which includes every split whose sampled frequencies differ by `tolerance`.
#' A slowly mixing split may be rare in the sample but not in the posterior, so
#' the others are still checked for power, at the frequency they would have if
#' one sampler's were `tolerance` and the other's zero.
#'
#' A chain with few excursions into a split tends to underestimate its
#' frequency and overestimate its ESS together. A split whose ESS is below
#' `minEss` in either sampler is therefore `underpowered`, never `shifted`.
#'
#' A sampler that always, or never, has a split says nothing about how fast it
#' mixes over that split. It is given the smallest ESS known for that sampler:
#' that of a tested split, or its `treeEss`.
#'
#' @param indicators List returned by `SplitIndicators()`.
#' @param alpha Family-wise false-fail rate over all splits tested.
#' @param tolerance Frequency difference the test must be able to see.
#' @param mkTreeEss,rbTreeEss Numeric giving the ESS of each sampler's trees.
#' @return Data frame, one row per split. `mkp_ess` and `rb_ess` are lower bounds
#' for an untested split if those bounds already give enough power.
SplitFreqTest <- function(indicators, alpha = 0.05, power = 0.8,
                          tolerance = 0.125, minEss = 256,
                          mkTreeEss = NA_real_, rbTreeEss = NA_real_) {
  Freq <- function(runs) {
    held <- vapply(runs, function(run) lengths(run$hits) / run$n,
                   double(length(runs[[1]]$hits)))
    rowMeans(matrix(held, ncol = length(runs)))
  }
  mkFreq <- Freq(indicators$mk)
  rbFreq <- Freq(indicators$rb)
  pooled <- (mkFreq + rbFreq) / 2
  minFreq <- min(0.05, tolerance / 2)
  # Slack: frequencies are sums of rounded fractions.
  tested <- pooled > minFreq - 1e-9 & pooled < 1 - minFreq + 1e-9

  zCrit <- stats::qnorm(1 - alpha / (2 * max(1L, sum(tested))))
  Se <- function(freq, mkEss, rbEss) {
    sqrt(freq * (1 - freq) * (1 / mkEss + 1 / rbEss))
  }
  Mdd <- function(mkEss, rbEss) {
    (zCrit + stats::qnorm(power)) *
      Se(ifelse(tested, pooled, tolerance / 2), mkEss, rbEss)
  }

  # A split's m rarer states are most autocorrelated in one unbroken visit,
  # which leaves nDraws / m effective draws; estimates fall to about half that,
  # so a third is a safe bound. It spares measuring ESS, which is slow, for most
  # of the thousands of rare splits in a diffuse posterior.
  BoundedEss <- function(runs, freq, treeEss) {
    ess <- 1 / (3 * pmin(freq, 1 - freq))
    ess[tested] <- SplitEss(runs, which(tested))
    known <- c(ess[tested], treeEss)
    known <- known[is.finite(known)]
    constant <- freq %in% c(0, 1)
    ess[constant] <- if (length(known)) min(known) else NA_real_
    ess
  }
  mkEss <- BoundedEss(indicators$mk, mkFreq, mkTreeEss)
  rbEss <- BoundedEss(indicators$rb, rbFreq, rbTreeEss)
  unclear <- which(!tested & Mdd(mkEss, rbEss) > tolerance)
  Measured <- function(ess, runs) {
    measured <- SplitEss(runs, unclear)
    ess[unclear] <- ifelse(is.finite(measured), measured, ess[unclear])
    ess
  }
  mkEss <- Measured(mkEss, indicators$mk)
  rbEss <- Measured(rbEss, indicators$rb)

  z <- ifelse(tested, (mkFreq - rbFreq) / Se(pooled, mkEss, rbEss), NA_real_)
  mdd <- Mdd(mkEss, rbEss)
  slow <- tested & !is.na(z) & pmin(mkEss, rbEss) < minEss
  data.frame(
    split = as.character(names(indicators$mk[[1]]$hits)),
    mkp_freq = mkFreq, rb_freq = rbFreq, delta_freq = mkFreq - rbFreq,
    mkp_ess = mkEss, rb_ess = rbEss, tested = tested,
    z = z, z_crit = rep(zCrit, length(z)), mdd_freq = mdd,
    shifted = tested & !slow & (!is.finite(z) | abs(z) > zCrit),
    underpowered = slow | !is.finite(mdd) | mdd > tolerance,
    row.names = NULL, stringsAsFactors = FALSE
  )
}

#' Gate row, every column `NA` unless given.
GateRow <- function(...) {
  row <- list(
    mkp_rhat = NA_real_, mkp_ess = NA_real_, rb_rhat = NA_real_,
    rb_ess = NA_real_, cross_rhat = NA_real_, scale = NA_character_,
    delta_sd = NA_real_, z = NA_real_, z_crit = NA_real_, mdd_sd = NA_real_,
    tolerance_sd = NA_real_, spread_ratio = NA_real_, spread_z = NA_real_,
    mdd_ratio = NA_real_, tolerance_ratio = NA_real_, n_splits = NA_integer_,
    worst_split = NA_character_, delta_freq = NA_real_, mdd_freq = NA_real_,
    tolerance_freq = NA_real_, verdict = NA_character_, reasons = NA_character_
  )
  given <- list(...)
  stopifnot(names(given) %in% names(row))
  row[names(given)] <- given
  as.data.frame(row, stringsAsFactors = FALSE)
}

#' One gate row summarizing every split compared, and naming one: the most
#' extreme if any differs, otherwise the least precisely compared.
#'
#' `n_splits` counts the splits tested. If no split varies, both samplers hold
#' the same tree throughout, and the row is a PASS.
#' @param splits Data frame returned by `SplitFreqTest()`.
SplitRow <- function(splits, tolerance) {
  if (!nrow(splits)) {
    return(GateRow(n_splits = 0L, tolerance_freq = tolerance,
                   verdict = "PASS", reasons = ""))
  }
  verdict <- if (any(splits$shifted)) "FAIL" else {
    if (any(splits$underpowered)) "UNDERPOWERED" else "PASS"
  }
  shown <- splits[switch(verdict, FAIL = splits$shifted,
                         UNDERPOWERED = splits$underpowered, TRUE), ]
  extremity <- if (verdict == "FAIL") abs(shown$z) else shown$mdd_freq
  extremity[is.na(extremity)] <- Inf
  worst <- shown[which.max(extremity), ]
  GateRow(
    mkp_ess = worst$mkp_ess, rb_ess = worst$rb_ess,
    z = worst$z, z_crit = worst$z_crit, n_splits = sum(splits$tested),
    worst_split = worst$split, delta_freq = worst$delta_freq,
    mdd_freq = worst$mdd_freq, tolerance_freq = tolerance, verdict = verdict,
    reasons = switch(verdict, FAIL = "split_frequency",
                     UNDERPOWERED = "split_power", "")
  )
}

#' Gate row for a parameter that never moves in either sampler (e.g. CID to
#' the median is identically 0 when every sampled tree is the median), where
#' R-hat, ESS and the pooled SD are all undefined. Identical constants are a
#' PASS (nothing to disagree about); different constants are a FAIL.
#' `NULL` if any draw varies, so the usual gate applies
#' (agent-issues/MkPrime#519, RB-247).
ConstantParam <- function(mkChains, rbChains, logScale = FALSE) {
  mkDraws <- unlist(mkChains)
  rbDraws <- unlist(rbChains)
  isConst <- function(x) length(x) > 0L && all(is.finite(x)) && all(x == x[[1]])
  if (!isConst(mkDraws) || !isConst(rbDraws)) return(NULL)
  same <- mkDraws[[1]] == rbDraws[[1]]
  GateRow(
    scale = if (logScale) "log" else "raw",
    delta_sd = if (same) 0 else Inf, z = if (same) 0 else Inf,
    verdict = if (same) "PASS" else "FAIL",
    reasons = if (same) "" else "mean_shift"
  )
}

#' Full gate for one parameter.
#'
#' In order: each sampler's own convergence (on all its post-burn-in draws),
#' cross-sampler rank-normalised R-hat (chains thinned to a common length so
#' neither sampler dominates), the mean-shift test and the scale test.
#' `verdict` is "FAIL" if any check fails, else "UNDERPOWERED" if either test
#' could miss a difference of its tolerance, else "PASS"; `reasons` says which.
#'
#' @param mkChains,rbChains Lists of numeric vectors, one per run.
#' @param nTests Number of tests sharing `alpha`; this function makes two.
#' @return One-row data frame.
GateParam <- function(mkChains, rbChains, targetRhat, targetEss,
                      logScale = FALSE, alpha = 0.05, nTests = 1L,
                      tolerance = 0.25, scaleTolerance = 1.25) {
  constant <- ConstantParam(mkChains, rbChains, logScale)
  if (!is.null(constant)) return(constant)
  mkConv <- SamplerConvergence(mkChains, targetRhat, targetEss)
  rbConv <- SamplerConvergence(rbChains, targetRhat, targetEss)
  nCommon <- min(lengths(c(mkChains, rbChains)))
  crossRhat <- posterior::rhat(DrawsMatrix(
    lapply(c(mkChains, rbChains), Subsample, n = nCommon)
  ))
  crossOk <- is.finite(crossRhat) && crossRhat < targetRhat
  shift <- MeanShiftTest(mkChains, rbChains, logScale = logScale,
                         alpha = alpha, nTests = nTests, tolerance = tolerance)
  spread <- ScaleShiftTest(mkChains, rbChains, logScale = logScale,
                           alpha = alpha, nTests = nTests,
                           tolerance = scaleTolerance)

  failures <- c(
    if (!mkConv$passed) "mkprime_unconverged",
    if (!rbConv$passed) "rb_unconverged",
    if (!crossOk) "cross_rhat",
    if (shift$shifted) "mean_shift",
    if (spread$shifted) "scale_shift"
  )
  weaknesses <- c(
    if (shift$underpowered) "mean_power",
    if (spread$underpowered) "scale_power"
  )
  verdict <- if (length(failures)) "FAIL" else if (length(weaknesses)) {
    "UNDERPOWERED"
  } else "PASS"

  GateRow(
    mkp_rhat = mkConv$rhat, mkp_ess = mkConv$ess,
    rb_rhat = rbConv$rhat, rb_ess = rbConv$ess,
    cross_rhat = crossRhat,
    scale = if (logScale) "log" else "raw",
    delta_sd = shift$delta, z = shift$z, z_crit = shift$zCrit,
    mdd_sd = shift$mdd, tolerance_sd = tolerance,
    spread_ratio = spread$ratio, spread_z = spread$z,
    mdd_ratio = spread$mdd, tolerance_ratio = scaleTolerance,
    verdict = verdict,
    reasons = paste(if (length(failures)) failures else weaknesses,
                    collapse = ";")
  )
}

#' Gate a whole cell: every scalar, CID to the median tree, and every split.
#'
#' `alpha` bounds the chance that any test fails two samplers with the same
#' posterior. A third goes to each kind of test (mean, scale, split frequency),
#' so the number of splits does not affect the power of the other two.
#'
#' @param mkScalars,rbScalars Lists of data frames, one per run.
#' @param mkCid,rbCid Lists of numeric vectors, one per run: CID to the median.
#' @param mkTrees,rbTrees Lists of runs, each a list of `phylo` objects.
#' @return List: `gate`, one row per parameter; `splits`, one row per split.
GateCell <- function(mkScalars, rbScalars, mkCid, rbCid, mkTrees, rbTrees,
                     targetRhat, targetEss, alpha = 0.05, tolerance = 0.25,
                     scaleTolerance = 1.25, splitTolerance = 0.125) {
  params <- c(ExpectedScalars, "cid_to_median")
  Gate <- function(mkChains, rbChains, logScale) {
    GateParam(mkChains, rbChains, targetRhat, targetEss, logScale = logScale,
              alpha = alpha, nTests = 3L * length(params),
              tolerance = tolerance, scaleTolerance = scaleTolerance)
  }
  scalarRows <- lapply(ExpectedScalars, function(p) {
    Gate(lapply(mkScalars, `[[`, p), lapply(rbScalars, `[[`, p),
         p %in% LogScaleScalars)
  })
  cidRow <- Gate(mkCid, rbCid, FALSE)
  splits <- SplitFreqTest(SplitIndicators(mkTrees, rbTrees), alpha = alpha / 3,
                          tolerance = splitTolerance, minEss = targetEss,
                          mkTreeEss = cidRow$mkp_ess, rbTreeEss = cidRow$rb_ess)
  rows <- c(scalarRows, list(cidRow, SplitRow(splits, splitTolerance)))
  list(gate = data.frame(param = c(params, "split_frequencies"),
                         do.call(rbind, rows), stringsAsFactors = FALSE),
       splits = splits)
}

#' One line per reason a gate row did not pass, with the size of each
#' difference, or of the smallest one detectable, against its tolerance.
#' @param row One row of `GateCell()$gate`.
DescribeRow <- function(row) {
  Describe <- function(reason) switch(
    reason,
    mkprime_unconverged = sprintf("MkPrime R-hat %.3f, ESS %.0f",
                                  row$mkp_rhat, row$mkp_ess),
    rb_unconverged = sprintf("RevBayes R-hat %.3f, ESS %.0f",
                             row$rb_rhat, row$rb_ess),
    cross_rhat = sprintf("cross-sampler R-hat %.3f", row$cross_rhat),
    mean_shift = sprintf("means differ by %+.3f SD (z = %.1f)",
                         row$delta_sd, row$z),
    scale_shift = sprintf("MkPrime spread %.2fx RevBayes' (z = %.1f)",
                          row$spread_ratio, row$spread_z),
    split_frequency = sprintf(
      "split %s: MkPrime - RevBayes frequency %+.3f (z = %.1f)",
      row$worst_split, row$delta_freq, row$z
    ),
    mean_power = sprintf("smallest detectable shift %.2f SD, tolerance %.2f",
                         row$mdd_sd, row$tolerance_sd),
    scale_power = sprintf(
      "smallest detectable spread ratio %.2f, tolerance %.2f",
      row$mdd_ratio, row$tolerance_ratio
    ),
    split_power = sprintf(
      paste0("split %s: ESS %.0f (MkPrime), %.0f (RevBayes); smallest ",
             "detectable frequency difference %.3f, tolerance %.3f"),
      row$worst_split, row$mkp_ess, row$rb_ess, row$mdd_freq, row$tolerance_freq
    )
  )
  reasons <- strsplit(row$reasons, ";", fixed = TRUE)[[1]]
  paste0(row$param, " [", reasons, "]: ",
         vapply(reasons, Describe, character(1), USE.NAMES = FALSE))
}

#' Stop unless the MkPrime run met the targets the gate applies: it must have
#' stopped on convergence, not on time or iterations, and been asked for at
#' least the gate's R-hat and ESS.
AssertMkRunTargets <- function(posterior, targetRhat, targetEss) {
  reason <- posterior$stop_reason %||% NA_character_
  if (!identical(reason, "converged")) {
    stop("MkPrime run stopped on '", reason, "', not on convergence; ",
         "rerun with a longer --max-time.")
  }
  runRhat <- posterior$mcmc$maxRhat %||% Inf
  runEss <- posterior$mcmc$minEss %||% 0
  if (runRhat > targetRhat || runEss < targetEss) {
    stop(sprintf(paste0(
      "MkPrime run targeted maxRhat = %g, minEss = %g, looser than the ",
      "gate's %g / %g; rerun run_mkprime.R with --rhat/--ess at least as strict."
    ), runRhat, runEss, targetRhat, targetEss))
  }
  invisible(TRUE)
}

#' Model settings both samplers must share, read from a MkPrimeModel object.
MkModelSpec <- function(model) {
  if (!inherits(model, "MkPrimeModel")) stop("MkModelSpec needs a MkPrimeModel")
  list(
    coding = model$coding,
    nCat = as.integer(model$nCat),
    treeLengthShape = as.numeric(model$treeLengthShape),
    treeLengthRate = as.numeric(model$treeLengthRate),
    rateLogSdShape = as.numeric(model$rateLogSdShape),
    rateLogSdRate = as.numeric(model$rateLogSdRate),
    rateLossMeanlog = as.numeric(model$rateLossMeanlog),
    rateLossSdlog = as.numeric(model$rateLossSdlog),
    rateNeoMeanlog = as.numeric(model$rateNeoMeanlog),
    rateNeoSdlog = as.numeric(model$rateNeoSdlog)
  )
}

#' The same settings, parsed from the rendered RevBayes model script that RB
#' actually ran. Stops if any expected declaration is absent or has changed
#' form, so a template edit fails loudly instead of drifting.
#' @param rev Character: the model script's lines or text.
RevModelSpec <- function(rev) {
  rev <- paste(rev, collapse = "\n")
  num <- "([-+]?[0-9.]+(?:[eE][-+]?[0-9]+)?)"
  Grab <- function(pattern, what, n = 1L) {
    m <- regmatches(rev, regexec(pattern, rev, perl = TRUE))[[1]]
    if (length(m) < n + 1L) stop("RevModelSpec: cannot find ", what)
    as.numeric(m[seq_len(n) + 1L])
  }
  shape <- Grab(paste0("(?m)^\\s*gamma_shape\\s*<-\\s*", num, "\\s*$"),
                "gamma_shape")
  steps <- Grab(paste0("(?m)^\\s*exp_steps\\s*<-\\s*", num, "\\s*$"),
                "exp_steps")
  if (!grepl(paste0("tree_length\\s*~\\s*dnGamma\\(\\s*shape\\s*=\\s*gamma_shape",
                    "\\s*,\\s*rate\\s*=\\s*gamma_shape\\s*/\\s*exp_steps\\s*\\)"),
             rev, perl = TRUE)) {
    stop("RevModelSpec: tree_length prior is not ",
         "dnGamma(shape = gamma_shape, rate = gamma_shape / exp_steps)")
  }
  logSd <- Grab(paste0("rate_log_sd\\s*~\\s*dnGamma\\(\\s*", num, "\\s*,\\s*",
                       num, "\\s*\\)"), "rate_log_sd prior", 2L)
  LognormalPrior <- function(par) {
    Grab(paste0(par, "\\s*~\\s*dnLognormal\\(\\s*mean\\s*=\\s*", num,
                "\\s*,\\s*sd\\s*=\\s*", num, "\\s*\\)"),
         paste(par, "prior"), 2L)
  }
  loss <- LognormalPrior("rate_loss")
  neo <- LognormalPrior("rate_neo")
  nCat <- Grab("fnDiscretizeDistribution\\(.*,\\s*([0-9]+)\\s*\\)",
               "fnDiscretizeDistribution category count")
  coding <- unique(regmatches(
    rev, gregexpr('coding\\s*=\\s*"[^"]*"', rev, perl = TRUE)
  )[[1]])
  coding <- unique(sub('.*"([^"]*)"', "\\1", coding))
  if (length(coding) != 1L) {
    stop("RevModelSpec: expected one coding across all dnPhyloCTMC, found ",
         if (length(coding)) paste(coding, collapse = ", ") else "none")
  }
  list(
    coding = coding,
    nCat = as.integer(nCat),
    treeLengthShape = shape,
    treeLengthRate = shape / steps,
    rateLogSdShape = logSd[[1]],
    rateLogSdRate = logSd[[2]],
    rateLossMeanlog = loss[[1]],
    rateLossSdlog = loss[[2]],
    rateNeoMeanlog = neo[[1]],
    rateNeoSdlog = neo[[2]]
  )
}

#' Stop unless both rds carry the same model settings and burn-in fraction.
AssertSameSetup <- function(mk, rb) {
  if (is.null(mk$model_spec) || is.null(rb$model_spec)) {
    stop("model_spec missing from mkprime and/or rb rds; rerun ",
         "run_mkprime.R / post_rb.R (agent-issues/MkPrime#216).")
  }
  same <- all.equal(mk$model_spec, rb$model_spec)
  if (!isTRUE(same)) {
    stop("Model settings differ between samplers: ",
         paste(same, collapse = "; "))
  }
  if (is.null(mk$burnin_frac) || is.null(rb$burnin_frac) ||
      !identical(mk$burnin_frac, rb$burnin_frac)) {
    stop("burnin_frac missing or unequal (mkprime: ",
         format(mk$burnin_frac %||% "NULL"), ", rb: ",
         format(rb$burnin_frac %||% "NULL"), ").")
  }
  invisible(TRUE)
}

#' Row-bind onto an existing CSV, replacing rows with the same key and
#' filling columns either side lacks with NA.
AppendCsv <- function(df, path, keyCols = c("pid", "model", "param", "source")) {
  if (file.exists(path)) {
    existing <- utils::read.csv(path, stringsAsFactors = FALSE)
    keyCols <- intersect(keyCols, intersect(names(df), names(existing)))
    existing <- existing[!do.call(paste, existing[, keyCols, drop = FALSE]) %in%
                         do.call(paste, df[, keyCols, drop = FALSE]), ,
                         drop = FALSE]
    for (col in setdiff(names(df), names(existing))) existing[[col]] <- rep(NA, nrow(existing))
    for (col in setdiff(names(existing), names(df))) df[[col]] <- rep(NA, nrow(df))
    df <- rbind(existing, df[, names(existing)])
  }
  utils::write.csv(df, path, row.names = FALSE)
  invisible(path)
}
