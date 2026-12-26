
# Compute the total log-likelihood for a MkPrimeData object on a tree.
#
# This is the R-level orchestration function that ties together:
# - JC/MkN pruning (per partition)
# - ACRV rate categories
# - Ascertainment bias correction
# - Mk' relabelling correction
#
# For now this is an internal function used for validation. The MCMC engine
# (Phase 3) will call the C++ functions directly for performance.

#' Compute log-likelihood of morphological data on a tree
#'
#' Evaluates the Mk' likelihood \insertCite{Lewis2001}{MkPrime} via
#' Felsenstein pruning \insertCite{Felsenstein1981}{MkPrime}, with optional
#' ACRV \insertCite{Harrison2014}{MkPrime} and ascertainment bias correction.
#'
#' A transformational character's \eqn{k'} is drawn from the \eqn{k'} prior
#' together with its pattern, and an invariant pair goes unrecorded whatever
#' its \eqn{k'}. Its ascertainment correction therefore averages over that
#' prior, given by `model`, `p`, `kprimeAlpha` and `kprimeBeta`:
#' \deqn{\Pr(k', y \mid V) = \pi(k') \Pr(y \mid k') /
#'   \sum_k \pi(k) \Pr(V \mid k),}
#' so the correction does not change with `kPrime`.
#'
#' @references \insertAllCited{}
#' @param tree A `phylo` object (from ape), rooted or unrooted, in which every
#'   internal node has at least two children.
#'   Its tip labels must be the taxa of `mkd`, in any order.
#' @param mkd A `MkPrimeData` object.
#' @param kPrime Integer vector of length `mkd$nChar`. The assumed true number
#'   of states for each character. For "known" characters, this is the fixed k.
#'   For "neomorphic", this must be 2. For "transformational", this is the
#'   current MCMC proposal.
#' @param rate_loss Rate asymmetry for neomorphic characters
#'   (1.0 = symmetric). Default 1.0.
#' @param rate_log_sd Standard deviation of the log-normal ACRV distribution.
#'   0 means no rate variation. Default 0.
#' @param nCat Number of ACRV rate categories. Default 6.
#' @param coding Ascertainment bias correction type. `"none"` for no
#'   correction, `"variable"` for conditioning on variable characters,
#'   `"informative"` for conditioning on parsimony-informative characters
#'   (excludes every pattern in which fewer than two states each occur
#'   twice or more; characters that are not parsimony-informative are
#'   dropped with a message, and every character must be neomorphic or of
#'   known state). Default `"variable"`.
#' @param rate_neo Rate scalar for the neomorphic partition relative to
#'   transformational (which is fixed at 1.0). Default 1.0 (equal rates).
#' @param relabel Logical. Apply Mk' relabelling correction for
#'   transformational characters? `FALSE` gives the standard Mk likelihood
#'   (e.g., for validation against phangorn), and needs `coding = "none"` when
#'   there are transformational characters; for standard Mkv, declare each
#'   character's k through `knownStates` in [MkPrimeData()] instead.
#'   Default `TRUE`.
#' @param model [MkPrimeModel()] object whose \eqn{k'} prior enters the
#'   ascertainment correction of transformational characters.
#' @param p Numeric specifying the `p` of a geometric or empirical geometric
#'   \eqn{k'} prior; `NULL` uses the mean of its prior in `model`.
#' @param kprimeAlpha,kprimeBeta Numeric specifying the shape parameters of a
#'   beta-geometric \eqn{k'} prior.
#'
#' @return Scalar log-likelihood.
#' @family posterior logs
#' @export
MkpLogLikelihood <- function(tree, mkd,
                               kPrime = NULL,
                               rate_loss = 1.0,
                               rate_log_sd = 0,
                               nCat = model$nCat,
                               coding = model$coding,
                               rate_neo = 1.0,
                               relabel = model$relabel,
                               model = MkPrimeModel(),
                               p = NULL,
                               kprimeAlpha = model$kprimeAlpha,
                               kprimeBeta = model$kprimeBeta) {
  if (!inherits(tree, "phylo")) {
    cli::cli_abort("{.arg tree} must be a {.cls phylo} object.")
  }
  if (!inherits(mkd, "MkPrimeData")) {
    cli::cli_abort("{.arg mkd} must be a {.cls MkPrimeData} object.")
  }
  # The ascertainment kernels size their buffers for at most 2 * nTip - 1 nodes.
  if (is.na(.PolytomyCount(tree))) {
    cli::cli_abort(c(
      "{.arg tree} has an internal node with a single child.",
      "i" = "Remove such nodes with {.code ape::collapse.singles(tree)}."
    ))
  }
  edgeLength <- tree$edge.length
  if (length(edgeLength) != nrow(tree$edge) ||
      !all(is.finite(edgeLength) & edgeLength >= 0)) {
    cli::cli_abort(
      "{.arg tree} must have a finite, non-negative length on every edge."
    )
  }
  coding <- match.arg(coding, c("variable", "informative", "none"))
  .CheckTransformationalCoding(coding, relabel, mkd)
  p <- p %||% .DefaultP(model, mkd, coding)
  # Pruning pairs tip i with data row i.
  dataTaxa <- rownames(mkd$matrix)
  if (!identical(tree$tip.label, dataTaxa)) {
    missing <- setdiff(dataTaxa, tree$tip.label)
    extra <- setdiff(tree$tip.label, dataTaxa)
    if (length(missing) || length(extra) || anyDuplicated(tree$tip.label)) {
      cli::cli_abort(c(
        "Tip labels in {.arg tree} do not match taxa in {.arg mkd}.",
        "x" = if (length(missing)) "Not in {.arg tree}: {.val {missing}}.",
        "x" = if (length(extra)) "Not in {.arg mkd}: {.val {extra}}.",
        "i" = "Every taxon in the data must appear once as a tip label."
      ))
    }
    tree <- TreeTools::RenumberTips(tree, dataTaxa)
  }

  if (!is.null(kPrime)) {
    kPrime <- .CheckKPrime(kPrime, mkd)
  }
  if (coding == "informative") {
    if (!is.null(kPrime)) kPrime <- kPrime[.Informable(mkd)]
    mkd <- .DropUninformable(mkd)
  }

  # Default kPrime: use kObs for transformational, known_k for known, 2 for neo
  if (is.null(kPrime)) {
    kPrime <- mkd$kObs
    knownIdx <- which(mkd$type == "known")
    if (length(knownIdx)) {
      kPrime[knownIdx] <- mkd$known_k[knownIdx]
    }
  }

  # Reorder to canonical preorder for callers without the invariant guarantee.
  # The MCMC hot path calls .MkpLogLikelihood() directly and maintains
  # preorder invariant via .InitState() and all topology proposals.
  tree <- TreeTools::Preorder(tree)

  logLik <- .MkpLogLikelihood(tree, mkd, kPrime, rate_loss, rate_log_sd,
                              nCat, coding, rate_neo, relabel, model, p,
                              kprimeAlpha, kprimeBeta)
  # Rounding costs the correction a relative error near 1e-16 / tree length.
  if (coding != "none" && (sum(edgeLength) < 1e-12 || is.nan(logLik) ||
                           isTRUE(logLik == Inf))) {
    cli::cli_abort(c(
      "The likelihood is undefined under {.code coding = \"{coding}\"}.",
      "x" = "Its ascertainment correction divides by the probability of
             retaining a character, which is too close to zero for machine
             precision.",
      "i" = "Are the edge lengths of {.arg tree} vanishingly small?"
    ))
  }
  # Return:
  logLik
}


# Checks that kPrime gives each character a state count its type allows, and
# returns it as integer.
.CheckKPrime <- function(kPrime, mkd) {
  k <- if (is.numeric(kPrime)) suppressWarnings(as.integer(kPrime))
  if (length(k) != mkd$nChar || anyNA(k) || any(k != kPrime)) {
    cli::cli_abort(
      "{.arg kPrime} must give one whole number per character
      ({mkd$nChar} in {.arg mkd})."
    )
  }
  bad <- which(ifelse(mkd$type == "transformational", k < mkd$kObs,
                      k != ifelse(mkd$type == "known", mkd$known_k, 2L)))
  if (length(bad)) {
    cli::cli_abort(c(
      "{.arg kPrime} is invalid for character{cli::qty(length(bad))}{?s} {bad}.",
      "i" = "It must be 2 for neomorphic characters, the known k for known
             characters, and at least the observed state count for
             transformational characters."
    ))
  }
  # Return:
  k
}

# Internal fast-path likelihood — no validation, no reorder.
# INVARIANT: tree$edge must already be in canonical preorder. Guaranteed by
# .InitState() and all topology proposals (C++ preorder_weighted_impl).
# Argument names follow MkpLogLikelihood()'s.
.MkpLogLikelihood <- function(tree, mkd, kPrime, rate_loss, rate_log_sd,
                               nCat, coding, rate_neo, relabel, # nolint: object_name_linter.
                               model, p, kprimeAlpha, kprimeBeta) {
  parent <- tree$edge[, 1]
  child <- tree$edge[, 2]
  edgeLength <- tree$edge.length
  nTip <- length(tree$tip.label)

  # ACRV rate multipliers
  rates <- DiscreteLognormalRates(rate_log_sd, nCat)

  # Audit Issue 1: RB-style partition-rate normalisation. neoScale and
  # transScale make the nChar-weighted mean partition rate equal 1; this
  # gives tree_length a sampler-independent "expected substitutions per
  # character on the average edge" interpretation that matches RevBayes.
  # Degenerate cases (nNeo == 0 or nTrans == 0): rate_neo has no effect,
  # both scales collapse to 1.0.
  partTypes <- vapply(mkd$partitions, function(p) p$type, character(1))
  nCharByPart <- vapply(mkd$partitions, function(p) as.integer(p$nChar),
                        integer(1))
  nNeo   <- sum(nCharByPart[partTypes == "neomorphic"])
  nTrans <- sum(nCharByPart) - nNeo
  if (nNeo == 0L || nTrans == 0L) {
    neoScale   <- 1.0
    transScale <- 1.0
  } else {
    denom <- 1.0 + rate_neo
    nTotal <- as.numeric(nNeo + nTrans)
    neoScale   <- rate_neo / denom * nTotal / nNeo
    transScale <- 1.0       / denom * nTotal / nTrans
  }
  neoEdge   <- edgeLength * neoScale
  transEdge <- edgeLength * transScale
  if (coding != "none" && any(partTypes == "transformational")) {
    model <- .ResolvePriorDefaults(model)
  }

  totalLoglik <- 0.0

  for (part in mkd$partitions) {
    # Prepare tip states: replace NA with -1 for C++
    tipStates <- part$tip_states
    tipStates[is.na(tipStates)] <- -1L
    storage.mode(tipStates) <- "integer"

    nCharPart <- part$nChar

    if (part$type == "neomorphic") {
      # MkN model — apply RB-style neo partition scale (audit Issue 1)
      neoEl <- neoEdge
      rootFreqs <- as.numeric(mkn_stationary_freqs(rate_loss))

      if (rate_log_sd > 0) {
        ll <- pruning_mkn_acrv(parent, child, neoEl,
                               tipStates, rate_loss, rootFreqs, rates)
      } else {
        ll <- pruning_mkn(parent, child, neoEl,
                          tipStates, rate_loss, rootFreqs)
      }

      # Ascertainment correction (uses scaled branches)
      if (coding != "none") {
        puninf <- constant_site_prob_mkn(parent, child, neoEl,
                                         nTip, rate_loss, rootFreqs, rates)
        if (coding == "informative") {
          puninf <- puninf + singleton_site_prob_mkn(
            parent, child, neoEl, nTip, rate_loss, rootFreqs, rates
          )
        }
        ll <- ll - .MaskedAscLog1m(tipStates, puninf, parent, child, neoEl,
                                   nTip, 2L, TRUE, rate_loss, rates, coding)
      }

    } else if (part$type == "known") {
      # Mk: fixed k known per character; collapse all unseen states into a
      # single lumped column.  When the partition has chars of mixed kObs,
      # the SAME collapse with kEff = max_char(kObs) + 1 is exact: JC
      # lumpability holds under any state partition, so chars with smaller
      # kObs simply never populate the upper observed columns. We derive
      # kObsMax from per-char data so future partition refactors that mix
      # kObs (or pack neomorphic + transformational together) keep working.
      kStates <- part$k
      kObsMax <- max(part$kObsPerChar)
      if (kObsMax < kStates) {
        if (rate_log_sd > 0) {
          ll <- pruning_jc_acrv_collapsed(parent, child, transEdge,
                                          tipStates, kStates, kObsMax, rates)
        } else {
          ll <- pruning_jc_collapsed(parent, child, transEdge,
                                     tipStates, kStates, kObsMax)
        }

        if (coding != "none") {
          puninf <- constant_site_prob_jc_collapsed(
            parent, child, transEdge, nTip, kStates, kObsMax, rates
          )
          if (coding == "informative") {
            puninf <- puninf + uninf_nonconst_prob_jc(
              parent, child, transEdge, nTip, kStates, rates
            )
          }
          ll <- ll - .MaskedAscLog1m(tipStates, puninf, parent, child,
                                     transEdge, nTip, kStates, FALSE, 1,
                                     rates, coding)
        }
      } else {
        rootFreqs <- rep(1.0 / kStates, kStates)
        if (rate_log_sd > 0) {
          ll <- pruning_jc_acrv(parent, child, transEdge,
                                tipStates, kStates, rootFreqs, rates)
        } else {
          ll <- pruning_jc(parent, child, transEdge,
                           tipStates, kStates, rootFreqs)
        }

        if (coding != "none") {
          puninf <- constant_site_prob_jc(parent, child, transEdge,
                                          nTip, kStates, rootFreqs, rates)
          if (coding == "informative") {
            puninf <- puninf + uninf_nonconst_prob_jc(
              parent, child, transEdge, nTip, kStates, rates
            )
          }
          ll <- ll - .MaskedAscLog1m(tipStates, puninf, parent, child,
                                     transEdge, nTip, kStates, FALSE, 1,
                                     rates, coding)
        }
      }

    } else {
      # Transformational: sub-group by current kPrime value.
      # Characters with different k' need different JC(k') matrices.
      kPrimePart <- kPrime[part$char_indices]
      ll <- 0.0

      kObsPerCharPart <- part$kObsPerChar
      for (kp in sort(unique(kPrimePart))) {
        cols <- which(kPrimePart == kp)
        subStates <- tipStates[, cols, drop = FALSE]

        # Derive kObsMax from per-char kObs of *this sub-batch* so the
        # dispatch survives future partition refactors that mix kObs.
        kObsMaxSub <- max(kObsPerCharPart[cols])
        if (kObsMaxSub < kp) {
          # State-collapse path: kEff = kObsMaxSub + 1.
          if (rate_log_sd > 0) {
            subLl <- pruning_jc_acrv_collapsed(parent, child, transEdge,
                                               subStates, kp, kObsMaxSub, rates)
          } else {
            subLl <- pruning_jc_collapsed(parent, child, transEdge,
                                          subStates, kp, kObsMaxSub)
          }
        } else {
          rootFreqs <- rep(1.0 / kp, kp)
          if (rate_log_sd > 0) {
            subLl <- pruning_jc_acrv(parent, child, transEdge,
                                      subStates, kp, rootFreqs, rates)
          } else {
            subLl <- pruning_jc(parent, child, transEdge,
                                 subStates, kp, rootFreqs)
          }
        }

        ll <- ll + subLl
      }

      if (coding != "none") {
        logPrior <- .KprimeLogPriorTable(model, p, kprimeAlpha, kprimeBeta)
        ll <- ll - .JointAscLog(tipStates, logPrior, parent, child, transEdge,
                                nTip, rates)
      }

      # Relabelling correction (per character)
      if (relabel) {
        relabelCorr <- mk_prime_relabel_log_batch(
          as.integer(kPrimePart), part$kObs
        )
        ll <- ll + sum(relabelCorr)
      }
    }

    totalLoglik <- totalLoglik + ll
  }

  totalLoglik
}


# Sum over missing-data masks of n_m * log(1 - P_m): the amount the
# ascertainment correction subtracts. A character's ?/- tips are marginalised,
# as it was kept for varying among its observed tips. `puninf` is P for the
# characters with every tip observed.
.MaskedAscLog1m <- function(tipStates, puninf, parent, child, edgeLength,
                            nTip, kStates, neomorphic, rateLoss, rates,
                            coding) {
  missing <- tipStates < 0L
  maskKey <- apply(missing, 2, function(x) paste(which(x), collapse = " "))
  counts <- table(maskKey)
  keys <- names(counts)
  p <- vapply(keys, function(key) {
    if (!nzchar(key)) {
      puninf
    } else {
      asc_site_prob_missing(parent, child, edgeLength, nTip, kStates,
                            neomorphic, rateLoss, rates,
                            missing[, match(key, maskKey)],
                            coding == "informative")
    }
  }, double(1))
  # Return:
  sum(as.integer(counts) * log(1 - p))
}


# log pi(k) for k = 2..K under the k' prior.
.KprimeLogPriorTable <- function(model, p, kprimeAlpha, kprimeBeta) {
  K <- as.integer(model$kprimeTruncK %||% 200L)
  k <- 2:K
  logW <- switch(model$kPrimePrior %||% "geometric",
    geometric = (k - 2) * log1p(-p),
    beta_geometric = lbeta(kprimeAlpha + 1, kprimeBeta + k - 2),
    logseries = k * log(model$kprimeLogseriesC) - log(k),
    empirical_geometric = .LogEmpGeomCapped(model$empiricalNObs, p, K)$logPk[k]
  )
  top <- max(logW)
  # Return:
  logW - top - log(sum(exp(logW - top)))
}


# Sum over missing-data masks of n_m * log D_m, D_m = sum_k pi(k) Pr(V | k, m):
# the amount the joint ascertainment correction subtracts from a
# transformational partition, summing every k in the prior's support.
.JointAscLog <- function(tipStates, logPrior, parent, child, edgeLength, nTip,
                         rates) {
  missing <- tipStates < 0L
  maskKey <- apply(missing, 2, function(x) paste(which(x), collapse = " "))
  counts <- table(maskKey)
  masks <- missing[, match(names(counts), maskKey), drop = FALSE]
  k <- seq_along(logPrior) + 1
  constProb <- lumped_const_probs(parent, child, edgeLength, nTip, rates,
                                  masks * 1L, as.numeric(k))
  # Return:
  sum(as.integer(counts) * log(drop((1 - constProb) %*% exp(logPrior))))
}


# The ascertainment of a transformational character sums over its k', which
# the informative correction cannot yet do, and over labelled patterns, which
# the data record only up to relabelling.
.CheckTransformationalCoding <- function(coding, relabel, mkd) {
  if (identical(coding, "none") || !any(mkd$type == "transformational")) {
    return(invisible())
  }
  if (identical(coding, "informative")) {
    cli::cli_abort(c(
      "{.code coding = \"informative\"} is not yet available for
       transformational characters.",
      "i" = "Use {.code coding = \"variable\"}, or declare the characters
             {.arg neomorphic} or {.arg knownStates} in {.fun MkPrimeData}."
    ))
  }
  if (!isTRUE(relabel)) {
    cli::cli_abort(c(
      "{.code relabel = FALSE} needs {.code coding = \"none\"} when there
       are transformational characters.",
      "i" = "For a standard Mkv likelihood, declare each character's number
             of states with {.arg knownStates} in {.fun MkPrimeData}."
    ))
  }
}


# The mean of p's prior, announced once a session where p sets the
# likelihood.
.DefaultP <- function(model, mkd, coding) {
  hyperA <- model$kprimeHyperA %||% 1
  p <- hyperA / (hyperA + (model$kprimeHyperB %||% 1))
  arm <- model$kPrimePrior %||% "geometric"
  if (coding != "none" && any(mkd$type == "transformational") &&
      arm %in% c("geometric", "empirical_geometric")) {
    cli::cli_inform(
      c("i" = "{.fn MkpLogLikelihood} sets {.arg p} to {p}, the mean of its
               prior in {.arg model}."),
      .frequency = "once", .frequency_id = "MkpLogLikelihood_p"
    )
  }
  # Return:
  p
}
