#' Prepare morphological data for Mk' analysis
#'
#' Accepts a `phyDat` object and classifies characters into three types:
#' neomorphic (asymmetric binary), transformational (Mk' with inferred k'),
#' or known state space (standard Mk with user-specified k).
#'
#' @param data A `phyDat` object (from \pkg{ape} or \pkg{TreeTools}).
#' @param neomorphic Integer vector of character indices to treat as neomorphic
#'   (asymmetric binary, 0 = absent, 1 = present). Default: none.
#' @param knownStates Named integer vector specifying the known true number of
#'   states for specific characters. Names are character indices (as strings),
#'   values are the true k; an unnamed vector is an error. Characters listed
#'   here use standard Mk(k) with no k' inference.
#'
#' @details
#' Characters not listed in `neomorphic` or `knownStates` are classified as
#' **transformational** and will have their true state count k' inferred under
#' the Mk' model.
#'
#' For each character, the number of observed states (kObs) is computed by
#' counting distinct non-ambiguous states across all taxa.
#'
#' States are identified by their labels, whatever the order of the `phyDat`
#' levels; `-` and `?` are treated as missing data. A neomorphic character
#' labelled other than 0 and 1 takes its lower label as absent, with a warning.
#'
#' If `data` has no `index` attribute (for example, after `subset()`),
#' characters are numbered in the order of its site patterns, each repeated
#' according to its `weight`.
#'
#' @return An object of class `"MkPrimeData"`, a list with components:
#' \describe{
#'   \item{matrix}{Character matrix (nTip x nChar), character states as integers
#'     (0-indexed). `NA` for missing/ambiguous data.}
#'   \item{nTip}{Number of taxa.}
#'   \item{nChar}{Number of characters.}
#'   \item{taxon_names}{Character vector of taxon names.}
#'   \item{type}{Character vector of length nChar: `"neomorphic"`,
#'     `"transformational"`, or `"known"`.}
#'   \item{kObs}{Integer vector: observed state count per character.}
#'   \item{known_k}{Integer vector: known k per character (`NA` for
#'     non-"known" characters).}
#'   \item{levels}{Character state levels from the original phyDat.}
#' }
#'
#' @examples
#' \dontrun{
#' library("TreeTools")
#' data(Lobo.phy)  # example morphological dataset
#' mkd <- MkPrimeData(Lobo.phy)
#' summary(mkd)
#' }
#'
#' @family model setup
#' @export
MkPrimeData <- function(data,
                         neomorphic = integer(0),
                         knownStates = integer(0)) {
  if (!inherits(data, "phyDat")) {
    cli::cli_abort("{.arg data} must be a {.cls phyDat} object.")
  }

  charMatrix <- .PhyDatToIntMatrix(data)
  nTip <- nrow(charMatrix)
  nChar <- ncol(charMatrix)
  taxonNames <- rownames(charMatrix)
  levels <- attr(data, "levels")

  # Validate neomorphic indices
  neomorphic <- as.integer(neomorphic)
  if (length(neomorphic) && (any(neomorphic < 1) || any(neomorphic > nChar))) {
    cli::cli_abort(
      "{.arg neomorphic} indices must be between 1 and {nChar}."
    )
  }

  # Validate knownStates
  if (length(knownStates)) {
    if (is.null(names(knownStates))) {
      cli::cli_abort(c(
        "{.arg knownStates} must be named by character index.",
        "i" = "Use e.g. {.code setNames(rep(4L, nChar), seq_len(nChar))}."
      ))
    }
    ksIdx <- as.integer(names(knownStates))
    if (any(is.na(ksIdx)) || any(ksIdx < 1) || any(ksIdx > nChar)) {
      cli::cli_abort(
        "{.arg knownStates} names must be character indices between 1 and
        {nChar}."
      )
    }
    if (any(knownStates < 2L)) {
      cli::cli_abort("{.arg knownStates} values must be >= 2.")
    }
  } else {
    ksIdx <- integer(0)
  }

  # Check for overlap
  overlap <- intersect(neomorphic, ksIdx)
  if (length(overlap)) {
    cli::cli_abort(
      "Character{cli::qty(length(overlap))}{?s} {.val {overlap}}
      {cli::qty(length(overlap))}appear{?s/} in both {.arg neomorphic} and
      {.arg knownStates}."
    )
  }

  # Compute kObs per character
  kObs <- apply(charMatrix, 2, function(col) {
    length(unique(col[!is.na(col)]))
  })

  origCol <- seq_len(nChar)

  # Drop invariant characters (kObs <= 1) before further validation
  invariant <- which(kObs <= 1L)
  if (length(invariant)) {
    cli::cli_warn(
      "Dropping {length(invariant)} invariant character{?s} (kObs <= 1):
      {?column/columns} {invariant}."
    )
    keep <- setdiff(seq_len(nChar), invariant)
    if (!length(keep)) {
      cli::cli_abort("No variable characters remain after dropping invariants.")
    }
    charMatrix <- charMatrix[, keep, drop = FALSE]
    kObs <- kObs[keep]
    origCol <- keep

    # Remap neomorphic and knownStates indices
    oldToNew <- rep(NA_integer_, nChar)
    oldToNew[keep] <- seq_along(keep)
    neomorphic <- as.integer(na.omit(oldToNew[neomorphic]))
    if (length(ksIdx)) {
      survived <- !is.na(oldToNew[ksIdx])
      newKsIdx <- oldToNew[ksIdx[survived]]
      knownStates <- knownStates[survived]
      names(knownStates) <- as.character(newKsIdx)
      ksIdx <- newKsIdx
    }
    nChar <- length(keep)
  }

  # Validate neomorphic characters are binary (after dropping invariants)
  if (length(neomorphic)) {
    neoNotBinary <- neomorphic[kObs[neomorphic] != 2L]
    if (length(neoNotBinary)) {
      cli::cli_abort(
        "Neomorphic character{cli::qty(length(neoNotBinary))}{?s}
        {.val {neoNotBinary}} {cli::qty(length(neoNotBinary))}{?has/have}
        kObs != 2. The neomorphic model requires exactly 2 observed states."
      )
    }
  }

  # Validate knownStates >= kObs (after dropping invariants)
  if (length(knownStates)) {
    tooSmall <- ksIdx[knownStates < kObs[ksIdx]]
    if (length(tooSmall)) {
      cli::cli_abort(
        "Character{cli::qty(length(tooSmall))}{?s} {.val {tooSmall}}: {.arg knownStates} is less than the
        observed state count (kObs). k must be >= kObs."
      )
    }
  }

  .WarnNeomorphicLabels(data, origCol[neomorphic])

  # Classify characters
  type <- rep("transformational", nChar)
  type[neomorphic] <- "neomorphic"
  if (length(ksIdx)) {
    type[ksIdx] <- "known"
  }

  # Build known_k vector (NA for non-known characters)
  knownK <- rep(NA_integer_, nChar)
  if (length(knownStates)) {
    knownK[ksIdx] <- as.integer(knownStates)
  }

  mkd <- structure(
    list(
      matrix = charMatrix,
      nTip = nTip,
      nChar = nChar,
      taxon_names = taxonNames,
      type = type,
      kObs = kObs,
      known_k = knownK,
      orig_col = origCol,
      levels = levels,
      phyDat = data
    ),
    class = "MkPrimeData"
  )

  mkd$partitions <- .BuildPartitions(mkd)
  mkd
}


.WarnNeomorphicLabels <- function(data, neomorphic) {
  if (!length(neomorphic)) {
    return(invisible())
  }
  labels <- .StateLabels(data)
  codes <- .PhyDatToIntMatrix(data, remap = FALSE)
  odd <- neomorphic[vapply(neomorphic, function(j) {
    !all(labels[codes[, j] + 1L] %in% c("0", "1", NA))
  }, logical(1))]
  if (length(odd)) {
    cli::cli_warn(c(
      "Neomorphic character{cli::qty(length(odd))}{?s} {.val {odd}}
      {cli::qty(length(odd))}{?has/have} states other than 0 (absent) and
      1 (present).",
      "i" = "The lower label is treated as absent."
    ))
  }
}


# coding = "informative" conditions each character on being parsimony-
# informative among its observed tips, so a character that is not has zero
# likelihood under the model; with fewer than four observed tips, the
# correction itself is undefined.
.Informable <- function(mkd) {
  # Return:
  apply(mkd$matrix, 2, function(col) {
    sum(tabulate(col[!is.na(col)] + 1L) >= 2L) >= 2L
  })
}

.DropUninformable <- function(mkd) {
  keep <- .Informable(mkd)
  if (all(keep)) return(mkd)
  if (!any(keep)) {
    cli::cli_abort(
      "No character is parsimony-informative, as
      {.code coding = \"informative\"} requires."
    )
  }
  dropped <- if (is.null(mkd$orig_col)) which(!keep) else mkd$orig_col[!keep]
  cli::cli_inform(
    "Dropping {sum(!keep)} parsimony-uninformative character{?s} (fewer than
    two states each on two or more observed tips): {?column/columns}
    {dropped}."
  )
  .SubsetMkPrimeData(mkd, keep)
}

.SubsetMkPrimeData <- function(mkd, keep) {
  mkd$matrix <- mkd$matrix[, keep, drop = FALSE]
  mkd$nChar <- ncol(mkd$matrix)
  mkd$type <- mkd$type[keep]
  mkd$kObs <- mkd$kObs[keep]
  mkd$known_k <- mkd$known_k[keep]
  mkd$orig_col <- mkd$orig_col[keep]
  mkd$partitions <- .BuildPartitions(mkd)
  mkd
}


#' @export
print.MkPrimeData <- function(x, ...) {
  typeCounts <- table(x$type)
  cli::cli_h2("MkPrimeData: {x$nTip} taxa, {x$nChar} characters")
  for (tp in names(typeCounts)) {
    cli::cli_bullets(c("*" = "{typeCounts[[tp]]} {tp}"))
  }
  nPart <- length(x$partitions)
  cli::cli_bullets(c(
    "i" = "{nPart} partition{?s} (grouped by type and kObs)"
  ))
  kObsRange <- range(x$kObs)
  cli::cli_bullets(c(
    "i" = "kObs range: {kObsRange[1]}\u2013{kObsRange[2]}"
  ))
  invisible(x)
}


#' @export
summary.MkPrimeData <- function(object, ...) {
  cat("MkPrimeData:", object$nTip, "taxa,", object$nChar, "characters\n\n")
  cat("Character types:\n")
  print(table(object$type))
  cat("\nkObs distribution:\n")
  print(table(kObs = object$kObs))
  invisible(object)
}


#' Auto-detect neomorphic character indices
#'
#' Identifies binary characters whose states are `0` (absent) and `1`
#' (present), which are candidates for the asymmetric neomorphic model.
#' Characters that contain state `0` alongside states other than `1` are
#' **not** flagged as neomorphic (they remain transformational by default).
#'
#' @param data A `phyDat` object.
#' @return Integer vector of character indices suitable for the
#'   `neomorphic` argument of [MkPrimeData()].
#' @family model setup
#' @export
AutoDetectNeomorphic <- function(data) {
  if (!inherits(data, "phyDat")) {
    cli::cli_abort("{.arg data} must be a {.cls phyDat} object.")
  }
  mat <- .PhyDatToIntMatrix(data, remap = FALSE)
  lvls <- .StateLabels(data)
  neo <- integer(0)
  for (j in seq_len(ncol(mat))) {
    states <- unique(mat[, j])
    states <- states[!is.na(states)]
    # Map 0-indexed matrix values to level labels
    labels <- lvls[states + 1L]
    # Neomorphic: exactly levels "0" and "1"
    if (length(labels) == 2L && all(sort(labels) == c("0", "1"))) {
      neo <- c(neo, j)
    }
  }
  neo
}


# Labels of the real states, in the order .PhyDatToIntMatrix() codes them:
# numbers by value, then other labels alphabetically in every locale. The order
# of `levels` carries no meaning, and "-" or "?" may be listed there.
.StateLabels <- function(data) {
  labels <- setdiff(attr(data, "levels"), c("-", "?", NA))
  value <- suppressWarnings(as.numeric(labels))
  # Return:
  labels[order(value, labels, method = "radix")]
}


# The site pattern of each character.
.PatternIndex <- function(data) {
  index <- attr(data, "index")
  weight <- attr(data, "weight")
  nr <- attr(data, "nr")
  if (is.null(index)) {
    if (length(weight) != nr || !is.numeric(weight) ||
        !all(is.finite(weight) & weight >= 0 & weight == round(weight))) {
      cli::cli_abort(c(
        "{.arg data} needs a non-negative, whole-number {.field weight} for
        each of its {nr} site pattern{?s}.",
        "i" = "It has no {.field index} attribute to give the pattern of each
               character."
      ))
    }
    return(rep(seq_len(nr), weight))
  }
  if (!is.null(weight) &&
      !isTRUE(all.equal(as.numeric(weight), as.numeric(tabulate(index, nr))))) {
    cli::cli_abort(c(
      "The {.field weight} and {.field index} attributes of {.arg data}
      disagree on how often each site pattern occurs.",
      "i" = "To use the weights, remove the index with
             {.code attr(data, \"index\") <- NULL}; characters are then
             numbered in pattern order."
    ))
  }
  # Return:
  index
}


# Convert phyDat to an integer matrix (0-indexed states, NA for ambiguous)
#
# Each row is a taxon, each column is a character. States are integers
# 0, 1, ..., k-1, indexing .StateLabels(). Ambiguous states (e.g. "?") and
# the gap character ("-") are NA, even where `levels` lists them and their
# contrast row thus maps to a single column.
#
# With `remap = FALSE` the per-column contiguity remap is skipped, so state
# codes index the real levels and keep their labels.
.PhyDatToIntMatrix <- function(data, remap = TRUE) {
  contrast  <- attr(data, "contrast")
  levels    <- attr(data, "levels")
  index     <- .PatternIndex(data)
  nr        <- attr(data, "nr")
  taxa      <- names(data)
  nTip      <- length(taxa)

  # Map: contrast column index (1-based) -> 0-based state, NA for "-" and "?"
  colToState <- match(levels, .StateLabels(data)) - 1L

  # For each allLevel row in the contrast matrix, determine if it resolves to
  # a single real state (exactly one 1 in a real column) or is ambiguous/gap
  singleState <- apply(contrast, 1, function(row) {
    which1 <- which(row == 1)
    if (length(which1) == 1L) colToState[which1] else NA_integer_
  })

  # Build the unique-pattern matrix (nTip x nr)
  patternMat <- matrix(NA_integer_, nrow = nTip, ncol = nr)
  for (i in seq_len(nTip)) {
    patternMat[i, ] <- singleState[data[[i]]]
  }

  # Expand to full character matrix using index
  charMatrix <- patternMat[, index, drop = FALSE]
  rownames(charMatrix) <- taxa

  # Per-character: remap states to contiguous 0-based integers.
  # A character may only use a subset of NEXUS state labels (e.g. {1,2,3}
  # with "0" never observed), leaving state values that exceed kObs - 1 and
  # cause out-of-bounds access in the C++ pruning arrays. For symmetric models
  # (Mk, Mk') the label assignment is arbitrary, so this remapping is valid.
  for (j in if (remap) seq_len(ncol(charMatrix))) {
    col <- charMatrix[, j]
    notNa <- !is.na(col)
    observed <- sort(unique(col[notNa]))
    if (length(observed) == 0L ||
        identical(observed, seq(0L, length(observed) - 1L))) {
      next  # already contiguous and 0-based
    }
    charMatrix[notNa, j] <- match(col[notNa], observed) - 1L
  }

  charMatrix
}
