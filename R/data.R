#' Empirical distribution of observed state counts (`N_obs`)
#'
#' Tabulated from the transformational character matrices of the `neotrans`
#' project corpus (7,017 informative characters across 87 published
#' morphological matrices).  The pmf is supported on `k >= 2`: an explicit
#' body covers `k = 2, ..., nMax`, and a fitted geometric tail extends to
#' `k > nMax`.
#'
#' Used as the empirical component of the `"empirical_geometric"` `k'` prior
#' (see [MkPrimeModel()]), where the prior on the total number of states is
#' the convolution of this empirical pmf with a `Geometric(p)` prior on the
#' number of unobserved states.
#'
#' Users may supply their own object of class `"MkPrimeEmpiricalPrior"` via
#' [MkPrimeEmpiricalPrior()] and pass it to [MkPrimeModel()] through the
#' `empiricalNObs` argument.
#'
#' @format An object of class `"MkPrimeEmpiricalPrior"`: a list with
#' \describe{
#'   \item{body}{Named numeric vector.  `body[i]` is `P(N_obs = i + 1)` for
#'     `i = 1, ..., nMax - 1`; names are the corresponding `k` values
#'     as strings.}
#'   \item{tail_decay}{Geometric decay rate `q` governing the tail beyond the
#'     body, so `P(N_obs = k + 1) = q * P(N_obs = k)` for `k >= tail_start_k`.}
#'   \item{tail_start_k}{Integer: smallest `k` governed by the tail.}
#'   \item{tail_start_p}{Probability mass at `tail_start_k`.}
#'   \item{nSource}{Number of source characters used to build the body.}
#' }
#'
#' @source `data-raw/empirical_n_obs.R`, run against
#'   `https://github.com/ms609/neotrans`.
#'
#' @seealso [MkPrimeEmpiricalPrior()], [MkPrimeModel()]
#' @family model setup
"empiricalNObs"


#' Construct an empirical prior on observed state counts
#'
#' Build a `"MkPrimeEmpiricalPrior"` object for use as the `empiricalNObs`
#' argument of [MkPrimeModel()].
#'
#' @param body Numeric vector giving the relative weights of
#'   `N_obs = 2, ..., nMax`, whose first entry is positive.
#' @param tail_decay Numeric in `[0, 1)` specifying the decay rate `q` of a
#'   geometric tail beyond `nMax`; `0` gives no tail, and requires `body` to
#'   sum to 1.
#' @param tail_start_k Integer specifying the smallest `k` governed by the
#'   tail; must be `length(body) + 2L`, as the tail is anchored on the last
#'   `body` entry.
#' @param nSource Optional integer.  Number of characters from which the
#'   body was derived (for provenance).
#'
#' @details
#' The tail continues the last entry of `body`, and body and tail are then
#' rescaled together to sum to 1:
#' \deqn{P(N_{obs} = k) = body[k - 1] / T \quad (k = 2, \ldots, nMax)}
#' \deqn{P(N_{obs} = k) = body[nMax - 1] q^{k - nMax} / T \quad (k > nMax)}
#' where \eqn{T = \sum body + body[nMax - 1] q / (1 - q)}.
#' So the `body` of the returned object is `body / T`, not `body` itself, and a
#' last entry of zero leaves no tail.
#'
#' @return An object of class `"MkPrimeEmpiricalPrior"`.
#' @examples
#' # Uniform on k = 2..5, no tail
#' MkPrimeEmpiricalPrior(body = rep(0.25, 4))
#'
#' # Body plus geometric tail
#' MkPrimeEmpiricalPrior(body = c(0.6, 0.3), tail_decay = 0.4)
#' @family model setup
#' @export
MkPrimeEmpiricalPrior <- function(body, tail_decay = 0,
                                   tail_start_k = NULL,
                                   nSource = NA_integer_) {
  if (!is.numeric(body) || length(body) < 1L || !all(is.finite(body)) ||
      any(body < 0)) {
    cli::cli_abort(
      "{.arg body} must be a non-negative, finite numeric vector."
    )
  }
  if (!is.numeric(tail_decay) || length(tail_decay) != 1L ||
      !is.finite(tail_decay) || tail_decay < 0 || tail_decay >= 1) {
    cli::cli_abort("{.arg tail_decay} must be a scalar in [0, 1).")
  }
  nBody <- length(body)
  if (is.null(tail_start_k)) {
    tail_start_k <- nBody + 2L
  }
  tail_start_k <- as.integer(tail_start_k)
  # The anchor below is the mass the tail would carry at nBody + 2. Starting
  # it later still normalises to 1, so nothing downstream errors -- it just
  # translates that mass outward, giving a pmf neither argument describes.
  if (is.na(tail_start_k) || tail_start_k != nBody + 2L) {
    cli::cli_abort(c(
      "{.arg tail_start_k} must be {.val {nBody + 2L}}, one past {.arg body}.",
      x = "Got {.val {tail_start_k}}.",
      i = "The tail's mass is fixed by the last {.arg body} entry and
           {.arg tail_decay}. Starting it further out shifts that mass to
           higher {.var k} rather than rescaling it, so the pmf would not be
           the one {.arg body} and {.arg tail_decay} describe."
    ))
  }

  if (tail_decay > 0 && body[nBody] == 0) {
    cli::cli_warn(c(
      "The last entry of {.arg body} is zero, so there is no tail.",
      i = "The tail continues the last entry: omit trailing zeros."
    ))
  }

  bodySum <- sum(body)
  if (bodySum <= 0) {
    cli::cli_abort("{.arg body} must have positive total mass.")
  }
  if (body[1] == 0) {
    cli::cli_abort(c(
      "{.arg body} must give positive mass to {.code N_obs = 2}.",
      i = "A character with two observed states starts at {.code k' = 2},
           whose prior is {.code P(N_obs = 2)} alone, so the chain would
           start at zero prior probability."
    ))
  }
  if (tail_decay == 0) {
    if (abs(bodySum - 1) > 1e-8) {
      cli::cli_abort(
        "With {.arg tail_decay} = 0, {.arg body} must sum to 1 (got
        {round(bodySum, 6)})."
      )
    }
    tailStartP <- 0
  } else {
    # Normalise: body + geometric tail starting with mass tailStartP must
    # sum to 1.  Free parameter: tailStartP.  Anchor the tail so it
    # continues the body's last value (smooth join).
    anchor <- body[nBody] * tail_decay
    tailMass <- anchor / (1 - tail_decay)
    total <- bodySum + tailMass
    body <- body / total
    tailStartP <- anchor / total
  }

  names(body) <- as.character(seq.int(2L, nBody + 1L))

  structure(
    list(
      body = body,
      tail_decay = tail_decay,
      tail_start_k = tail_start_k,
      tail_start_p = tailStartP,
      nSource = nSource
    ),
    class = "MkPrimeEmpiricalPrior"
  )
}


#' @export
print.MkPrimeEmpiricalPrior <- function(x, ...) {
  cli::cli_h1("MkPrime empirical prior on N_obs")
  cli::cli_ul(c(
    "Body: {.val {length(x$body)}} values, kObs in {names(x$body)[1]}-{names(x$body)[length(x$body)]}",
    "Tail decay: {.val {signif(x$tail_decay, 4)}}",
    "Tail starts at k = {.val {x$tail_start_k}} (mass {.val {signif(x$tail_start_p, 4)}})",
    "Source characters: {.val {x$nSource}}"
  ))
  invisible(x)
}
