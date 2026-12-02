#' Exact inclusion probabilities for weighted sampling without replacement
#'
#' Each reader draws `n_read` articles from its pool, one at a time, with probability proportional
#' to the article weights. Returns, for every reader and every target author, the probability that a
#' given article of that author is among the articles the reader sees.
#'
#' @param W Readers x authors matrix of non-negative weights. All articles of an author carry the
#'   author's weight for a given reader. An article with weight 0 is never shown.
#' @param counts Number of articles each author posts (length `ncol(W)`).
#' @param self For each reader, the author (column of `W`) whose articles the reader never sees,
#'   usually the reader's own account; `NA` if none.
#' @param targets Authors (columns of `W`) whose per-article inclusion probabilities are returned.
#' @param n_read Number of articles each reader sees.
#' @param Wz Optional readers x Z matrix of weights for marginal articles: each is evaluated against
#'   the reader's pool but is not added to it (e.g. a test article at position z).
#' @param nodes Gauss-Legendre nodes for the integral over arrival time.
#' @param window Half-width of the integration window, in expected arrivals around `n_read - 1`.
#' @details The integral over arrival time is split into panels wherever a single panel would be
#'   long relative to the time scale of the largest weights or would span many arrivals (small pools,
#'   widely spread weights); where it was split, each panel is checked against a rule with half as
#'   many nodes and bisected until the two agree. In the paper's settings no panel is split. For
#'   readers whose pool is small (fewer than `n_read + window` articles) the probabilities of all
#'   authors are also computed and checked to sum to `n_read`.
#' @return A list with `pi` (readers x targets), `pi_marginal` (readers x Z) and `pool_size`
#'   (positive-weight articles in each reader's pool), and `panels` (quadrature panels per reader).
#' @export
exact_pi <- function(W, counts, self = NA, targets = seq_len(ncol(W)), n_read = 100,
                     Wz = NULL, nodes = 96L, window = 80) {
  W <- as.matrix(W); storage.mode(W) <- "double"
  if (any(!is.finite(W)) || any(W < 0)) stop("weights must be finite and non-negative")
  R <- nrow(W)
  if (length(self) == 1L && R > 1L) self <- rep(self, R)
  if (length(self) != R) stop("self must have one entry per reader (row of W)")
  bad <- !is.na(self) & (self < 1 | self > ncol(W) | self != round(self))
  if (any(bad)) stop("self must be NA or a column of W (1..", ncol(W), ")")
  if (length(counts) != ncol(W) || any(!is.finite(counts)) || any(counts < 0) || any(counts != round(counts)))
    stop("counts must be one non-negative whole number per author (column of W)")
  if (any(counts[targets] < 1)) stop("every target author must post at least one article")
  self0 <- ifelse(is.na(self), -1L, as.integer(self) - 1L)
  if (is.null(Wz)) Wz <- matrix(0, R, 0) else {
    Wz <- as.matrix(Wz); storage.mode(Wz) <- "double"
    if (nrow(Wz) != R) stop("Wz must have one row per reader (row of W)")
    if (any(!is.finite(Wz)) || any(Wz < 0)) stop("weights of marginal articles (Wz) must be finite and non-negative")
  }
  out <- .exact_pi_cpp(W, as.integer(counts), self0, as.integer(targets) - 1L, as.integer(n_read),
                       as.integer(nodes), as.double(window), Wz)
  if (out$n_tail_unconverged > 0)
    warning(sprintf("for %d readers the integration window could not be extended far enough; results may be inaccurate", out$n_tail_unconverged))
  if (out$n_panel_unconverged > 0)
    warning(sprintf("for %d readers some quadrature panels did not converge; results may be inaccurate", out$n_panel_unconverged))
  # Small pools are where quadrature is hardest; there, check that expected impressions add up to n_read.
  small <- which(out$pool_size < n_read + window)
  if (length(small)) {
    all_t <- which(counts > 0)
    chk <- .exact_pi_cpp(W[small, , drop = FALSE], as.integer(counts), self0[small], as.integer(all_t) - 1L,
                         as.integer(n_read), as.integer(nodes), as.double(window), matrix(0, length(small), 0))
    gap <- abs(as.vector(chk$pi %*% counts[all_t]) - n_read)
    if (max(gap) > 1e-8)
      stop(sprintf("expected impressions do not add up to n_read for %d readers (largest gap %.2g); please report this",
                   sum(gap > 1e-8), max(gap)))
    out$pi[small, ] <- chk$pi[, match(targets, all_t), drop = FALSE]      # return the values that were checked
  }
  colnames(out$pi) <- colnames(W)[targets]
  if (ncol(Wz)) colnames(out$pi_marginal) <- colnames(Wz)
  out
}
