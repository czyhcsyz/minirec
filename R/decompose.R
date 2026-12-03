#' Decompose each source's gains into who it reaches and how they respond
#'
#' For each reader i and source j, take the impressions under the baseline, `n0[i, j]`, and under
#' the new rule, `n1[i, j]`, and the like probability `p[i, j]`. A source's exposure gain and
#' like-rate gain are
#'
#' `a = sum(n1) / sum(n0)`,  `g = (sum(n1 * p) / sum(n1)) / (sum(n0 * p) / sum(n0))`,
#'
#' and, when both rules reach the same readers and leave like probabilities unchanged,
#'
#' `g = 1 + rho0 * CV0(h) * CV0(p)`,
#'
#' where `h = n1 / n0` is how much the new rule multiplies a reader's impressions, readers are
#' weighted by `n0`, `CV0` is the weighted coefficient of variation (standard deviation over mean)
#' and `rho0` the weighted correlation. `CV0(p)` says how much the source's readers differ in like
#' probability, relative to their average; `CV0(h)` how unequally the new rule multiplies their
#' impressions; `rho0` how closely the two are aligned.
#'
#' Two cases add terms, and both are reported:
#' * Like probabilities that differ between the rules (`p1` not equal to `p`) add a response term
#'   `b = E1[p1 - p] / E0[p]`, with `E1` weighting readers by impressions under the new rule.
#' * Readers the new rule reaches but the baseline never does make up a share `s` of the new
#'   impressions. Then `a = a_reached / (1 - s)` and
#'   `g = g_reached + s * (rate_new_readers - rate_reached) / E0[p]`, where `g_reached` is
#'   `1 + rho0 * CV0(h) * CV0(p) + b` computed over the readers the baseline reaches.
#'
#' Groups of sources (such as the two extremes) are pooled over all their reader-source pairs.
#'
#' @section Simulated counts:
#' With simulation results, like rates use expected likes (summed like probabilities), not realized
#' likes; counts are taken per day, so runs of different lengths, or a run and [exact()] counts, can
#' be compared. The gains `a` and `g` show no measurable bias from simulated counts, but the factors
#' do: noise in each reader's `h` inflates `CV0(h)` and pulls `rho0` toward zero, while their
#' product stays exact.
#' Use expected counts ([exact()]) where possible; otherwise pass several runs as lists, which are
#' summed before the factors are computed. Paired runs (the same seed under both rules) help most.
#' In the paper's example population (`example_counts.csv`), one 30-day run under each rule
#' inflates the center's `CV0(h)` by about 5\% if the runs are independent and 0.8\% if they are
#' paired (the extremes': 0.4\% and 0.2\%), and lowers `rho0` by about as much; with one-day runs
#' the center's `CV0(h)` is inflated by about 100\% and 23\%. Summing 20 paired 30-day runs leaves
#' 0.1\%. `a`, `g` and `CV0(p)` show no systematic error in any of these settings.
#'
#' Readers with no baseline impressions in the runs are counted as "new readers" (`new_share`), but
#' the baseline may reach them with a small probability; only expected counts separate the two.
#'
#' With an update component, `p` and `p1` are each reader's like probability averaged over the
#' impressions of the whole run. The identities still hold exactly, but `b` then also contains how
#' the two rules spread their impressions over days: positions that drift in the same way under
#' both rules give `b` different from 0.
#'
#' @param n0,n1 Impressions under the baseline and under the new rule: readers x sources matrices
#'   with source names as column names, or [exact()] / [simulate_model()] results, or lists of
#'   simulation results (summed). Matrices are matched by source names and, if they have row
#'   names, by reader names. With results, the like probabilities are taken from them.
#' @param p Like probabilities under the baseline (readers x sources). Not needed with results.
#' @param p1 Like probabilities under the new rule; default `p`.
#' @param focal,vs Sources pooled into the focal and comparison groups. With results, the default
#'   is the source nearest the middle of the sources' range against all others; with matrices give
#'   them, or give `positions`.
#' @param positions Named source positions, used only to choose the default `focal`.
#' @return An object of class `minirec_decomposition`: `table` (one row per source and per pooled
#'   group), `relative` (`A_E`, `G`, `A_L` of focal against vs), `focal`, `vs`, and `runs` (number
#'   of simulation runs behind the counts; 0 for expected counts).
#' @examples
#' # Expected counts for the paper's example population (Table A1), one row per reader and source
#' d <- read.csv(system.file("extdata", "example_counts.csv", package = "minirec"))
#' source_gains(n0 = xtabs(n0 ~ reader + source, d), n1 = xtabs(n1 ~ reader + source, d),
#'              p = xtabs(p ~ reader + source, d), focal = "center")
#'
#' # From models
#' pop <- two_group(mu = 0.2, n = 97, seed = 1)
#' m1 <- minimal_model(pop, n_read = 20, m_source = 20)
#' m0 <- set_rule(m1, rec_random())
#' source_gains(n0 = exact(m0), n1 = exact(m1))
#' @export
source_gains <- function(n0, n1, p = NULL, p1 = NULL, focal = NULL, vs = NULL, positions = NULL) {
  runs <- 0
  if (is_result(n0) || is_result(n1)) {
    if (!(is_result(n0) && is_result(n1))) stop("give both n0 and n1 as results, or both as matrices")
    if (!is.null(p) || !is.null(p1)) stop("with results, like probabilities are taken from the results; drop p and p1")
    b0 <- sum_runs(n0); b1 <- sum_runs(n1); runs <- max(b0$runs, b1$runs)
    src <- setdiff(colnames(b0$E), "ordinary")
    if (!identical(src, setdiff(colnames(b1$E), "ordinary")) || !identical(rownames(b0$E), rownames(b1$E)))
      stop("the two results have different readers or sources")
    if (is.null(positions)) positions <- b1$positions
    p <- b0$P[, src, drop = FALSE] / b0$E[, src, drop = FALSE]
    p1 <- b1$P[, src, drop = FALSE] / b1$E[, src, drop = FALSE]
    n0 <- b0$E[, src, drop = FALSE] / b0$days; n1 <- b1$E[, src, drop = FALSE] / b1$days   # impressions per day
  } else {
    if (is.null(p)) stop("give the like probabilities p")
    mats <- align_by_names(list(n0 = n0, n1 = n1, p = p, p1 = if (is.null(p1)) p else p1))
    n0 <- mats$n0; n1 <- mats$n1; p <- mats$p; p1 <- mats$p1
    if (any(n0 < 0 | n1 < 0, na.rm = TRUE) || anyNA(n0) || anyNA(n1)) stop("impressions must be non-negative numbers")
    if (any(p < 0 | p > 1, na.rm = TRUE) || any(p1 < 0 | p1 > 1, na.rm = TRUE)) stop("like probabilities must be in [0, 1]")
    src <- colnames(n0)
  }
  if (is.null(focal)) {
    if (is.null(positions)) stop("give focal (and vs), or the sources' positions")
    focal <- default_focal(positions[src])
  }
  if (is.null(vs)) vs <- setdiff(src, focal)
  check_groups(focal, vs, src)
  sets <- c(stats::setNames(as.list(src), src), list(focal, vs))
  names(sets)[length(src) + 1:2] <- c(paste(focal, collapse = "+"), paste(vs, collapse = "+"))
  sets <- sets[!duplicated(names(sets))]
  rows <- lapply(sets, function(s) decompose_pairs(n0[, s], n1[, s], p[, s], p1[, s]))
  tab <- data.frame(group = names(sets), do.call(rbind, rows), row.names = NULL)
  f <- rows[[paste(focal, collapse = "+")]]; v <- rows[[paste(vs, collapse = "+")]]
  rel <- c(A_E = f[["a"]] / v[["a"]], G = f[["g"]] / v[["g"]]); rel["A_L"] <- rel[["A_E"]] * rel[["G"]]
  structure(list(table = tab, relative = rel, focal = focal, vs = vs, runs = runs),
            class = "minirec_decomposition")
}

## put matrices on the same source (column) and reader (row) order, by name
align_by_names <- function(mats) {
  mats <- lapply(mats, as.matrix)
  cn <- colnames(mats$n0)
  if (is.null(cn) || anyDuplicated(cn)) stop("n0 needs distinct source names as column names")
  for (k in names(mats)) {
    m <- mats[[k]]
    if (is.null(colnames(m)) || !setequal(colnames(m), cn) || ncol(m) != length(cn))
      stop(k, " must have the same source names (column names) as n0: ", paste(cn, collapse = ", "))
    m <- m[, cn, drop = FALSE]
    rn0 <- rownames(mats$n0)
    if (!is.null(rn0) && !is.null(rownames(m))) {
      if (!setequal(rownames(m), rn0) || nrow(m) != length(rn0)) stop(k, " must have the same readers (row names) as n0")
      m <- m[rn0, , drop = FALSE]
    } else if (nrow(m) != nrow(mats$n0)) stop(k, " must have as many readers (rows) as n0")
    mats[[k]] <- m
  }
  if (anyNA(mats$n0) || anyNA(mats$n1) || any(mats$n0 < 0) || any(mats$n1 < 0)) stop("impressions must be non-negative numbers")
  if (any(mats$p < 0 | mats$p > 1, na.rm = TRUE) || any(mats$p1 < 0 | mats$p1 > 1, na.rm = TRUE))
    stop("like probabilities must be in [0, 1]")
  mats
}

## focal and comparison groups: non-empty, disjoint, made of sources
check_groups <- function(focal, vs, src) {
  if (!length(focal) || !length(vs)) stop("focal and vs must each contain at least one source")
  if (!all(c(focal, vs) %in% src)) stop("focal and vs must be source names: ", paste(src, collapse = ", "))
  if (length(intersect(focal, vs))) stop("focal and vs must not share sources: ", paste(intersect(focal, vs), collapse = ", "))
}

## a, g and their factors for one source or one pooled group (vectors over reader-source pairs)
decompose_pairs <- function(n0, n1, p0, p1) {
  n0 <- as.vector(n0); n1 <- as.vector(n1); p0 <- as.vector(p0); p1 <- as.vector(p1)
  t0 <- sum(n0); t1 <- sum(n1)
  if (t0 <= 0) stop("a source has no impressions under the baseline")
  if (anyNA(p0[n0 > 0]) || anyNA(p1[n1 > 0])) stop("like probabilities are missing where there are impressions")
  reached <- n0 > 0
  rate0 <- sum(n0[reached] * p0[reached]) / t0
  rate1 <- if (t1 > 0) sum(n1[n1 > 0] * p1[n1 > 0]) / t1 else NA_real_
  w <- n0[reached] / t0; h <- n1[reached] / n0[reached]; q <- p0[reached]
  Eh <- sum(w * h); Ep <- rate0
  cv_h <- sqrt(sum(w * (h - Eh)^2)) / Eh; cv_p <- sqrt(sum(w * (q - Ep)^2)) / Ep
  cov_term <- sum(w * (h - Eh) * (q - Ep)) / (Eh * Ep)
  rho <- if (cv_h > 0 && cv_p > 0) cov_term / (cv_h * cv_p) else NA_real_
  m1 <- reached & n1 > 0
  b <- if (any(m1)) sum(n1[m1] * (p1[m1] - p0[m1])) / sum(n1[m1]) / Ep else 0
  s <- if (t1 > 0) sum(n1[!reached]) / t1 else 0
  newr <- !reached & n1 > 0
  c(a = t1 / t0, like_rate_base = rate0, like_rate_new = rate1, g = rate1 / rate0,
    rho0 = rho, cv0_h = cv_h, cv0_p = cv_p, b = b, new_share = s,
    g_reached = 1 + cov_term + b,
    like_rate_new_readers = if (any(newr)) sum(n1[newr] * p1[newr]) / sum(n1[newr]) else NA_real_)
}

is_result <- function(x) inherits(x, "minirec_counts") || (is.list(x) && length(x) && !is.data.frame(x) &&
                                                            all(vapply(x, inherits, NA, "minirec_counts")))

## sum the counts of a list of simulation runs (or return a single result as is)
sum_runs <- function(x) {
  if (inherits(x, "minirec_counts")) return(c(x, runs = if (x$type == "exact") 0 else 1))
  if (any(vapply(x, function(r) r$type == "exact", NA))) stop("pass expected counts on their own, not in a list")
  out <- x[[1]]
  for (r in x[-1]) {
    if (!identical(dimnames(r$E), dimnames(out$E))) stop("the runs have different readers or sources")
    out$E <- out$E + r$E; out$P <- out$P + r$P; out$L <- out$L + r$L
    out$days <- out$days + r$days; out$posts <- out$posts + r$posts
  }
  c(out, runs = length(x))
}

#' @export
print.minirec_decomposition <- function(x, digits = 3, ...) {
  tab <- x$table
  keep <- c("group", "a", "like_rate_base", "like_rate_new", "g", "rho0", "cv0_h", "cv0_p")
  extra <- c(if (any(abs(tab$b) > 1e-12)) "b", if (any(tab$new_share > 0)) c("new_share", "g_reached", "like_rate_new_readers"))
  print(format(tab[c(keep, extra)], digits = digits), row.names = FALSE)
  cat(sprintf("\n%s against %s:  A_E = %.3f   G = %.3f   A_L = %.3f\n", paste(x$focal, collapse = "+"),
              paste(x$vs, collapse = "+"), x$relative["A_E"], x$relative["G"], x$relative["A_L"]))
  if (x$runs > 0) {
    cat(sprintf("Counts from %d simulation run(s): a and g are unbiased, but noise inflates cv0_h and pulls rho0 toward 0.\n",
                x$runs))
    if (any(tab$new_share > 0))
      cat("new_share counts readers with no baseline impressions in these runs; the baseline may still reach some of them.\n")
  }
  invisible(x)
}
