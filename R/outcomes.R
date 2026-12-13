#' Readouts
#'
#' `outcomes()` gives, for each source, viewers and likes per article per day and the like rate.
#' `gains(base, new)` compares a run (or expected counts) under a baseline with one under a new rule:
#' each source's exposure gain `a`, like-rate gain `g` and likes gain `l = a * g`, and, between a
#' focal group of sources and a comparison group, the relative exposure `A_E`, relative like rate
#' `G` and relative likes `A_L = A_E * G`. Within a group, impressions and likes are summed before
#' the ratio is taken (for example, the two extreme sources pooled).
#'
#' @param x,base,new Objects of class `minirec_counts` from [simulate_model()] or [exact()]: the
#'   baseline first, as in [source_gains()].
#' @param likes For simulations, `"expected"` likes (summed like probabilities; the default, as in
#'   [gains_runs()] and [source_gains()]) or `"realized"` likes. Both estimate the same quantity;
#'   expected likes are less noisy. For expected counts ([exact()]) the two are the same.
#' @export
outcomes <- function(x, likes = c("expected", "realized")) {
  likes <- match.arg(likes); Lm <- if (likes == "realized") x$L else x$P
  e <- colSums(x$E); l <- colSums(Lm)
  data.frame(source = names(e), viewers = e / x$posts, likes = l / x$posts, like_rate = l / e, row.names = NULL)
}

#' @rdname outcomes
#' @param focal,vs Sources (names) of the focal and comparison groups. Default: the source whose
#'   position is nearest the middle of the sources' range, against all other sources; with fewer
#'   than three sources, or two sources equally near the middle, give `focal`.
#' @export
gains <- function(base, new, focal = NULL, vs = NULL, likes = c("expected", "realized")) {
  likes <- match.arg(likes)
  src <- setdiff(colnames(new$E), "ordinary")
  if (is.null(focal)) focal <- default_focal(new$positions[src])
  if (is.null(vs)) vs <- setdiff(src, focal)
  check_groups(focal, vs, src)
  if (!identical(src, setdiff(colnames(base$E), "ordinary"))) stop("the two results have different sources")
  Ln <- if (likes == "realized") new$L else new$P; Lb <- if (likes == "realized") base$L else base$P
  e1 <- colSums(new$E) / new$days; e0 <- colSums(base$E) / base$days           # per day
  l1 <- colSums(Ln) / new$days; l0 <- colSums(Lb) / base$days
  per <- data.frame(source = src, a = (e1 / e0)[src], g = ((l1 / e1) / (l0 / e0))[src], row.names = NULL)
  per$l <- per$a * per$g
  grp <- function(s) c(a = sum(e1[s]) / sum(e0[s]), g = (sum(l1[s]) / sum(e1[s])) / (sum(l0[s]) / sum(e0[s])))
  f <- grp(focal); v <- grp(vs)
  rel <- c(A_E = unname(f["a"] / v["a"]), G = unname(f["g"] / v["g"]))
  rel["A_L"] <- rel[["A_E"]] * rel[["G"]]
  structure(list(per_source = per, focal = focal, vs = vs, relative = rel), class = "minirec_comparison")
}

default_focal <- function(pos) {
  if (is.null(pos) || anyNA(pos)) stop("no source positions to choose the focal source from; give focal (and vs)")
  if (length(pos) < 3) stop("with fewer than three sources there is no middle source; give focal (and vs)")
  d <- abs(pos - (min(pos) + max(pos)) / 2); near <- which(d <= min(d) + 1e-9 * (max(pos) - min(pos)))
  if (length(near) > 1) stop("sources ", paste(names(pos)[near], collapse = " and "), " are equally near the middle; give focal (and vs)")
  names(pos)[near]
}

#' @export
print.minirec_comparison <- function(x, ...) {
  print(x$per_source, digits = 4, row.names = FALSE)
  cat(sprintf("\n%s against %s:  A_E = %.4f   G = %.4f   A_L = %.4f\n", paste(x$focal, collapse = "+"),
              paste(x$vs, collapse = "+"), x$relative["A_E"], x$relative["G"], x$relative["A_L"]))
  invisible(x)
}

#' Gains over several seeds
#'
#' Simulates `base` and `new` for each seed and returns the per-seed [gains()] on the log scale.
#' By default likes are expected likes (summed like probabilities): an unbiased estimate of the same
#' quantity as realized likes, with less noise.
#' With `paired = TRUE` both models use the same seed, so that the same reader meets the same
#' article with the same random numbers under both; otherwise the baseline uses different seeds.
#' @param base,new Models: the baseline first.
#' @param days Days per run.
#' @param seeds Seeds.
#' @param paired Pair the runs.
#' @param likes Expected (default) or realized likes; see [gains()].
#' @param focal,vs As in [gains()]; needed with fewer than three sources or two sources equally near the middle.
#' @param ... Passed to [simulate_model()].
#' @export
gains_runs <- function(base, new, days = 30, seeds = 1:20, paired = TRUE, likes = c("expected", "realized"),
                       focal = NULL, vs = NULL, ...) {
  likes <- match.arg(likes)
  rows <- lapply(seeds, function(s) {
    r1 <- simulate_model(new, days, s, ...); r0 <- simulate_model(base, days, if (paired) s else s + 1e6, ...)
    cmp <- gains(r0, r1, focal = focal, vs = vs, likes = likes)
    c(seed = s, setNames(log(cmp$per_source$a), paste0("log_a_", cmp$per_source$source)),
      setNames(log(cmp$per_source$g), paste0("log_g_", cmp$per_source$source)),
      setNames(log(cmp$relative), paste0("log_", names(cmp$relative))))
  })
  as.data.frame(do.call(rbind, rows))
}

#' Check simulated comparisons against expected values
#'
#' For each quantity, z = (mean over seeds - expected value) / standard error, on the log scale.
#' The chi-square test uses only the sources' log a and log g (the relative quantities are
#' functions of these and would be counted twice).
#' @param runs Output of [gains_runs()].
#' @param expected Output of [gains()] on [exact()] counts.
#' @export
check_against_exact <- function(runs, expected) {
  ex <- c(setNames(log(expected$per_source$a), paste0("log_a_", expected$per_source$source)),
          setNames(log(expected$per_source$g), paste0("log_g_", expected$per_source$source)),
          setNames(log(expected$relative), paste0("log_", names(expected$relative))))
  m <- colMeans(runs[names(ex)]); se <- apply(runs[names(ex)], 2, stats::sd) / sqrt(nrow(runs))
  z <- (m - ex) / se
  base <- grepl("^log_[ag]_", names(z))
  list(table = data.frame(quantity = names(ex), expected = exp(ex), simulated = exp(m), z = z, row.names = NULL),
       max_abs_z = max(abs(z)), chisq = sum(z[base]^2), df = sum(base),
       p_chisq = stats::pchisq(sum(z[base]^2), sum(base), lower.tail = FALSE))
}

#' Gains of test articles
#'
#' For test articles computed with `exact(..., test_at = z)` under a baseline and a new rule: the
#' exposure gain `a`, like-rate gain `g` and likes gain `l` of an article at each position.
#' @param base,new Results of [exact()] with the same `test_at`, the baseline first.
#' @return A data frame with `z`, `a`, `g`, `l`.
#' @examples
#' pop <- uniform_population(n = 97, seed = 1)
#' m1 <- minimal_model(pop, n_read = 20, m_source = 20); m0 <- set_rule(m1, rec_random())
#' z <- seq(0, 1, by = 0.25)
#' test_gains(exact(m0, test_at = z), exact(m1, test_at = z))
#' @export
test_gains <- function(base, new) {
  t0 <- base$test; t1 <- new$test
  if (is.null(t0) || is.null(t1)) stop("compute both results with exact(..., test_at = z)")
  if (!isTRUE(all.equal(t0$z, t1$z))) stop("the two results have different test positions")
  a <- (t1$viewers / new$days) / (t0$viewers / base$days); r0 <- t0$likes / t0$viewers; r1 <- t1$likes / t1$viewers
  data.frame(z = t1$z, a = a, g = r1 / r0, l = a * r1 / r0)
}
