#' Populations
#'
#' A population is a data frame with one row per user: `id`, position `x` in \[0, 1\], `role`
#' ("source" or "ordinary"; [separate_roles()] adds "reader" and "poster"), `name`, and the logicals `reads` and `posts`. Sources are ordinary
#' users in every respect except that, by default, they post more. Users may carry further columns
#' (for example `x_hat`, a position estimate that a rule uses instead of `x`).
#'
#' @param x Positions of the ordinary users.
#' @param sources Positions of the sources, named (default: left, center and right at 0, 0.5, 1).
#' @return A data frame of class `recgain_population`.
#' @export
population <- function(x, sources = c(left = 0, center = 0.5, right = 1)) {
  if (is.null(names(sources))) names(sources) <- paste0("source", seq_along(sources))
  if (anyDuplicated(names(sources)) || any(names(sources) %in% c("", "ordinary")))
    stop("sources need distinct names other than \"ordinary\" (used for all other authors)")
  ns <- length(sources); n <- ns + length(x)
  p <- data.frame(id = seq_len(n), x = c(unname(sources), x),
                  role = c(rep("source", ns), rep("ordinary", length(x))),
                  name = c(names(sources), rep(NA_character_, length(x))),
                  reads = TRUE, posts = TRUE, stringsAsFactors = FALSE)
  class(p) <- c("recgain_population", "data.frame")
  p
}

#' @describeIn population Two groups of ordinary users, as in the paper's two-group family: the left
#'   group is drawn from a normal distribution with mean `mu` and standard deviation `sd`, truncated to
#'   `[max(0, mu - h), min(0.49, mu + h)]` with `h = max(0.04, min(0.15, 0.49 - mu))`; the right group
#'   is its mirror image around 0.5. The family is the paper's, but these are not the paper's draws
#'   (read those with [read_population()]).
#' @param mu Center of the left group.
#' @param sd Standard deviation before truncation.
#' @param n Number of ordinary users; the left group gets `floor(n / 2)`, the right group the rest.
#' @param seed Random seed; the caller's random number stream is left as it was.
#' @export
two_group <- function(mu = 0.2, sd = 0.06, n = 497,
                      sources = c(left = 0, center = 0.5, right = 1), seed = NULL) {
  if (mu < 0 || mu >= 0.49) stop("mu must be in [0, 0.49)")
  h <- max(0.04, min(0.15, 0.49 - mu)); lo <- max(0, mu - h); hi <- min(0.49, mu + h)
  draw <- function(k) stats::qnorm(stats::runif(k, stats::pnorm(lo, mu, sd), stats::pnorm(hi, mu, sd)), mu, sd)
  nl <- n %/% 2
  with_seed(seed, population(c(sort(draw(nl)), sort(1 - draw(n - nl))), sources))
}

#' @describeIn population The paper's polarized populations: two groups at `mu = 0.10`.
#' @param ... Further arguments to `two_group()`.
#' @export
polarized_population <- function(..., seed = NULL) two_group(mu = 0.10, ..., seed = seed)

#' @describeIn population Ordinary users spread uniformly over \[0, 1\].
#' @export
uniform_population <- function(n = 497, sources = c(left = 0, center = 0.5, right = 1), seed = NULL) {
  with_seed(seed, population(sort(stats::runif(n)), sources))
}

## evaluate code with a seed and leave the caller's random number stream as it was
with_seed <- function(seed, code) {
  if (is.null(seed)) return(code)
  g <- globalenv(); had <- exists(".Random.seed", envir = g, inherits = FALSE)
  old <- if (had) get(".Random.seed", envir = g, inherits = FALSE)
  on.exit(if (had) assign(".Random.seed", old, envir = g) else if (exists(".Random.seed", envir = g, inherits = FALSE)) rm(".Random.seed", envir = g))
  set.seed(seed); code
}

#' @describeIn population Read one population of the paper from `populations.csv` (columns `seed`,
#'   `idx`, `x`; the first three users of each population are the sources at 0, 0.5 and 1).
#' @param file Path to `populations.csv`.
#' @param id Population identifier (the `seed` column).
#' @export
read_population <- function(file, id) {
  d <- utils::read.csv(file, colClasses = c("character", "integer", "character"))
  d <- d[d$seed == as.character(id), ]
  if (!nrow(d)) stop("population ", id, " not found in ", file)
  x <- as.numeric(d$x[order(d$idx)])
  population(x[-(1:3)], sources = c(left = x[1], center = x[2], right = x[3]))
}

sources_of <- function(pop) pop$id[pop$role == "source"]

#' Populations with separate readers and posting accounts
#'
#' Ordinary readers read but post nothing; posting accounts post but read nothing; sources do
#' both. This separates where readers sit from where the content competing with the sources sits.
#' @param readers Positions of the ordinary readers.
#' @param posters Positions of the posting accounts.
#' @param sources Named source positions.
#' @return A population (see [population()]) with roles `"source"`, `"reader"` and `"poster"`.
#' @export
separate_roles <- function(readers, posters, sources = c(left = 0, center = 0.5, right = 1)) {
  p <- population(c(readers, posters), sources)
  ns <- length(sources); r <- ns + seq_along(readers); a <- ns + length(readers) + seq_along(posters)
  p$role[r] <- "reader"; p$posts[r] <- FALSE
  p$role[a] <- "poster"; p$reads[a] <- FALSE
  p
}

#' Add random errors to the positions a rule uses
#'
#' Adds a column (default `x_hat`) with each ordinary user's position plus an independent normal
#' error; sources keep their true positions. Estimates are not truncated to \[0, 1\], so errors stay
#' unbiased near the ends. Use it with `rec_proximity(positions = "x_hat")`; liking still follows
#' the true positions.
#' @param pop A population.
#' @param sd Standard deviation of the errors.
#' @param seed Random seed.
#' @param errors Optional errors to use instead of random draws, one per non-source user.
#' @param column Name of the new column.
#' @export
add_position_error <- function(pop, sd, seed = NULL, errors = NULL, column = "x_hat") {
  ord <- pop$role != "source"
  if (is.null(errors)) errors <- with_seed(seed, stats::rnorm(sum(ord), 0, sd))
  if (length(errors) != sum(ord)) stop("give one error per non-source user")
  pop[[column]] <- pop$x; pop[[column]][ord] <- pop$x[ord] + errors
  pop
}
