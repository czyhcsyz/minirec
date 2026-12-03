## ---------------------------------------------------------------------------------------------
## Components of one day. Each is a function with class "minirec_component" and attributes:
##   kind   one of post, pool, recommend, read, like, update
##   exact  NULL, or the component's exact form (see exact.R); a component without one makes a
##          model simulation-only
## ---------------------------------------------------------------------------------------------

#' Make your own component
#'
#' Wraps a function so that it can be put into a model with [set_components()]. The function's
#' arguments depend on its kind:
#' * `post`: `function(state)`, returns the day's new articles (columns `author`, `born`, and the
#'   position columns, e.g. `x`).
#' * `pool`: `function(state, new)`, returns the day's pool of articles.
#' * `recommend`: `function(state, pool, readers)`, returns a `length(readers) x nrow(pool)` matrix
#'   of finite, non-negative weights.
#' * `read`: `function(state, pool, W, U, readers)`, returns for each reader a row of the pool rows
#'   it sees. The engine has already set the weight of each reader's own articles to 0.
#' * `like`: `function(state, shown, pool)`, returns one like probability in \[0, 1\] per shown
#'   article (`shown` has columns `reader` and `row`).
#' * `update`: `function(state, events)`, returns the new state (`events` has columns `reader`,
#'   `article`, `author`, `prob`, `liked`).
#'
#' A component made this way has no exact form, so a model that contains it can only be simulated,
#' unless `exact` gives one.
#'
#' @section The state:
#' Every component gets `state`, a list with
#' * `users`: one row per user, as in [population()]: `id`, position `x` in \[0, 1\], `role`,
#'   `name`, the logicals `reads` and `posts`, and any further position columns such as `x_hat`;
#' * `articles`: the pool, one row per article: `id`, `author`, `born` (the day it was posted) and
#'   the position columns. In `post` and `pool` it is the previous day's pool (`NULL` on day 1);
#' * `day`: the day, counting from 1;
#' * `memory`: a list, empty on day 1, in which components can keep anything from one day to the
#'   next.
#'
#' An `update` returns the state for the next day. It may change the users' positions, add columns
#' and write to `memory`; it keeps the same users in the same order, and the same users read.
#' [simulate_model()] checks this after every update, and that `x` stays a number in \[0, 1\] for
#' every user.
#' @param f The function.
#' @param kind One of `"post"`, `"pool"`, `"recommend"`, `"read"`, `"like"`, `"update"`.
#' @param label A short description, shown when the model is printed.
#' @param exact The component's exact form, if any (see the components of the minimal model).
#' @param ... Further attributes.
#' @examples
#' # Recommend articles by people near the reader, but never more than distance 0.3 away
#' near_only <- component(function(state, pool, readers) {
#'   xr <- state$users$x[match(readers, state$users$id)]
#'   1 * (abs(outer(xr, pool$x, "-")) < 0.3)
#' }, "recommend", "within 0.3")
#' @export
component <- function(f, kind, label = deparse(substitute(f))[1], exact = NULL, ...) {
  kinds <- c("post", "pool", "recommend", "read", "like", "update")
  if (!is.function(f)) stop("f must be a function")
  if (!(length(kind) == 1 && kind %in% kinds)) stop("kind must be one of ", paste(kinds, collapse = ", "))
  structure(f, class = c("minirec_component", "function"), kind = kind, label = label, exact = exact, ...)
}

#' @export
print.minirec_component <- function(x, ...) {
  cat(sprintf("<%s component> %s%s\n", attr(x, "kind"), attr(x, "label"),
              if (is.null(attr(x, "exact"))) "  [simulation only]" else ""))
  invisible(x)
}

## ---- shapes of weights and like probabilities, as functions of distance d --------------------

#' Shapes of recommendation weights and like probabilities
#'
#' Functions of the distance `d` between reader and article. Any `function(d)` with values in
#' [0, inf) (weights) or \[0, 1\] (like probabilities) can be used instead. A shape may also take the
#' reader's position as a second argument named `x`, `function(d, x)`, for selectivity that differs
#' between readers (see `exp_like_by_position()`). In [rec_proximity()], `x` is the reader's
#' position in the rule's `positions` column (e.g. `x_hat`); in [like_distance()], the true position.
#' @param beta,alpha Rate of exponential decline.
#' @param D Distance at which a linear shape reaches zero.
#' @param c,s Midpoint and scale of a logistic shape.
#' @name shapes
NULL
#' @rdname shapes
#' @export
exp_weight <- function(beta) { force(beta); structure(function(d) exp(-beta * d), label = sprintf("exp(-%g d)", beta)) }
#' @rdname shapes
#' @export
exp_like <- function(alpha) { force(alpha); structure(function(d) exp(-alpha * d), label = sprintf("exp(-%g d)", alpha)) }
#' @rdname shapes
#' @export
linear_shape <- function(D) { force(D); structure(function(d) { r <- pmax(0, 1 - d / D); dim(r) <- dim(d); r }, label = sprintf("max(0, 1 - d/%g)", D)) }
#' @rdname shapes
#' @export
logistic_shape <- function(c, s = 0.05) { force(c); force(s)
  structure(function(d) 1 / (1 + exp((d - c) / s)), label = sprintf("logistic(c = %g, s = %g)", c, s)) }

#' @rdname shapes
#' @param alpha_center,alpha_end Rates at the middle of the scale and at either end: a reader at
#'   `x` has rate `alpha_center + (alpha_end - alpha_center) * min(1, 2 * abs(x - 1/2))`; positions
#'   outside \[0, 1\] (possible for estimated positions) get the rate at the ends.
#' @export
exp_like_by_position <- function(alpha_center, alpha_end) {
  force(alpha_center); force(alpha_end)
  structure(function(d, x) exp(-(alpha_center + (alpha_end - alpha_center) * pmin(1, 2 * abs(x - 0.5))) * d),
            label = sprintf("exp(-alpha(x) d), alpha from %g (center) to %g (ends)", alpha_center, alpha_end))
}

shape_label <- function(f) if (is.null(attr(f, "label"))) "custom function(d)" else attr(f, "label")

## apply a shape to a distance matrix or vector and keep its dimensions (pmax, ifelse etc. drop them).
## xr: reader positions, one per row of D (matrix) or one per element of D (vector); passed to
## shapes that take a second argument.
uses_position <- function(f) { a <- names(formals(f)); length(a) >= 2 && a[2] == "x" }   # function(d, x)
apply_shape <- function(f, D, xr = NULL) {
  v <- if (uses_position(f)) {
    if (is.null(xr)) stop("this shape needs the reader's position")
    f(D, if (is.matrix(D)) matrix(xr, nrow(D), ncol(D)) else xr)
  } else f(D)
  if (length(v) != length(D)) stop("a shape function must return one value per distance")
  dim(v) <- dim(D); v
}

## position columns that articles inherit from their authors (x and any x_* such as x_hat)
pos_cols <- function(users) grep("^x(_|$)", names(users), value = TRUE)

## ---- post --------------------------------------------------------------------------------------

#' Posting: each user posts a fixed number of articles per day at the user's position
#' @param m_source,m_ordinary Articles per day by each source and each ordinary user.
#' @export
post_fixed <- function(m_source = 100, m_ordinary = 1) {
  counts_of <- function(users) ifelse(users$posts, ifelse(users$role == "source", m_source, m_ordinary), 0)
  f <- function(state) {
    u <- state$users; k <- counts_of(u); who <- rep(u$id, k)
    a <- data.frame(author = who, born = rep(state$day, length(who)))
    for (cl in pos_cols(u)) a[[cl]] <- u[[cl]][match(who, u$id)]
    a
  }
  component(f, "post", sprintf("post_fixed(m_source = %g, m_ordinary = %g)", m_source, m_ordinary),
            exact = function(state) list(counts = counts_of(state$users)))
}

## ---- pool ----------------------------------------------------------------------------------------

#' Pool: each day's pool holds only that day's articles
#' @export
pool_today <- function() component(function(state, new) new, "pool", "pool_today()", exact = TRUE)

#' Articles that stay in the pool for several days
#'
#' Each day's pool holds the articles posted in the last `days` days, so a reader can be shown an
#' article again on a later day (never twice on one day). `pool_lifetime(1)` is `pool_today()`.
#' Models with it can only be simulated; combine with [like_once()] so repeat impressions add no
#' further likes.
#' @param days Number of days an article stays in the pool.
#' @export
pool_lifetime <- function(days) {
  if (length(days) != 1 || days < 1 || days != round(days)) stop("days must be a whole number of at least 1")
  force(days)
  f <- function(state, new) {
    old <- state$articles
    if (is.null(old) || !nrow(old)) return(new)
    old <- old[old$born > state$day - days, , drop = FALSE]
    if (!nrow(old)) return(new)
    if (!setequal(names(old), names(new))) stop("articles of different days have different columns")
    rbind(old, new[names(old)])
  }
  component(f, "pool", sprintf("pool_lifetime(%g)", days), exact = if (days == 1) TRUE else NULL)
}

## ---- recommend: weights for (readers x articles in the pool) ------------------------------------

#' Recommendation rules
#'
#' A rule returns, for a block of readers, a weight for every article in the pool. A reader's own
#' articles are never drawn, whatever their weight.
#' @param weight Weight as a function of distance.
#' @param positions Column of the users (and articles) the rule uses, e.g. `"x_hat"` for estimated
#'   positions. Like probabilities always use the true positions `x`.
#' @export
rec_proximity <- function(weight = exp_weight(4), positions = "x") {
  force(weight); force(positions)
  rpos <- function(users, ids) { v <- users[[positions]]; if (is.null(v)) stop("users have no column ", positions); v[match(ids, users$id)] }
  f <- function(state, pool, readers) {
    xa <- if (!is.null(pool[[positions]])) pool[[positions]] else rpos(state$users, pool$author)
    xr <- rpos(state$users, readers)
    apply_shape(weight, abs(outer(xr, xa, "-")), xr)
  }
  component(f, "recommend", sprintf("rec_proximity(%s, positions = \"%s\")", shape_label(weight), positions),
            exact = list(weights = function(state, readers, authors) {
              xr <- rpos(state$users, readers)
              apply_shape(weight, abs(outer(xr, rpos(state$users, authors), "-")), xr) }))
}

#' @rdname rec_proximity
#' @export
rec_random <- function() {
  f <- function(state, pool, readers) matrix(1, length(readers), nrow(pool))
  component(f, "recommend", "rec_random()",
            exact = list(weights = function(state, readers, authors) matrix(1, length(readers), length(authors))))
}

#' @rdname rec_proximity
#' @param q Share of the rule in a mixture with random recommendation: weight (1 - q) + q * w.
#' @param rule The rule mixed with random recommendation.
#' @export
rec_mix <- function(q, rule = rec_proximity()) {
  force(q); force(rule)
  f <- function(state, pool, readers) (1 - q) + q * rule(state, pool, readers)
  ex <- attr(rule, "exact")
  component(f, "recommend", sprintf("rec_mix(q = %g, %s)", q, attr(rule, "label")),
            exact = if (is.null(ex)) NULL else list(weights = function(state, readers, authors) (1 - q) + q * ex$weights(state, readers, authors)))
}

#' @rdname rec_proximity
#' @param W Users x users matrix: `W[i, k]` is the weight of any article of user k for reader i.
#' @export
rec_matrix <- function(W) {
  W <- as.matrix(W)
  f <- function(state, pool, readers) W[readers, pool$author, drop = FALSE]
  component(f, "recommend", sprintf("rec_matrix(%d x %d)", nrow(W), ncol(W)),
            exact = list(weights = function(state, readers, authors) W[readers, authors, drop = FALSE]))
}

## ---- read -------------------------------------------------------------------------------------

#' Reading: each reader sees `n_read` articles drawn without replacement with probability
#' proportional to weight (by exponential keys; see [simulate_model()])
#' @param n_read Articles seen per reader per day.
#' @export
read_weighted <- function(n_read = 100) {
  force(n_read)
  f <- function(state, pool, W, U, readers) .draw_by_keys(W, U, as.integer(n_read), as.integer(readers), as.integer(pool$author))
  component(f, "read", sprintf("read_weighted(n_read = %d)", n_read), exact = list(n_read = n_read))
}

## ---- like: probability that a shown article is liked --------------------------------------------

#' Liking
#'
#' Returns, for each shown article, the probability that the reader likes it.
#' @param like Like probability as a function of the distance between the reader's and the
#'   article's true positions.
#' @export
like_distance <- function(like = exp_like(4)) {
  force(like)
  f <- function(state, shown, pool) {
    xr <- state$users$x[match(shown$reader, state$users$id)]
    apply_shape(like, abs(xr - pool$x[shown$row]), xr)
  }
  component(f, "like", sprintf("like_distance(%s)", shape_label(like)),
            exact = list(probs = function(state, readers, authors) {
              u <- state$users; xr <- u$x[match(readers, u$id)]
              apply_shape(like, abs(outer(xr, u$x[match(authors, u$id)], "-")), xr) }))
}

#' @rdname like_distance
#' @param P Users x users matrix of like probabilities: `P[i, k]` for any article of user k.
#' @export
like_matrix <- function(P) {
  P <- as.matrix(P)
  f <- function(state, shown, pool) P[cbind(shown$reader, pool$author[shown$row])]
  component(f, "like", sprintf("like_matrix(%d x %d)", nrow(P), ncol(P)),
            exact = list(probs = function(state, readers, authors) P[readers, authors, drop = FALSE]))
}

#' Liking each article at most once
#'
#' Wraps a like component so that a reader who has already liked an article has probability 0 of
#' liking it again. Matters only when articles stay in the pool for more than a day
#' ([pool_lifetime()]). Models with it can only be simulated.
#' @param like A like component.
#' @export
like_once <- function(like = like_distance()) {
  if (!inherits(like, "minirec_component") || attr(like, "kind") != "like") stop("like must be a like component")
  f <- function(state, shown, pool) {
    p <- like(state, shown, pool)
    if (length(state$liked)) p[pair_key(shown$reader, pool$id[shown$row]) %in% state$liked] <- 0
    p
  }
  component(f, "like", sprintf("like_once(%s)", attr(like, "label")), needs_liked = TRUE)
}

#' Saturation: each further article from the same author is less likely to be liked
#'
#' The `r`-th article from the same author that a reader is shown on a day is liked with the
#' wrapped component's probability times `exp(-gamma * (r - 1))`. Articles are ranked in the order
#' the read component returns them, which for [read_weighted()] is the order in which they arrive
#' (highest priority first). Models with it can only be simulated.
#' @param gamma Rate of decline per earlier article from the same author.
#' @param like A like component.
#' @export
like_saturating <- function(gamma, like = like_distance()) {
  if (!inherits(like, "minirec_component") || attr(like, "kind") != "like") stop("like must be a like component")
  if (length(gamma) != 1 || !(gamma >= 0)) stop("gamma must be a non-negative number")
  force(gamma)
  f <- function(state, shown, pool) {
    p <- like(state, shown, pool)
    r <- stats::ave(numeric(nrow(shown)), shown$reader, pool$author[shown$row], FUN = seq_along)
    p * exp(-gamma * (r - 1))
  }
  component(f, "like", sprintf("like_saturating(%g, %s)", gamma, attr(like, "label")),
            needs_liked = isTRUE(attr(like, "needs_liked")))
}

## key of a (reader, article) pair; exact in doubles for ids below 2^26 and 2^27
pair_key <- function(reader, article) as.numeric(article) * 67108864 + as.numeric(reader)

## ---- update --------------------------------------------------------------------------------------

#' Updating: the minimal model changes nothing between days
#' @export
update_none <- function() component(function(state, events) state, "update", "update_none()", exact = TRUE,
                                    uses_events = FALSE)
