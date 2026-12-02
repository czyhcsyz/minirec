#' Expected counts of a static model
#'
#' Computes the expected values of the counts that [simulate_model()] produces, without Monte Carlo
#' noise. Available when every component has an exact form: fixed posting, a pool of the day's
#' articles, weights and like probabilities that depend only on reader and author, weighted
#' reading without replacement, and no updating. Otherwise it stops and names the components that
#' have no exact form; use [simulate_model()] for such models.
#'
#' @param model A model.
#' @param days Number of days the expected counts cover (results scale linearly).
#' @param nodes,window Passed to [exact_pi()].
#' @return An object of class `recgain_counts`, like [simulate_model()]. Likes from ordinary authors are
#'   not computed (`NA`); impressions of ordinary authors are the remainder of `n_read`.
#' @export
exact <- function(model, days = 1, nodes = 96L, window = 80) {
  miss <- exact_blockers(model)
  if (length(miss)) stop("exact() is not available for this model: no exact form for ", paste(miss, collapse = ", "),
                         ". Use simulate_model().", call. = FALSE)
  st <- list(users = as.data.frame(model$pop), articles = NULL, day = 1L, memory = list())
  u <- st$users
  cnt <- attr(model$post, "exact")(st)$counts
  authors <- u$id[cnt > 0]; readers <- u$id[u$reads]
  src <- sources_of(model$pop); src_names <- u$name[match(src, u$id)]
  if (!all(src %in% authors)) stop("every source must post")
  W <- attr(model$recommend, "exact")$weights(st, readers, authors)
  Pm <- attr(model$like, "exact")$probs(st, readers, authors)
  if (anyNA(Pm) || min(Pm) < 0 || max(Pm) > 1) stop("like probabilities must be in [0, 1]")
  n_read <- attr(model$read, "exact")$n_read
  self <- match(readers, authors)
  tg <- match(src, authors)
  pi <- exact_pi(W, cnt[cnt > 0], self = self, targets = tg, n_read = n_read,
                 nodes = nodes, window = window)$pi
  Es <- sweep(pi, 2, cnt[match(src, u$id)], "*")
  E <- cbind(Es, n_read - rowSums(Es)) * days
  P <- cbind(Es * Pm[, tg, drop = FALSE], NA) * days
  dimnames(E) <- dimnames(P) <- list(readers, c(src_names, "ordinary"))
  posts <- c(cnt[match(src, u$id)], sum(cnt[!(u$id %in% src)])) * days; names(posts) <- colnames(E)
  structure(list(E = E, L = P, P = P, posts = posts, days = days, type = "exact", pi = pi,
                 positions = setNames(u$x[match(src, u$id)], src_names),
                 labels = vapply(model[c("post", "pool", "recommend", "read", "like", "update")],
                                 function(cmp) attr(cmp, "label"), "")),
            class = "recgain_counts")
}

## components without an exact form
exact_blockers <- function(model) {
  ok <- c(post = is.function(attr(model$post, "exact")),
          pool = isTRUE(attr(model$pool, "exact")),
          recommend = is.function(attr(model$recommend, "exact")$weights),
          read = !is.null(attr(model$read, "exact")$n_read),
          like = is.function(attr(model$like, "exact")$probs),
          update = isTRUE(attr(model$update, "exact")))
  names(ok)[!ok]
}
