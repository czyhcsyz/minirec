#' The minimal model and how to change it
#'
#' A model is a population plus one component of each kind: post, pool, recommend, read, like,
#' update. `minimal_model()` sets the components of the paper's model; `set_components()` replaces any of them.
#'
#' @param pop A population (see [population()]).
#' @param alpha,beta Selectivity of liking and of the proximity-based rule.
#' @param rule Recommendation rule; default proximity-based with weight `exp(-beta d)`.
#' @param n_read Articles each reader sees per day.
#' @param m_source,m_ordinary Articles posted per day by each source and each ordinary user.
#' @export
minimal_model <- function(pop, alpha = 4, beta = 4, rule = rec_proximity(exp_weight(beta)),
                          n_read = 100, m_source = 100, m_ordinary = 1) {
  structure(list(pop = pop,
                 post = post_fixed(m_source, m_ordinary), pool = pool_today(), recommend = rule,
                 read = read_weighted(n_read), like = like_distance(exp_like(alpha)), update = update_none()),
            class = "recgain_model")
}

#' @rdname minimal_model
#' @param model A model.
#' @param ... Components to put into the model; each replaces the component of its kind.
#' @export
set_components <- function(model, ...) {
  for (comp in list(...)) {
    if (!inherits(comp, "recgain_component"))
      stop("set_components() takes components such as rec_random() or like_distance(...); wrap your own function with component()")
    model[[attr(comp, "kind")]] <- comp
  }
  model
}

#' @rdname minimal_model
#' @export
set_rule <- function(model, rule) {
  if (!inherits(rule, "recgain_component") || attr(rule, "kind") != "recommend")
    stop("set_rule() takes a recommend component such as rec_random(); use set_components() for other kinds")
  set_components(model, rule)
}

#' @export
print.recgain_model <- function(x, ...) {
  p <- x$pop
  cat(sprintf("recgain model: %d users (%d sources: %s)\n", nrow(p), sum(p$role == "source"),
              paste(sprintf("%s at %g", p$name[p$role == "source"], p$x[p$role == "source"]), collapse = ", ")))
  for (k in c("post", "pool", "recommend", "read", "like", "update")) cat(sprintf("  %-9s %s\n", k, attr(x[[k]], "label")))
  miss <- exact_blockers(x)
  cat(if (length(miss)) sprintf("  exact(): not available (%s)\n", paste(miss, collapse = ", ")) else "  exact(): available\n")
  invisible(x)
}
