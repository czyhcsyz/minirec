#' Simulate a model
#'
#' Runs the model day by day. Each day: the post component adds articles; the pool component sets
#' the pool; readers are processed in blocks, and for each block the recommend component gives
#' weights (the engine sets the weight of a reader's own articles to 0), the read component draws
#' the articles each reader sees, and
#' the like component gives a like probability for each shown article; finally the update component
#' may change the state.
#'
#' Draws use exponential keys: an article with weight w gets the key -log(U) / w and each reader
#' sees the `n_read` articles with the smallest keys, which is the same as drawing them one at a
#' time with probability proportional to weight. Every uniform U is a hash of (seed, day, reader,
#' article, purpose), so results do not depend on how readers are split into blocks, and two runs
#' with the same seed (for example under two rules) are paired.
#'
#' @param model A model (see [minimal_model()]).
#' @param days Number of days.
#' @param seed Integer seed.
#' @param block_mb Approximate memory, in MB, for the readers x pool matrices of one block. Readers
#'   are processed in blocks of about this size; the peak can be somewhat higher, since R frees
#'   intermediate matrices only at its next garbage collection, and a custom recommend component
#'   may create more of them.
#' @details The readers are fixed on day 1: an update component may change positions or posting,
#'   but not who reads.
#' @param daily Record each day's totals per source.
#' @return An object of class `minirec_counts` with reader x source matrices `E` (impressions),
#'   `L` (likes) and `P` (summed like probabilities); the last column pools all ordinary authors.
#' @export
simulate_model <- function(model, days = 30, seed = 1, block_mb = 50, daily = FALSE) {
  st <- list(users = as.data.frame(model$pop), articles = NULL, day = 0L, memory = list())
  src <- sources_of(model$pop); src_names <- model$pop$name[match(src, model$pop$id)]
  src_pos <- setNames(model$pop$x[match(src, model$pop$id)], src_names)
  readers_all <- st$users$id[st$users$reads]; ids_all <- st$users$id
  cols <- c(src_names, "ordinary"); nc <- length(cols)
  col_of <- function(author) { j <- match(author, src); ifelse(is.na(j), nc, j) }
  E <- L <- P <- matrix(0, length(readers_all), nc, dimnames = list(readers_all, cols))
  posts <- setNames(numeric(nc), cols)
  rec_daily <- if (daily) array(0, c(days, nc, 3), dimnames = list(NULL, cols, c("E", "L", "P"))) else NULL
  next_id <- 0
  uses_events <- !isFALSE(attr(model$update, "uses_events"))
  keep_liked <- isTRUE(attr(model$like, "needs_liked"))             # like_once(): pairs liked so far
  if (keep_liked) st$liked <- numeric(0)
  for (d in seq_len(days)) {
    st$day <- d
    new <- model$post(st)
    if (nrow(new)) { new$id <- next_id + seq_len(nrow(new)); next_id <- next_id + nrow(new) }
    pool <- model$pool(st, new); st$articles <- pool
    posts <- posts + tabulate(col_of(new$author), nc)
    M <- nrow(pool); if (M == 0) next
    readers <- st$users$id[st$users$reads]
    bsize <- max(1L, floor(block_mb * 2^20 / (48 * M)))         # about six readers x pool matrices of doubles at the peak
    ev <- vector("list", ceiling(length(readers) / bsize))
    for (b in seq_along(ev)) {
      rb <- readers[((b - 1) * bsize + 1):min(length(readers), b * bsize)]
      W <- model$recommend(st, pool, rb)
      if (!is.matrix(W) || nrow(W) != length(rb) || ncol(W) != M) stop("recommend component must return a readers x pool matrix")
      if (anyNA(W) || min(W) < 0 || max(W) == Inf) stop("recommendation weights must be finite and non-negative (day ", d, ")")
      j <- which(pool$author %in% rb)                                # readers' own articles get weight 0
      if (length(j)) W[cbind(match(pool$author[j], rb), j)] <- 0
      U <- .unif_outer(seed, d, rb, pool$id, 1L)
      sel <- model$read(st, pool, W, U, rb); rm(W, U)                # rows: readers in rb, entries: pool rows
      if (!is.matrix(sel) || nrow(sel) != length(rb) || anyNA(sel) || any(sel < 1 | sel > M | sel != round(sel)))
        stop("the read component must return, for each reader, a row of pool rows (whole numbers in 1..", M, ") (day ", d, ")")
      shown <- data.frame(reader = rep(rb, ncol(sel)), row = as.vector(sel))
      if (any(pool$author[shown$row] == shown$reader)) stop("the read component showed a reader its own article; it must not draw articles of weight 0 (day ", d, ")")
      prob <- model$like(st, shown, pool)
      if (length(prob) != nrow(shown) || anyNA(prob) || min(prob) < 0 || max(prob) > 1)
        stop("like probabilities must be one value in [0, 1] per shown article (day ", d, ")")
      liked <- .unif_pairs(seed, d, shown$reader, pool$id[shown$row], 2L) < prob
      ri <- match(shown$reader, readers_all); ci <- col_of(pool$author[shown$row])
      idx <- ri + (ci - 1) * length(readers_all); n <- length(readers_all) * nc
      E <- E + tabulate(idx, n); L <- L + tabulate(idx[liked], n)
      if (keep_liked && any(liked)) st$liked <- c(st$liked, pair_key(shown$reader[liked], pool$id[shown$row[liked]]))
      s <- rowsum(prob, idx); k <- as.integer(rownames(s)); P[k] <- P[k] + s[, 1]
      if (daily) { rec_daily[d, , 1] <- rec_daily[d, , 1] + tabulate(ci, nc); rec_daily[d, , 2] <- rec_daily[d, , 2] + tabulate(ci[liked], nc)
                   rec_daily[d, , 3] <- rec_daily[d, , 3] + vapply(split(prob, factor(ci, levels = seq_len(nc))), sum, 0) }
      if (uses_events) ev[[b]] <- data.frame(reader = shown$reader, article = pool$id[shown$row],
                                             author = pool$author[shown$row], prob = prob, liked = as.integer(liked))
    }
    if (uses_events) {
      st <- model$update(st, do.call(rbind, ev))
      check_update(st, ids_all, readers_all, d)
    }
  }
  structure(list(E = E, L = L, P = P, posts = posts, days = days, type = "simulation", seed = seed, positions = src_pos,
                 daily = rec_daily, labels = vapply(model[c("post", "pool", "recommend", "read", "like", "update")],
                                                    function(cmp) attr(cmp, "label"), "")),
            class = "minirec_counts")
}

## after each update: the same users, the same readers, and positions that are numbers (x in [0, 1])
check_update <- function(st, ids, readers, d) {
  where <- paste0(" (day ", d, ")")
  if (!is.list(st) || !is.data.frame(st$users)) stop("the update component must return the state, with users a data frame", where)
  u <- st$users
  if (!identical(u$id, ids)) stop("the update component changed the users", where, "; it may move them, not add, drop or reorder them")
  if (!identical(u$id[u$reads], readers)) stop("the update component changed who reads", where, "; simulate_model() keeps the readers of day 1")
  for (cl in pos_cols(u)) {
    v <- u[[cl]]
    if (!is.numeric(v) || any(!is.finite(v))) stop("after the update, position column ", cl, " must hold finite numbers", where)
  }
  if (any(u$x < 0 | u$x > 1)) stop("the update component moved users outside [0, 1]", where)
  invisible(TRUE)
}
