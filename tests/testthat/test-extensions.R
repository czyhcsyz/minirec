test_that("selectivity that varies with the reader's position", {
  pop <- two_group(n = 37, seed = 1)
  f <- exp_like_by_position(2, 8)
  m <- set_components(minimal_model(pop, n_read = 10, m_source = 5), like_distance(f))
  ex <- exact(m)
  x <- pop$x; a <- 2 + 6 * 2 * abs(x - 0.5)
  want <- exp(-a * abs(outer(x, x[1:3], "-")))
  got <- ex$P[, 1:3] / ex$E[, 1:3]
  ok <- ex$E[, 1:3] > 0
  expect_equal(got[ok], want[ok], tolerance = 1e-12)
  expect_silent(simulate_model(m, days = 1, seed = 1))
  expect_equal(f(0.3, 0.5), exp(-2 * 0.3)); expect_equal(f(0.3, 1), exp(-8 * 0.3))
})

test_that("separate readers and posting accounts", {
  pop <- separate_roles(readers = seq(0.1, 0.9, length.out = 20), posters = seq(0.05, 0.95, length.out = 25))
  expect_identical(sum(pop$role == "reader"), 20L); expect_identical(sum(pop$role == "poster"), 25L)
  m0 <- minimal_model(pop, rule = rec_random(), n_read = 10, m_source = 5)
  ex <- exact(m0)
  expect_identical(nrow(ex$E), 23L)                                  # sources and readers read; posters do not
  K <- 3 * 5 + 25                                                    # sources' and posters' articles
  pi_reader <- ex$E[4:23, 1:3] / 5
  expect_equal(unname(pi_reader), matrix(10 / K, 20, 3), tolerance = 1e-10)   # readers own no articles
  expect_equal(unname(ex$E[1, 2] / 5), 10 / (K - 5), tolerance = 1e-10)       # a source does not see its own
  r <- simulate_model(m0, days = 2, seed = 1)
  expect_identical(nrow(r$E), 23L)
  expect_equal(r$posts[["ordinary"]], 2 * 25)
})

test_that("position errors: sources keep their positions; zero errors give the main model", {
  pop <- two_group(n = 37, seed = 1)
  p2 <- add_position_error(pop, sd = 0.1, seed = 3)
  expect_identical(p2$x_hat[1:3], pop$x[1:3])
  expect_false(isTRUE(all.equal(p2$x_hat[-(1:3)], pop$x[-(1:3)])))
  p0 <- add_position_error(pop, sd = 0, errors = rep(0, 37))
  m <- minimal_model(pop, n_read = 10, m_source = 5)
  m_hat <- minimal_model(p0, n_read = 10, m_source = 5, rule = rec_proximity(exp_weight(4), positions = "x_hat"))
  expect_equal(exact(m_hat)$E, exact(m)$E, tolerance = 1e-12)
  p3 <- add_position_error(pop, sd = 0.2, errors = c(rep(0.3, 37)))
  e3 <- exact(minimal_model(p3, n_read = 10, m_source = 5, rule = rec_proximity(exp_weight(4), positions = "x_hat")))
  ok <- e3$E[, 1:3] > 0                                              # sources do not see their own articles
  expect_equal((e3$P[, 1:3] / e3$E[, 1:3])[ok], exp(-4 * abs(outer(pop$x, pop$x[1:3], "-")))[ok], tolerance = 1e-12)   # likes follow true positions
  expect_error(add_position_error(pop, 0.1, errors = 1:3), "one error per")
})

test_that("a baseline that already favors nearby content", {
  pop <- two_group(n = 57, seed = 2)
  m <- function(b) minimal_model(pop, beta = b, n_read = 10, m_source = 5)
  g44 <- gains(exact(m(4)), exact(m(8)))
  g04 <- gains(exact(set_rule(m(4), rec_random())), exact(m(4)))
  g08 <- gains(exact(set_rule(m(4), rec_random())), exact(m(8)))
  expect_equal(g44$relative[["A_E"]], g08$relative[["A_E"]] / g04$relative[["A_E"]], tolerance = 1e-10)
  expect_equal(g44$relative[["A_L"]], g08$relative[["A_L"]] / g04$relative[["A_L"]], tolerance = 1e-10)
})

test_that("fourth audit: shapes with a default second argument, gains_runs() groups, positions beyond the ends", {
  pop <- two_group(n = 37, seed = 1)
  m <- function(sh) minimal_model(pop, rule = rec_proximity(sh), n_read = 10, m_source = 5)
  expect_equal(exact(m(function(d, a = 4) exp(-a * d)))$E, exact(m(exp_weight(4)))$E, tolerance = 1e-12)
  set.seed(2); m2 <- minimal_model(population(runif(37), sources = c(left = 0, right = 1)), n_read = 10, m_source = 5)
  r <- gains_runs(set_rule(m2, rec_random()), m2, days = 2, seeds = 1:2, focal = "left")
  expect_true(all(c("log_A_E", "log_G") %in% names(r)))
  f <- exp_like_by_position(8, 2)
  expect_equal(f(0.3, 1.2), f(0.3, 1)); expect_equal(f(0.3, -0.4), f(0.3, 0))
})

test_that("pool_lifetime(): one day is pool_today(); longer pools hold the last days' articles", {
  pop <- two_group(n = 37, seed = 1); m <- minimal_model(pop, n_read = 10, m_source = 5)
  expect_identical(simulate_model(set_components(m, pool_lifetime(1)), 3, 1)$E, simulate_model(m, 3, 1)$E)
  per_day <- 3 * 5 + 37
  check_size <- component(function(state, pool, W, U, readers) {
    if (nrow(pool) != min(state$day, 3) * per_day) stop("wrong pool size on day ", state$day)
    read_weighted(10)(state, pool, W, U, readers) }, "read", "checks the pool")
  expect_silent(simulate_model(set_components(m, pool_lifetime(3), check_size), 5, 1))
  expect_error(pool_lifetime(0), "whole number")
  expect_error(exact(set_components(m, pool_lifetime(2))), "no exact form for pool")
})

test_that("like_once(): a reader likes an article at most once", {
  pop <- population(c(0.2, 0.8), sources = c(a = 0, b = 0.5, c = 1))     # 5 users, one article each a day
  ones <- like_matrix(matrix(1, 5, 5))                                      # every impression would be liked
  m <- set_components(minimal_model(pop, n_read = 4, m_source = 1), pool_lifetime(3), ones)
  no_repeats <- component(function(state, events) {                        # stops at a second like of a pair
    k <- paste(events$reader, events$article)[events$liked == 1]
    if (any(k %in% state$memory$liked)) stop("liked twice")
    state$memory$liked <- c(state$memory$liked, k); state }, "update", "checks likes")
  expect_error(simulate_model(set_components(m, no_repeats), 4, 1), "liked twice")
  r <- simulate_model(set_components(m, no_repeats, like_once(ones)), 4, 1)
  expect_lt(sum(r$L), sum(r$E))
  m1 <- minimal_model(two_group(n = 37, seed = 1), n_read = 10, m_source = 5)
  expect_identical(simulate_model(set_components(m1, like_once()), 3, 1)$L, simulate_model(m1, 3, 1)$L)
})

test_that("like_saturating(): the r-th article from an author is liked with p exp(-gamma (r - 1))", {
  base <- like_matrix(matrix(0.5, 10, 10))
  f <- like_saturating(0.3, base)
  pool <- data.frame(id = 1:5, author = c(7, 7, 8, 7, 8))
  shown <- data.frame(reader = c(1, 1, 1, 1, 2), row = c(1, 3, 2, 4, 5))
  expect_equal(f(list(), shown, pool), 0.5 * exp(-0.3 * c(0, 0, 1, 2, 0)))
  pop <- two_group(n = 37, seed = 1); m <- minimal_model(pop, n_read = 10, m_source = 5)
  expect_identical(simulate_model(set_components(m, like_saturating(0)), 2, 1)$P, simulate_model(m, 2, 1)$P)
})

test_that("test articles: random rule has a closed form; test_gains() reads them out", {
  pop <- uniform_population(n = 97, seed = 1)
  m1 <- minimal_model(pop, n_read = 20, m_source = 20); m0 <- set_rule(m1, rec_random())
  e0 <- exact(m0, test_at = c(0.25, 0.5))
  K <- 3 * 20 + 97                                                        # day's articles
  expect_equal(e0$test$viewers, rep(97 * 20 / K + 3 * 20 / (K - 20 + 1), 2), tolerance = 1e-10)
  tg <- test_gains(e0, exact(m1, test_at = c(0.25, 0.5)))
  expect_named(tg, c("z", "a", "g", "l")); expect_equal(tg$l, tg$a * tg$g)
  expect_error(exact(set_rule(m1, rec_matrix(matrix(1, 100, 100))), test_at = 0.5), "defined by positions")
})
