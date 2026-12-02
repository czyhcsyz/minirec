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
