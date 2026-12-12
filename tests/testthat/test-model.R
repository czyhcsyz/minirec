bundled_pop <- function() {
  f <- system.file("extdata", "pop60018010_pi_q1_beta4.csv", package = "minirec")
  x <- as.numeric(read.csv(f, colClasses = c("character", "numeric", "numeric", "numeric"))$x)
  population(x[-(1:3)], sources = c(left = x[1], center = x[2], right = x[3]))
}

test_that("expected counts reproduce the reference gains of the bundled population", {
  skip_on_cran()                                                     # the same values are also checked from example_counts.csv
  m1 <- minimal_model(bundled_pop()); m0 <- set_rule(m1, rec_random())
  cmp <- gains(exact(m0), exact(m1))
  expect_equal(unname(cmp$relative), c(1.2378, 0.5894, 0.7295), tolerance = 1e-3)
  expect_equal(cmp$per_source$a[2], 0.8628, tolerance = 1e-3)
  expect_equal(cmp$per_source$g[2], 1.0492, tolerance = 1e-3)
})

test_that("draws by exponential keys have the inclusion probabilities of weighted sampling without replacement", {
  w <- c(1, 2, 3, 4, 10); W <- matrix(w, 1)
  want <- exact_pi(W, rep(1, 5), self = NA, n_read = 2)$pi
  n <- 20000; hits <- numeric(5)
  for (d in seq_len(n)) { s <- minirec:::.draw_by_keys(W, minirec:::.unif_outer(1, d, 1, 1:5, 1L), 2L, 0L, 1:5); hits[s] <- hits[s] + 1 }
  z <- (hits / n - want) / sqrt(want * (1 - want) / n)
  expect_lt(max(abs(z)), 4)
})

test_that("results do not depend on how readers are split into blocks", {
  m <- minimal_model(two_group(n = 57, seed = 2), n_read = 10, m_source = 5)
  a <- simulate_model(m, days = 3, seed = 4); b <- simulate_model(m, days = 3, seed = 4, block_mb = 1e-4)
  expect_identical(a$E, b$E); expect_identical(a$L, b$L); expect_equal(a$P, b$P, tolerance = 1e-12)
})

test_that("readers never see their own articles", {
  m <- minimal_model(two_group(n = 37, seed = 1), n_read = 10, m_source = 5)
  r <- simulate_model(m, days = 2, seed = 1)
  expect_equal(unname(diag(r$E[1:3, 1:3])), c(0, 0, 0))
})

test_that("simulation agrees with expected values (z-scores)", {
  m1 <- minimal_model(two_group(n = 97, seed = 5), n_read = 20, m_source = 20); m0 <- set_rule(m1, rec_random())
  ck <- check_against_exact(gains_runs(m0, m1, days = 5, seeds = 1:12), gains(exact(m0), exact(m1)))
  expect_lt(ck$max_abs_z, 4)
})

test_that("exact() refuses models with components that have no exact form", {
  m <- minimal_model(two_group(n = 17, seed = 1), n_read = 5, m_source = 3)
  m$update <- structure(function(state, events) state, class = c("minirec_component", "function"), kind = "update", label = "custom")
  expect_error(exact(m), "no exact form for update")
})

test_that("small, spread-out example: exact values match simulation (N = 40, beta = 16)", {
  m1 <- minimal_model(two_group(mu = 0.2, n = 37, seed = 1), beta = 16, n_read = 10, m_source = 5)
  ex <- exact(m1)
  expect_equal(unname(rowSums(ex$E)), rep(10, nrow(ex$E)), tolerance = 1e-10)
  tot <- t(vapply(1:40, function(s) colSums(simulate_model(m1, days = 5, seed = s)$E[, 1:3]) / 5, numeric(3)))
  z <- (colMeans(tot) - colSums(ex$E[, 1:3])) / (apply(tot, 2, sd) / sqrt(nrow(tot)))
  expect_lt(max(abs(z)), 4)
})

test_that("shapes keep matrix form in both engines", {
  m <- minimal_model(two_group(n = 37, seed = 1), n_read = 10, m_source = 5,
                     rule = rec_proximity(linear_shape(0.6)))
  m <- set_components(m, like_distance(linear_shape(0.8)))
  expect_silent(ex <- exact(m))
  expect_silent(simulate_model(m, days = 1, seed = 1))
  expect_true(all(is.finite(ex$E)))
})

test_that("bad weights and like probabilities are rejected", {
  pop <- two_group(n = 17, seed = 1)
  bad_w <- component(function(state, pool, readers) { W <- matrix(1, length(readers), nrow(pool)); W[1, 1] <- NA; W },
                     "recommend", "NA weight")
  m <- set_components(minimal_model(pop, n_read = 5, m_source = 3), bad_w)
  expect_error(simulate_model(m, days = 1), "finite and non-negative")
  m2 <- set_components(minimal_model(pop, n_read = 5, m_source = 3), like_distance(function(d) 2 * exp(-d)))
  expect_error(simulate_model(m2, days = 1), "\\[0, 1\\]")
  expect_error(exact(m2), "\\[0, 1\\]")
})

test_that("the default focal source is the one nearest the middle, whatever the order", {
  pop <- population(seq(0.05, 0.95, length.out = 47), sources = c(right = 1, center = 0.5, left = 0))
  m1 <- minimal_model(pop, n_read = 10, m_source = 5); m0 <- set_rule(m1, rec_random())
  expect_identical(gains(exact(m0), exact(m1))$focal, "center")
})

test_that("two_group keeps each group inside its window", {
  x <- two_group(mu = 0.45, seed = 3)$x
  ord <- x[-(1:3)]
  expect_true(all(ord[1:248] <= 0.49) && all(ord[249:497] >= 0.51))
  expect_true(all(two_group(mu = 0.1, seed = 3)$x[4:251] >= 0))
})

test_that("own components: component(), set_components(), set_rule()", {
  pop <- two_group(n = 37, seed = 1); m <- minimal_model(pop, n_read = 10, m_source = 5)
  expect_error(set_components(m, function(state, events) state), "component\\(\\)")
  expect_error(set_rule(m, like_distance(exp_like(2))), "recommend component")
  near_only <- component(function(state, pool, readers) {
    xr <- state$users$x[match(readers, state$users$id)]; 1 * (abs(outer(xr, pool$x, "-")) < 0.6) }, "recommend", "within 0.6")
  m2 <- set_rule(m, near_only)
  expect_identical(attr(m2$recommend, "label"), "within 0.6")
  expect_error(exact(m2), "no exact form for recommend")
  expect_silent(simulate_model(m2, days = 2, seed = 1))
  expect_error(component(identity, "rank"), "kind must be")
})

test_that("the engine zeroes own articles before a custom read; bad read output is caught", {
  pop <- two_group(n = 37, seed = 1); m <- minimal_model(pop, n_read = 10, m_source = 5)
  greedy <- component(function(state, pool, W, U, readers) t(apply(W, 1, function(w) order(-w)[1:10])), "read", "top 10 by weight")
  r <- simulate_model(set_components(m, greedy), days = 1, seed = 1)
  expect_equal(unname(diag(r$E[1:3, 1:3])), c(0, 0, 0))
  bad <- component(function(state, pool, W, U, readers) matrix(NA_integer_, length(readers), 10), "read", "broken")
  expect_error(simulate_model(set_components(m, bad), days = 1), "read component must return")
})

test_that("an update that changes who reads is refused", {
  pop <- two_group(n = 37, seed = 1); m <- minimal_model(pop, n_read = 10, m_source = 5)
  stop_reading <- component(function(state, events) { state$users$reads[10] <- FALSE; state }, "update", "one user stops reading")
  expect_error(simulate_model(set_components(m, stop_reading), days = 2), "changed who reads")
})

test_that("seeds do not change the caller's random number stream", {
  set.seed(42); a <- runif(1); set.seed(42); invisible(two_group(seed = 1)); invisible(uniform_population(seed = 2))
  invisible(add_position_error(two_group(seed = 1), 0.1, seed = 3)); expect_identical(runif(1), a)
  expect_identical(two_group(seed = 5)$x, two_group(seed = 5)$x)
})

test_that("default focal source: errors where there is no single middle source", {
  df <- minirec:::default_focal
  expect_error(df(c(a = 0, b = 0.4, c = 0.6, d = 1)), "equally near")
  expect_error(df(c(a = 0, b = 0.3, c = 0.7, d = 1)), "equally near")
  expect_error(df(c(left = 0, right = 1)), "fewer than three")
  expect_error(df(NULL), "no source positions")
  expect_identical(df(c(a = 0, b = 0.45, c = 1)), "b")
  set.seed(2); m2 <- minimal_model(population(runif(37), sources = c(left = 0, right = 1)), n_read = 10, m_source = 5)
  expect_error(gains(exact(set_rule(m2, rec_random())), exact(m2)), "fewer than three")
  expect_identical(gains(exact(set_rule(m2, rec_random())), exact(m2), focal = "left")$vs, "right")
})

test_that("realized likes agree with expected values", {
  m1 <- minimal_model(two_group(n = 97, seed = 5), n_read = 20, m_source = 20); m0 <- set_rule(m1, rec_random())
  ck <- check_against_exact(gains_runs(m0, m1, days = 5, seeds = 1:30, likes = "realized"), gains(exact(m0), exact(m1)))
  expect_lt(ck$max_abs_z, 4); expect_gt(ck$p_chisq, 0.001)
})
