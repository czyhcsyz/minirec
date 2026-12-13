example <- function() {
  d <- read.csv(system.file("extdata", "example_counts.csv", package = "minirec"))
  w <- function(v) tapply(d[[v]], list(d$reader, factor(d$source, c("left", "center", "right"))), identity)
  list(n0 = w("n0"), n1 = w("n1"), p = w("p"))
}

test_that("source_gains() reproduces the reference decomposition from the example counts", {
  e <- example()
  d <- source_gains(e$n0, e$n1, e$p, focal = "center")
  tab <- d$table[d$table$group %in% c("center", "left+right"), ]
  want <- rbind(c(0.863, 0.306, 0.321, 1.049, 0.983, 0.216, 0.232),
                c(0.697, 0.252, 0.449, 1.780, 0.999, 0.879, 0.889))
  got <- as.matrix(tab[c("a", "like_rate_base", "like_rate_new", "g", "rho0", "cv0_h", "cv0_p")])
  expect_equal(unname(round(got, 3)), want)
  expect_equal(unname(round(d$relative, 3)), c(1.238, 0.589, 0.730))
  expect_equal(d$table$g, 1 + d$table$rho0 * d$table$cv0_h * d$table$cv0_p, tolerance = 1e-12)
})

test_that("response term: changed like probabilities", {
  e <- example(); p1 <- e$p * 1.3; p1[p1 > 1] <- 1
  d <- source_gains(e$n0, e$n1, e$p, p1, focal = "center")
  t <- d$table
  direct <- colSums(e$n1 * p1) / colSums(e$n1) / (colSums(e$n0 * e$p) / colSums(e$n0))
  expect_equal(t$g[1:3], unname(direct), tolerance = 1e-12)
  expect_equal(t$g, 1 + t$rho0 * t$cv0_h * t$cv0_p + t$b, tolerance = 1e-12)
  expect_true(all(t$b > 0))
})

test_that("readers the baseline never reaches", {
  e <- example(); n0 <- e$n0; n0[1:40, ] <- 0
  d <- source_gains(n0, e$n1, e$p, focal = "center"); t <- d$table
  reached <- source_gains(n0[-(1:40), ], e$n1[-(1:40), ], e$p[-(1:40), ], focal = "center")$table
  expect_equal(t$a, reached$a / (1 - t$new_share), tolerance = 1e-12)
  rate_reached <- reached$like_rate_new
  expect_equal(t$g, t$g_reached + t$new_share * (t$like_rate_new_readers - rate_reached) / t$like_rate_base, tolerance = 1e-12)
  expect_equal(t$g_reached, reached$g, tolerance = 1e-12)
})

test_that("results and lists of runs are accepted; lists are summed", {
  m1 <- minimal_model(two_group(n = 57, seed = 2), n_read = 10, m_source = 5); m0 <- set_rule(m1, rec_random())
  r1 <- lapply(1:3, function(s) simulate_model(m1, 2, s)); r0 <- lapply(1:3, function(s) simulate_model(m0, 2, s))
  d <- source_gains(n0 = r0, n1 = r1)
  E0 <- Reduce(`+`, lapply(r0, `[[`, "E")); E1 <- Reduce(`+`, lapply(r1, `[[`, "E"))
  expect_equal(d$table$a[1:3], unname(colSums(E1[, 1:3]) / colSums(E0[, 1:3])))
  expect_equal(d$runs, 3)
  expect_identical(d$focal, "center")
  ex <- source_gains(n0 = exact(m0), n1 = exact(m1))
  expect_equal(ex$runs, 0)
  expect_equal(unname(ex$relative), unname(gains(exact(m0), exact(m1))$relative), tolerance = 1e-12)
})

test_that("matrix input needs a focal group or positions", {
  e <- example()
  expect_error(source_gains(e$n0, e$n1, e$p), "focal")
  expect_identical(source_gains(e$n0, e$n1, e$p, positions = c(left = 0, center = 0.5, right = 1))$focal, "center")
  expect_error(source_gains(e$n0, e$n1), "like probabilities")
})

test_that("counts are compared per day, whatever the number of days", {
  m1 <- minimal_model(two_group(n = 57, seed = 2), n_read = 10, m_source = 5); m0 <- set_rule(m1, rec_random())
  e0 <- exact(m0); e1 <- exact(m1); e30 <- exact(m1, days = 30)
  expect_equal(source_gains(n0 = e0, n1 = e30)$table, source_gains(n0 = e0, n1 = e1)$table, tolerance = 1e-12)
  expect_equal(gains(e0, e30)$relative, gains(e0, e1)$relative, tolerance = 1e-12)
  s <- simulate_model(m1, 30, 1)
  expect_lt(max(abs(log(source_gains(n0 = e0, n1 = s)$table$a / source_gains(n0 = e0, n1 = e1)$table$a))), 0.05)
  r <- lapply(1:2, function(k) simulate_model(m1, 3, k))
  expect_equal(source_gains(n0 = e0, n1 = r)$table$a[1:3],
               unname(colSums(r[[1]]$E[, 1:3] + r[[2]]$E[, 1:3]) / 6 / colSums(e0$E[, 1:3])))
})

test_that("matrices are matched by source and reader names", {
  e <- example(); rev_src <- c("right", "center", "left"); rev_rd <- rev(rownames(e$n1))
  a <- source_gains(e$n0, e$n1, e$p, focal = "center")
  b <- source_gains(e$n0, e$n1[rev_rd, rev_src], e$p[, rev_src], focal = "center")
  expect_equal(b$table, a$table)
  n1 <- e$n1; colnames(n1)[1] <- "west"
  expect_error(source_gains(e$n0, n1, e$p, focal = "center"), "same source names")
  expect_error(source_gains(e$n0, e$n1[-1, ], e$p, focal = "center"), "same readers")
})

test_that("focal and comparison groups must be non-empty and disjoint", {
  e <- example()
  expect_error(source_gains(e$n0, e$n1, e$p, focal = "center", vs = c("center", "left")), "must not share")
  expect_error(source_gains(e$n0, e$n1, e$p, focal = c("left", "center", "right")), "at least one source")
  expect_error(source_gains(e$n0, e$n1, e$p, focal = "middle"), "source names")
})
