test_that("one article read: inclusion probability is the weight share", {
  W <- matrix(c(1, 2, 3), 1, 3)
  p <- exact_pi(W, counts = c(1, 1, 1), self = NA, n_read = 1, nodes = 48)$pi
  expect_equal(as.numeric(p), c(1, 2, 3) / 6, tolerance = 1e-10)
})

test_that("equal weights: every article is seen with probability n_read / pool size", {
  N <- 40; W <- matrix(1, N, N); cnt <- c(rep(10, 3), rep(1, N - 3))
  p <- exact_pi(W, cnt, self = 1:N, targets = 1:3, n_read = 20)$pi
  K <- sum(cnt) - cnt; want <- matrix(20 / K, N, 3); want[cbind(1:3, 1:3)] <- 0
  expect_equal(p, want, tolerance = 1e-10, ignore_attr = TRUE)
})

test_that("a pool of exactly n_read articles is shown in full; own articles never", {
  p <- exact_pi(matrix(1, 3, 3), counts = c(2, 2, 2), self = 1:3, n_read = 4)$pi
  expect_equal(p, 1 - diag(3), ignore_attr = TRUE)
})

test_that("too few positive-weight articles is an error", {
  W <- matrix(c(1, 0, 0), 1, 3)
  expect_error(exact_pi(W, counts = c(1, 1, 1), self = NA, n_read = 2), "fewer than n_read")
})

test_that("a marginal article equals an extra one-article author in a large pool", {
  set.seed(1); N <- 60; x <- runif(N); W <- exp(-4 * abs(outer(x, x, "-")))
  z <- 0.3; wz <- exp(-4 * abs(x - z))
  m <- exact_pi(W, rep(2, N), self = 1:N, targets = integer(0), n_read = 10, Wz = cbind(wz))$pi_marginal
  a <- exact_pi(cbind(W, wz), c(rep(2, N), 1), self = 1:N, targets = N + 1, n_read = 10)$pi
  expect_equal(as.numeric(m), as.numeric(a), tolerance = 1e-12)   # identical: the target competes with the same pool
})

test_that("reproduces the paper's stored probabilities (population 60018010, beta = 4)", {
  f <- system.file("extdata", "pop60018010_pi_q1_beta4.csv", package = "recgain")
  d <- read.csv(f, colClasses = c("character", "numeric", "numeric", "numeric"))
  x <- as.numeric(d$x); N <- length(x)
  p <- exact_pi(exp(-4 * abs(outer(x, x, "-"))), c(rep(100, 3), rep(1, N - 3)), self = 1:N, targets = 1:3)$pi
  expect_equal(p, as.matrix(d[, 2:4]), tolerance = 1e-9, ignore_attr = TRUE)
})

## ---- small pools and widely spread weights (where a single quadrature panel fails) -----------

incl_brute <- function(w, n) {          # P(article among the first n draws of successive weighted sampling)
  K <- length(w); P <- numeric(K)
  rec <- function(avail, prob, k) {
    if (k == n || !any(avail)) return(invisible())
    tot <- sum(w[avail])
    for (j in which(avail)) { pj <- prob * w[j] / tot; P[j] <<- P[j] + pj; a <- avail; a[j] <- FALSE; rec(a, pj, k + 1) }
  }
  rec(w > 0, 1, 0); P
}

identity_check <- function(Ks, spreads) {
  set.seed(11)
  for (K in Ks) for (spread in spreads) for (n in unique(c(1, 2, 5, K - 1))) {
    if (n >= K) next
    w <- 10^stats::runif(K, -spread, 0)
    p <- exact_pi(matrix(w, 1), rep(1, K), self = NA, targets = 1:K, n_read = n)$pi
    expect_equal(sum(p), n, tolerance = 1e-10, info = sprintf("K %d, spread 1e-%d, n_read %d", K, spread, n))
  }
}
test_that("identity: a reader sees n_read articles in expectation, whatever the weights", { identity_check(c(5, 12, 40), c(2, 4)) })
test_that("identity, larger pools and wider spreads", { skip_on_cran(); identity_check(c(5, 12, 40, 200), c(2, 4, 6)) })

test_that("small pools match exact enumeration (unequal and zero weights, several articles per author, own articles, marginal articles)", {
  set.seed(7); worst <- 0; worst_m <- 0
  for (rep in 1:80) {
    A <- sample(2:5, 1); cnt <- sample(1:3, A, replace = TRUE); R <- sample(1:3, 1)
    W <- matrix(stats::rexp(R * A) * (stats::runif(R * A) > 0.15), R, A); W[W > 0] <- W[W > 0] * 10^stats::runif(sum(W > 0), -3, 0)
    self <- sample(c(NA, seq_len(A)), R, replace = TRUE); wz <- matrix(10^stats::runif(R, -3, 0), R, 1)
    Kr <- sapply(1:R, function(r) sum(cnt[setdiff(which(W[r, ] > 0), self[r])]))
    if (min(Kr) < 1 || sum(cnt) > 9) next
    n <- sample(1:min(Kr), 1)
    out <- exact_pi(W, cnt, self = self, targets = 1:A, n_read = n, Wz = wz)
    for (r in 1:R) {
      own <- if (is.na(self[r])) integer(0) else self[r]
      au <- rep(1:A, cnt); w <- W[r, au]; w[au %in% own] <- 0
      pb <- incl_brute(w, n); want <- sapply(1:A, function(a) if (a %in% own || W[r, a] == 0) 0 else mean(pb[au == a]))
      worst <- max(worst, abs(out$pi[r, ] - want))
      pm <- incl_brute(c(w, wz[r, 1]), n); worst_m <- max(worst_m, abs(out$pi_marginal[r, 1] - pm[length(pm)]))
    }
  }
  expect_lt(worst, 1e-10); expect_lt(worst_m, 1e-10)
})

test_that("in the hard regime, 96 nodes agree with 1536 nodes", {
  set.seed(3)
  for (K in c(10, 20, 50)) for (n in c(1, 5)) {
    w <- 10^stats::runif(K, -4, 0)
    f <- function(nd) exact_pi(matrix(w, 1), rep(1, K), self = NA, targets = 1:K, n_read = n, nodes = nd)$pi
    expect_lt(max(abs(f(96) - f(1536))), 1e-10)
  }
})

test_that("invalid post counts are rejected", {
  expect_error(exact_pi(matrix(1, 2, 3), c(1, 0, 2), self = NA, targets = 1:3, n_read = 1), "at least one article")
  expect_error(exact_pi(matrix(1, 2, 3), c(1, -1, 2), self = NA, targets = 1, n_read = 1), "non-negative")
})

test_that("steps in arrivals caused by non-target articles are resolved (third audit)", {
  ## heavy ordinary authors near the reader, light targets: the arrivals jump where no target weight is
  W <- matrix(c(rep(1e-6, 3), rep(1, 110), rep(1e-6, 500)), 1)
  a <- exact_pi(W, c(100, 100, 100, rep(1, 610)), targets = 1:3)
  expect_equal(a$pi[1, 1], 2.3530926251e-06, tolerance = 1e-8)        # independent integral
  W2 <- matrix(c(rep(1e-6, 3), rep(1, 110), rep(1e-6, 30)), 1)         # small pool: identity check runs
  a2 <- exact_pi(W2, c(10, 10, 10, rep(1, 140)), targets = 1:3)
  expect_equal(a2$pi[1, 1], 2.3532509104e-06, tolerance = 1e-8)
  ## the paper's components at a smaller scale
  m <- minimal_model(uniform_population(n = 197, seed = 2), beta = 16, m_source = 20, n_read = 20)
  expect_equal(unname(exact(m)$pi[3, 2]), 6.7703869359e-04, tolerance = 1e-8)
})

test_that("a sharp logistic rule agrees with forced splitting", {
  skip_on_cran()
  m <- minimal_model(uniform_population(seed = 1), rule = rec_proximity(logistic_shape(0.15, 0.005)))
  st <- list(users = as.data.frame(m$pop)); cnt <- attr(m$post, "exact")(st)$counts
  W <- attr(m$recommend, "exact")$weights(st, m$pop$id, m$pop$id)
  a <- exact_pi(W, cnt, self = seq_len(nrow(W)), targets = 1:3)
  b <- exact_pi(W, cnt, self = seq_len(nrow(W)), targets = 1:3, Wz = matrix(apply(W, 1, max), ncol = 1))  # forces splitting
  expect_lt(max(abs(a$pi - b$pi) / pmax(b$pi, 1e-4)), 1e-8)
})

test_that("Wz and self are checked", {
  W <- matrix(1, 2, 4)
  expect_error(exact_pi(W, rep(2, 4), self = c(1, 9), n_read = 2), "self must be")
  expect_error(exact_pi(W, rep(2, 4), self = 1:3, n_read = 2), "one entry per reader")
  expect_error(exact_pi(W, rep(2, 4), n_read = 2, Wz = matrix(c(1, NA), 2)), "finite and non-negative")
})

test_that("small n_read: two heavy articles, each step below the arrival criterion (fourth audit)", {
  r <- exact_pi(matrix(c(1, 8.16e-05, 5.26e-05), 1), c(2L, 6L, 287L), targets = 3L, n_read = 3L)
  expect_equal(r$pi[1, 1], 0.00337625169592, tolerance = 1e-10)   # independent integral
})
