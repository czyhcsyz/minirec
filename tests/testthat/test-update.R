## The drift update of the adding-components vignette, and the checks simulate_model() makes after
## every update.

drift_fn <- function(state, events) {
  e <- events[events$liked == 1, ]
  pull <- tapply(state$articles$x[match(e$article, state$articles$id)], e$reader, mean)
  i <- match(as.integer(names(pull)), state$users$id)
  keep <- state$users$role[i] != "source"; i <- i[keep]; pull <- pull[keep]   # sources stay put
  state$users$x[i] <- state$users$x[i] + 0.05 * (pull - state$users$x[i])
  state
}

test_that("drift moves ordinary readers toward the articles they liked, not sources", {
  pop <- population(c(0.2, 0.4, 0.8), sources = c(left = 0, right = 1))
  st <- list(users = as.data.frame(pop), day = 1L, memory = list(),
             articles = data.frame(id = 1:3, author = c(1L, 2L, 5L), born = 1L, x = c(0, 1, 0.8)))
  ev <- data.frame(reader = c(3L, 3L, 4L, 1L, 5L), article = c(1L, 3L, 2L, 3L, 1L),
                   author = c(1L, 5L, 2L, 5L, 1L), prob = 0.5, liked = c(1L, 1L, 1L, 1L, 0L))
  x0 <- st$users$x; x1 <- drift_fn(st, ev)$users$x
  expect_equal(x1[3], 0.2 + 0.05 * (mean(c(0, 0.8)) - 0.2))     # reader 3 liked articles at 0 and 0.8
  expect_equal(x1[4], 0.4 + 0.05 * (1 - 0.4))                   # reader 4 liked one at 1
  expect_identical(x1[5], x0[5])                                # reader 5 liked nothing
  expect_identical(x1[1:2], x0[1:2])                            # sources stay put, even when they like
})

test_that("a model with drift simulates, positions move, sources stay, exact() refuses", {
  pop <- two_group(n = 37, seed = 1)
  seen <- new.env()
  drift <- component(function(state, events) {
    st <- drift_fn(state, events); seen$x <- st$users$x; st
  }, "update", "drift toward liked articles")
  m <- set_components(minimal_model(pop, n_read = 10, m_source = 5), drift)
  expect_silent(r <- simulate_model(m, days = 3, seed = 1))
  src <- pop$role == "source"
  expect_identical(seen$x[src], pop$x[src])
  expect_true(any(seen$x[!src] != pop$x[!src]))
  expect_true(all(seen$x >= 0 & seen$x <= 1))
  expect_error(exact(m), "no exact form for update")
})

test_that("simulate_model() checks what an update returns", {
  pop <- two_group(n = 17, seed = 1)
  m <- minimal_model(pop, n_read = 5, m_source = 3)
  run <- function(f) simulate_model(set_components(m, component(f, "update", "test")), days = 2, seed = 1)
  expect_error(run(function(state, events) { state$users$x[5] <- NA; state }), "finite numbers")
  expect_error(run(function(state, events) { state$users$x[5] <- 1.2; state }), "outside \\[0, 1\\]")
  expect_error(run(function(state, events) { state$users <- state$users[-5, ]; state }), "changed the users")
  expect_error(run(function(state, events) { state$users$reads[5] <- FALSE; state }), "changed who reads")
  expect_error(run(function(state, events) state$users), "must return the state")
  expect_silent(run(function(state, events) { state$memory$n <- c(state$memory$n, nrow(events)); state }))
})
