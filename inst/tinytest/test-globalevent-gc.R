# Test just this file: tinytest::run_test_file("inst/tinytest/test-globalevent-gc.R")

# A model whose global event function can reach the model must still be
# garbage collected (#217). A finalizer on an environment stored as an
# attribute of the model tells us whether the model object was freed.
count_freed <- function(make_fun, n = 5) {
  freed <- 0
  for (i in seq_len(n)) local({
    m <- ModelSIR("x", 0.01, 0.5, 0.3) |>
      agents_smallworld(n = 1000, k = 5, d = FALSE, p = 0.01)
    verbose_off(m)
    e <- new.env()
    reg.finalizer(e, function(e) freed <<- freed + 1)
    attr(m, "sentinel") <- e
    add_globalevent(m, globalevent_fun(make_fun(m), name = "x", day = -99))
    run(m, ndays = 5, seed = i)
  })
  invisible(gc())
  freed
}

# The closure cannot reach the model
noop <- function(m) invisible(NULL)
expect_equal(count_freed(function(m) noop), 5)

# The closure's environment holds the model
expect_equal(count_freed(function(m) function(m2) invisible(NULL)), 5)

# The event function still runs, also after the event object is gone and
# after the model is cloned
calls <- 0
m <- ModelSIR("x", 0.01, 0.5, 0.3) |>
  agents_smallworld(n = 1000, k = 5, d = FALSE, p = 0.01)
verbose_off(m)
local({
  f <- function(model) calls <<- calls + 1
  add_globalevent(m, globalevent_fun(f, name = "counter", day = -99))
})
invisible(gc())
run(m, ndays = 5, seed = 1)
expect_equal(calls, 5)

m2 <- clone_epi(m)
rm(m)
invisible(gc())
run(m2, ndays = 5, seed = 1)
expect_equal(calls, 10)
