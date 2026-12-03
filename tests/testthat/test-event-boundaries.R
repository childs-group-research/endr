test_that("the pre-intervention dynamics stop at the scheduled boundary", {
  # The clock declines as 1.25 - t. The recipient's form is defined only
  # up to t = 0.75, when an intervention can replace the state.
  form <- function(x, dx) {
    if (dx == 0) return(-1)
    if (dx < 0.5 - 1e-8) stop("Evaluated beyond the intervention boundary.")
    0
  }
  web <- species(c("clock", "target")) + food_web(matrix(FALSE, 2, 2))
  spec <- default_model(web, logistic_growth(growth_rate = 0), classic_response(),
                        metabolism(0), mortality(0),
                        competition_layer(list(clock = "target"), functional_form = form))
  plan <- build_model(spec)[["plan"]]
  times <- c(0, 0.3, 0.75)
  for (method in c("lsodar", "radau")) {
    advance <- function(threshold) {
      solve_segment(plan, c(1.25, 3), times, solver_control(method = method),
                    c(TRUE, TRUE), threshold)
    }
    # The same hard boundary applies with extinction detection disabled.
    expect_equal(as.numeric(advance(NULL)$states[3, ]), c(0.5, 3), tolerance = 1e-12)
    on_boundary <- advance(c(0.5, 0))
    expect_identical(on_boundary$time, times)
    expect_identical(on_boundary$extinct, 1L)
    # A crossing 1e-7 time units after the intervention cannot affect it.
    after <- advance(c(0.5 - 1e-7, 0))
    expect_identical(after$time, times)
    expect_identical(after$extinct, integer())
  }
})
