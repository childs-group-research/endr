test_that("grouped feeding uses the realised diet and efficiencies at every Hill power", {
  labels <- c("p", "fish", "q", "snail")
  web <- species(labels) + food_web(list(fish = c("p", "q"), snail = c("p", "q")))
  links <- data.frame(consumer = rep(c("fish", "snail"), each = 2), resource = rep(c("p", "q"), 2))
  for (difference in c(0, 2^-45, 0.15)) {
    preferences <- transform(links, value = c(0.5, 0.5, 0.5 + difference, 0.5 - difference))
    efficiencies <- transform(links, value = c(0.6, 0.6, 0.6 + difference, 0.6))
    for (h in c(0, 1, 1.35, 2)) {
      law <- bioenergetic_response(hill_exponent = h, consumers_preferences = preferences,
                                   efficiency = efficiencies)
      model <- build_model(default_model(web, law))
      plan <- model[["plan"]]
      ptr <- make_native_plan(plan, "grouped")
      layout <- .Call(C_endr_plan_layout, ptr)
      expect_identical(layout$offsets, c(0L, 0L, 2L, 2L, 4L))
      expect_equal(layout$row_weight[4], if (difference == 0) 0.5 else -1)
      expect_equal(layout$prey_efficiency[1], if (difference == 0) 0.6 else -1)
      for (live in list(rep(TRUE, 4), c(FALSE, TRUE, TRUE, FALSE))) {
        state <- c(0, 0.8, -0.5, 0.12)
        expected <- reference_rates(model, state, live)
        actual <- native_rates(plan, state, live, ptr)
        expect_true(all(abs(actual - expected) <= 1e-12 + 1e-9 * abs(expected)))
      }
    }
  }
  for (pools in c(0L, 2L, 16L)) {
    growth <- if (pools) nutrient_intake(pools) else logistic_growth()
    model <- build_model(default_model(web, growth))
    plan <- model[["plan"]]
    ptr <- make_native_plan(plan, "grouped")
    initial <- setNames(c(rep(0.1, 4), rep(2, pools)), c(labels, plan$nutrient_labels))
    for (method in c("lsodar", "radau")) {
      advance <- function(native) integrate_states(model, initial, c(0, 0.1, 0.25),
          solver_control(method = method), extinction_control(), NULL, list(), native)
      reference <- advance(NULL)
      grouped <- advance(ptr)
      expect_true(all(grouped$native_calls > 0))
      expect_identical(grouped$time, reference$time)
      expect_true(all(abs(grouped$states - reference$states) <= 1e-8 + 1e-6 * abs(reference$states)))
    }
  }
  model <- build_model(masked_diet_spec())
  plan <- model[["plan"]]
  expect_equal(native_rates(plan, c(0, 12, 1), c(FALSE, TRUE, TRUE), make_native_plan(plan, "grouped")),
               c(dead = 0, live = -2, grazer = 0.5), tolerance = 1e-14)
})

test_that("both linear representations use the same signed coefficients and masked states", {
  for (spec in list(cannibal_spec(), cannibal_spec(1), linear_density_spec(8L, 40L))) {
    model <- build_model(spec)
    plan <- model[["plan"]]
    dense <- make_native_plan(plan, "dense")
    sparse <- plan$cache$sparse
    a <- .Call(C_endr_plan_layout, sparse)
    b <- .Call(C_endr_plan_layout, dense)
    expect_identical(b$intrinsic, a$intrinsic)
    expect_identical(b$dense_matrix, as.matrix(a$signed_matrix))
    expect_equal(dim(b$signed_matrix), c(0, 0))
    expect_identical(.Call(C_endr_plan_info, sparse)$density, .Call(C_endr_plan_info, dense)$density)
    initial <- setNames(seq_along(plan$labels) / 10, plan$labels)
    live <- seq_along(initial) > 1L
    actual <- native_rates(plan, -initial, live, dense)
    expected <- reference_rates(model, -initial, live)
    expect_true(all(abs(actual - expected) <= 1e-12 + 1e-9 * abs(expected)))
    for (method in c("lsodar", "radau")) {
      advance <- function(ptr) integrate_states(model, initial, c(0, 0.1, 0.25),
          solver_control(method = method), extinction_control(unname(initial[1])), NULL, list(), ptr)
      reference <- advance(NULL)
      for (ptr in list(dense, sparse)) {
        run <- advance(ptr)
        expect_true(all(run$native_calls > 0))
        expect_identical(run$log, reference$log)
        expect_true(all(abs(run$states - reference$states) <= 1e-8 + 1e-6 * abs(reference$states)))
      }
    }
  }
})

test_that("dense allocation failures retain sparse coefficients only for automatic selection", {
  model <- build_model(linear_density_spec(128L, 3277L))
  plan <- model[["plan"]]
  ptr <- make_native_plan(plan, "auto", dense_byte_limit = 1)
  info <- .Call(C_endr_plan_info, ptr)
  expect_identical(info$effective, "sparse")
  expect_equal(info$density, 3277 / 128^2, tolerance = 0)
  expect_match(info$reason, "allocation")
  expect_error(make_native_plan(plan, "dense", dense_byte_limit = 1), "Dense allocation")
  expected <- reference_rates(model, rep(0.01, 128))
  expect_equal(native_rates(plan, rep(0.01, 128), pointer = ptr), expected, tolerance = 1e-12)
  run <- simulate_model(model, 0.01, c(0, 0.1), show_degenerated = FALSE)
  expect_true(all(run$native_calls > 0))
})

test_that("the sparse derivative matches signed and masked R trial states", {
  check <- function(model, state, live) {
    reference <- reference_rates(model, state, live)
    compiled <- native_rates(model[["plan"]], state, live)
    expect_identical(names(compiled), names(reference))
    expect_true(all(abs(compiled - reference) <= 1e-12 + 1e-9 * abs(reference)))
  }
  for (h in c(0, 1.35, 2)) {
    model <- build_model(masked_diet_spec(h))
    for (live in list(c(TRUE, TRUE, TRUE), c(FALSE, TRUE, TRUE), c(TRUE, TRUE, FALSE)))
      check(model, c(0, -0.4, 0.7), live)
  }
  for (e in c(0, 0.6, 1)) {
    model <- build_model(cannibal_spec(e))
    check(model, c(-1, 0.5), c(TRUE, TRUE))
    signed <- .Call(C_endr_plan_layout, model[["plan"]]$cache$sparse)$signed_matrix
    expect_equal(signed[2, 2], (e - 1) * 0.5)
    expect_equal(Matrix::nnzero(signed), sum(as.matrix(signed) != 0))
  }
  weights <- data.frame(consumer = c("a", "b"), resource = c("b", "a"), value = c(0.5, 1))
  model <- build_model(model_spec(species(c("a", "b")), food_web(weights),
                                  linear_response(consumption_rate = c(1, 2), efficiency = weights),
                                  logistic_growth(growth_rate = 0), mortality(0), metabolism(0)))
  check(model, c(2, -1), c(TRUE, TRUE))
})

test_that("the native loops keep producer rows when pools or species are empty", {
  web <- species(c("fish", "plant", "reed")) + food_web(list(fish = c("plant", "reed")))
  for (n in c(2L, 16L)) {
    content <- matrix(seq_len(2L * n) / (2L * n), nrow = 2L)
    law <- nutrient_intake(n, growth_rate = c(plant = 1, reed = 2), half_saturation = 0,
                          concentration = content)
    for (feeding in list(linear_response(efficiency = 0), classic_response(), bioenergetic_response())) {
      model <- build_model(default_model(web, law, feeding))
      for (first in c(0, 0.5)) {
        state <- c(0.2, 0.4, 0.6, first, rep(1, n - 1L))
        for (live in list(c(TRUE, FALSE, TRUE), rep(FALSE, 3))) {
          expected <- reference_rates(model, state, live)
          actual <- native_rates(model[["plan"]], state, live)
          expect_identical(names(actual), names(expected))
          expect_true(all(abs(actual - expected) <= 1e-12 + 1e-9 * abs(expected)))
        }
      }
    }
  }
})

test_that("reference derivatives preserve signed self-links and a masked diet", {
  fish <- build_model(cannibal_spec())
  grazer <- build_model(masked_diet_spec())
  expect_equal(reference_rates(fish, c(1, 1)), c(plant = -0.5, fish = 0.1), tolerance = 1e-14)
  expect_equal(reference_rates(grazer, c(0, 12, 1), c(FALSE, TRUE, TRUE)),
               c(dead = 0, live = -2, grazer = 0.5), tolerance = 1e-14)
  # A zero living prey contributes its diet weight at Hill exponent zero.
  expect_equal(reference_rates(grazer, c(0, 12, 1)),
               c(dead = -3.75, live = -1.25, grazer = 2), tolerance = 1e-14)
})

test_that("kernel eligibility cases have the specified realised laws and active functions", {
  cases <- backend_law_cases()
  for (i in seq_len(nrow(cases))) {
    model <- build_model(cases$spec[[i]])
    plan <- model[["plan"]]
    if (cases$case[i] == "partial") {
      expect_null(plan)
      expect_error(check_model(model), class = "end_incomplete_model")
    } else {
      expect_identical(plan$response, cases$feeding[i])
      expect_identical(plan$growth, cases$growth[i])
      if (cases$case[i] %in% c("full layer", "custom layer")) {
        expect_named(plan$layers, "facilitation")
        form <- if (cases$case[i] == "full layer") default_layer_functions$facilitation else `+`
        expect_identical(plan$layers$facilitation$functional_form, form)
      } else {
        expect_length(plan$layers, 0L)
      }
    }
  }
})

test_that("native plans own zero-based species maps and orient each compact matrix", {
  labels <- c("fish", "kelp", "snail", "reed")
  web <- species(labels) + food_web(list(fish = c("snail", "reed"), snail = "kelp"))
  content <- matrix(1:4 / 10, nrow = 2)
  mixed <- build_model(default_model(web, nutrient_intake(2, concentration = content)))
  native <- mixed[["plan"]]$cache$sparse
  expect_type(native, "externalptr")
  layout <- .Call(C_endr_plan_layout, native)
  expect_identical(layout$producer, c(1L, 3L))
  expect_identical(layout$consumers, c(0L, 2L))
  expect_identical(layout$pools, 2L)
  edges <- cbind(c(3L, 1L, 1L), c(2L, 3L, 4L))
  expect_equal(layout$denominator[edges], c(1, 0.5, 0.5), tolerance = 0)
  expect_equal(layout$loss[edges[, 2:1]], c(1, 0.5, 0.5) / c(0.45, 0.85, 0.45))
  expect_identical(layout$concentration, content)
  expect_error(.Call(C_endr_plan_layout, new("externalptr")), "Invalid or expired")
  layered <- build_model(default_model(web, facilitation_layer(list(fish = "reed"), intensity = 2)))
  pressure <- .Call(C_endr_plan_layout, layered[["plan"]]$cache$sparse)$facilitation
  expect_equal(as.numeric(pressure %*% 1:4), c(0, 0, 0, 2))
  expect_null(build_model(model_spec(web))[["plan"]])
  expect_null(build_model(default_model(web, linear_response()))[["plan"]])
})

test_that("signed occupancy fixtures straddle both automatic linear cutoffs", {
  cases <- data.frame(size = c(127L, 128L, 128L, 130L), nnz = c(3277L, 3276L, 3277L, 3380L),
                      dense = c(FALSE, FALSE, TRUE, TRUE))
  for (i in seq_len(nrow(cases))) {
    size <- cases$size[i]
    model <- build_model(linear_density_spec(size, cases$nnz[i]))
    plan <- model[["plan"]]
    expect_length(plan$consumer, 0)
    expect_length(plan$producer, size)
    # With unit growth and capacity, the signed matrix is exactly minus crowding.
    occupied <- Matrix::nnzero(-plan$parameters$producers_competition)
    expect_equal(occupied, cases$nnz[i])
    expect_identical(size >= 128 && occupied / size^2 >= 0.20, cases$dense[i])
    choice <- .Call(C_endr_plan_info, make_native_plan(plan, "auto"))
    expect_identical(choice$effective, if (cases$dense[i]) "dense" else "sparse")
    expect_identical(choice$density, occupied / size^2)
  }
})
