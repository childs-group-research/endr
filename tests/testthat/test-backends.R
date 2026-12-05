test_that("generated and boundary trajectories match R across entry paths and backends", {
  web <- food_web("cascade", n_species = 12, connectance = 0.18, tol_connectance = 1,
                  reject_if_disconnected = FALSE)
  layers <- list(competition = list(connectance = 0.5), facilitation = list(connectance = 0.5),
                 interference = list(connectance = 0.5), refuge = list(connectance = 0.5))
  specs <- list(bio = default_model(web, bioenergetic_response(hill_exponent = 1.35)),
                linear = default_model(web, linear_response(efficiency = 0.75)),
                layered = default_model(web, do.call(nontrophic_layers, layers)),
                nutrient2 = default_model(web, nutrient_intake(2)),
                nutrient16 = default_model(web, nutrient_intake(16), classic_response()),
                fallback = default_model(web, facilitation_layer(connectance = 0.5, functional_form = `+`)),
                decay = default_model(species("time"), food_web(matrix(FALSE, 1, 1)),
                                      growth_rate(0), metabolism(0), mortality(1)))
  forced <- list(bio = c("grouped", "sparse"), linear = c("sparse", "dense"), layered = "sparse",
                 nutrient2 = c("grouped", "sparse"), nutrient16 = "sparse",
                 fallback = character(), decay = c("grouped", "sparse"))
  for (name in names(specs)) {
    model <- build_model(specs[[name]], seed = 7)
    fixed <- model_recipe(model)
    plan <- model[["plan"]]
    labels <- plan$labels
    biomass <- setNames(seq_along(labels) / (2 * length(labels)), labels)
    pools <- plan$nutrient_labels
    nutrients <- if (length(pools)) setNames(c(0, rep(1, length(pools) - 1L)), pools)
    initial <- c(biomass, nutrients)
    times <- c(0, 0.125, 0.25, 0.5, 1)
    events <- if (name == "decay") list() else list(state_event(0.1875, function(t, state, model) {
      state$species[2L] <- 0
      state
    }))
    control <- extinction_control(if (name == "decay") 0.25 else 1e-12)
    requests <- c("auto", forced[[name]])
    if (length(forced[[name]])) {
      for (request in requests) {
        choice <- select_backend(plan, request)
        for (live in list(rep(TRUE, length(labels)), seq_along(labels) %% 3L != 1L)) {
          slope <- reference_rates(model, initial, live)
          compiled <- native_rates(plan, initial, live, choice$pointer)
          expect_identical(names(compiled), names(slope))
          expect_true(all(abs(compiled - slope) <= 1e-12 + 1e-9 * abs(slope)))
        }
      }
    }
    for (method in c("lsodar", "radau")) {
      solver <- solver_control(method = method)
      reference <- integrate_states(model, initial, times, solver, control, NULL, events, native = NULL)
      for (request in requests) {
        for (input in list(model, fixed)) {
          run <- simulate_model(input, biomass, times, solver = solver, nutrients = nutrients,
            extinction = control, events = events, backend = request, show_degenerated = FALSE)
          info <- paste(name, method, request, class(input))
          choice <- backend_info(run)
          expected <- if (name == "fallback") "r" else if (request == "auto") forced[[name]][1L] else request
          expect_identical(choice$effective, expected, info = info)
          expect_identical(all(run$native_calls > 0), name != "fallback", info = info)
          expect_identical(run$time, reference$time, info = info)
          expect_identical(run$status, reference$status, info = info)
          expect_identical(state_index(run)$name, names(initial), info = info)
          observed <- cbind(biomass_matrix(run), nutrient_matrix(run))
          expect_identical(dimnames(observed), dimnames(reference$states), info = info)
          expect_true(all(abs(observed - reference$states) <= 1e-8 + 1e-6 * abs(reference$states)), info = info)
          log <- extinctions(run)
          keys <- c("species", "index", "cause")
          expect_identical(log[keys], reference$log[keys], info = info)
          expect_true(all(abs(log$time - reference$log$time) <= 1e-7), info = info)
          for (at in c(0, 1)) {
            removed <- reference$log$index[reference$log$time <= at]
            expect_identical(get_topology(run, date = at), get_topology(model, without_species = removed),
                             info = info)
          }
        }
      }
    }
  }
})

test_that("public selection follows realised laws and preserves readiness errors", {
  cases <- backend_law_cases()
  for (i in seq_len(nrow(cases))) {
    spec <- cases$spec[[i]]
    model <- build_model(spec)
    expected <- cases$effective[i]
    expect_identical(backend_info(model)$effective, expected)
    if (is.na(expected)) {
      partial <- build_model(spec, backend = "dense")
      expect_match(backend_info(partial)$reason, "readiness")
      expect_error(simulate_model(partial, 1, 0:1), class = "end_incomplete_model")
      next
    }
    for (request in c("auto", "grouped", "sparse", "dense")) {
      advance <- function(x) simulate_model(x, 0.2, c(0, 0.1), backend = request,
        nutrients = if (length(model[["plan"]]$nutrient_labels)) 1, show_degenerated = FALSE)
      if (request != "auto" && !request %in% cases$eligible[[i]]) {
        err <- expect_error(build_model(spec, backend = request), class = "end_input_error")
        expect_match(conditionMessage(err), cases$growth[i], fixed = TRUE)
        expect_match(conditionMessage(err), cases$feeding[i], fixed = TRUE)
        expect_match(conditionMessage(err), paste(c("auto", cases$eligible[[i]]), collapse = ", "))
        expect_error(advance(model), class = "end_input_error")
      } else {
        for (input in list(spec, model)) {
          run <- advance(input)
          choice <- backend_info(run)
          expect_identical(choice$requested, request)
          expect_identical(choice$effective, if (request == "auto") expected else request)
          expect_identical(choice$adapter, if (expected == "r") "r" else "native")
          expect_identical(run$native_calls[["rhs"]] > 0, expected != "r")
          if (expected == "r") expect_match(choice$reason, "facilitation")
        }
      }
    }
  }
  for (invalid in list(NA_character_, "s", "r", "Dense", c("sparse", "dense"), NULL)) {
    expect_error(build_model(cases$spec[[1]], backend = invalid), class = "end_input_error")
  }
  expect_error(backend_info(cases$spec[[1]]), class = "end_input_error")
})

test_that("omission inherits, explicit auto reselects and overrides preserve previous runs", {
  model <- build_model(masked_diet_spec(), backend = "sparse")
  info <- backend_info(model)
  before <- simulate_model(model, 1, 0:1)
  auto <- simulate_model(model, 1, 0:1, backend = "auto")
  expect_identical(backend_info(before)$requested, "sparse")
  expect_identical(backend_info(before)$effective, "sparse")
  expect_identical(backend_info(auto)$effective, "grouped")
  expect_identical(backend_info(model), info)
  expect_identical(backend_info(get_model(auto)), info)
  expect_equal(biomass_matrix(auto), biomass_matrix(before), tolerance = 1e-8)
  expect_false(any(grepl("backend|cache", property_names(model))))
  expect_error(model$backend)
  changed <- backend_info(model)
  changed$effective <- "dense"
  expect_identical(backend_info(model), info)
  linear <- build_model(cannibal_spec(), backend = "dense")
  run <- simulate_model(linear, 1, 0:1, backend = "auto", show_degenerated = FALSE)
  expect_identical(backend_info(run)$effective, "sparse")
  expect_identical(backend_info(linear)$effective, "dense")
})

test_that("a spec run with an explicit backend draws exactly one realised web", {
  withr::local_preserve_seed()
  spec <- default_model(food_web("cascade", n_species = 8, connectance = 0.25,
                                 tol_connectance = 1, reject_if_disconnected = FALSE))
  set.seed(123)
  model <- build_model(spec, backend = "sparse")
  after <- .GlobalEnv$.Random.seed
  set.seed(123)
  run <- simulate_model(spec, 0.2, 0:1, backend = "sparse", show_degenerated = FALSE)
  expect_identical(.GlobalEnv$.Random.seed, after)
  expect_identical(get_model(run)$trophic$matrix, model$trophic$matrix)
  simulate_model(model, 0.2, 0:1, backend = "grouped", show_degenerated = FALSE)
  expect_identical(.GlobalEnv$.Random.seed, after)
})

test_that("an explicitly installed built-in form uses native callbacks with an R update", {
  spec <- default_model(food_web(list(snail = "kelp")),
                        facilitation_layer(list(snail = "kelp"),
                                           functional_form = default_layer_functions$facilitation))
  event <- state_event(0.125, function(time, state, model) {
    state$species["snail"] <- 0
    state
  })
  run <- simulate_model(spec, 0.3, c(0, 0.25), events = list(event), show_degenerated = FALSE)
  expect_identical(backend_info(run)$effective, "sparse")
  expect_true(all(run$native_calls > 0))
  expect_identical(extinctions(run)$cause, "intervention")
})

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
    sparse <- plan$cache$pointer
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

test_that("unrepresentable signed coefficients select R with one informative message", {
  make_spec <- function(capacity, crowding = 1) {
    model_spec(species("plant"), food_web(matrix(FALSE, 1, 1)),
               logistic_growth(growth_rate = 2, carrying_capacity = capacity,
                               producers_competition = matrix(crowding, 1, 1)),
               linear_response(efficiency = 1), metabolism(0), mortality(0))
  }
  spec <- make_spec(1e-309)
  reason <- "A signed logistic-linear coefficient exceeds the range of a double."
  notice <- paste("Using the R backend.", reason)
  messages <- utils::capture.output(model <- build_model(spec), type = "message")
  expect_identical(messages, notice)
  info <- backend_info(model)
  expect_identical(info$requested, "auto")
  expect_identical(info$effective, "r")
  expect_identical(info$reason, reason)
  expect_null(model[["plan"]]$cache$pointer)
  initial <- c(plant = 1e-309)
  expect_identical(reference_rates(model, initial), c(plant = 0))
  for (method in c("lsodar", "radau")) {
    solver <- solver_control(method = method)
    for (input in list(spec, model, unserialize(serialize(model, NULL)))) {
      messages <- utils::capture.output(
        run <- simulate_model(input, initial, 0:1, extinction = NULL, solver = solver,
                              show_degenerated = FALSE), type = "message")
      expect_identical(messages, notice)
      expect_identical(unname(biomass_matrix(run)[, 1]), rep(1e-309, 2))
      expect_identical(backend_info(run), c(info, list(adapter = "r")))
      expect_identical(run$native_calls, c(rhs = 0, root = 0))
    }
  }
  messages <- utils::capture.output(
    run <- simulate_model(model, initial, 0:1, extinction = NULL, backend = "auto",
                          show_degenerated = FALSE), type = "message")
  expect_identical(messages, notice)
  for (backend in c("sparse", "dense")) {
    err <- expect_error(build_model(spec, backend = backend), class = "end_input_error")
    expect_match(conditionMessage(err), reason, fixed = TRUE)
    expect_match(conditionMessage(err), backend, fixed = TRUE)
    expect_match(conditionMessage(err), 'backend = "auto"', fixed = TRUE)
    for (input in list(spec, model)) {
      expect_error(simulate_model(input, initial, 0:1, extinction = NULL, backend = backend),
                   "exceeds the range", class = "end_input_error")
    }
  }
  # The intermediate 2/K overflows here, but multiplying by C gives exactly 2.
  for (backend in c("sparse", "dense")) {
    messages <- utils::capture.output(
      finite <- build_model(make_spec(1e-309, 1e-309), backend = backend), type = "message")
    expect_length(messages, 0L)
    expect_identical(backend_info(finite)$effective, backend)
    expect_identical(native_rates(finite[["plan"]], 1), c(plant = 0))
  }
})

test_that("a dense plan releases temporary sparse coefficient storage", {
  bytes <- function(occupied) {
    model <- build_model(linear_density_spec(128L, occupied), backend = "dense")
    .Call(C_endr_plan_bytes, model[["plan"]]$cache$pointer)
  }
  expect_identical(bytes(128L^2L), bytes(0L))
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
    model <- build_model(masked_diet_spec(h), backend = "sparse")
    for (live in list(c(TRUE, TRUE, TRUE), c(FALSE, TRUE, TRUE), c(TRUE, TRUE, FALSE)))
      check(model, c(0, -0.4, 0.7), live)
  }
  for (e in c(0, 0.6, 1)) {
    model <- build_model(cannibal_spec(e))
    check(model, c(-1, 0.5), c(TRUE, TRUE))
    signed <- .Call(C_endr_plan_layout, model[["plan"]]$cache$pointer)$signed_matrix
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
  mixed <- build_model(default_model(web, nutrient_intake(2, concentration = content)), backend = "sparse")
  native <- mixed[["plan"]]$cache$pointer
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
  pressure <- .Call(C_endr_plan_layout, layered[["plan"]]$cache$pointer)$facilitation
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
    choice <- backend_info(model)
    expect_identical(choice$effective, if (cases$dense[i]) "dense" else "sparse")
    expect_identical(choice$density, occupied / size^2)
    bytes <- .Call(C_endr_plan_bytes, plan$cache$pointer)
    expect_gt(bytes, 0)
    if (cases$dense[i]) expect_gte(bytes, 8 * size^2)
  }
})
