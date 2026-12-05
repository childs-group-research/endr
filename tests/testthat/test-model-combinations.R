combination_cases <- utils::read.delim(test_path("fixtures", "model-combinations", "cases.tsv"),
                                      na.strings = "-")
combination_initial <- c(snail = 0.12, alga = 0.54, limpet = 0.18, kelp = 0.7)

combination_edges <- list(competition = list(kelp = "alga"), facilitation = list(limpet = "alga"),
                          interference = list(snail = "limpet"), refuge = list(kelp = "alga"))

combination_layers <- function(case) {
  if (case$layers == "none") character() else strsplit(case$layers, "+", fixed = TRUE)[[1L]]
}

combination_spec <- function(case) {
  web <- species(names(combination_initial)) +
    food_web(list(snail = "alga", limpet = c("alga", "kelp")))
  warm <- !is.na(case$temperature_K)
  if (warm) web <- web + temperature(case$temperature_K)
  active <- combination_layers(case)
  if (length(active)) {
    settings <- lapply(combination_edges[active], function(edge) list(topology = edge, intensity = 0.5))
    web <- web + do.call(nontrophic_layers, settings)
  }
  spec <- if (case$construction == "manual") model_spec(web) else default_model(web)
  if (case$construction %in% c("manual", "default")) {
    spec <- spec + body_mass(z = 10) + metabolic_class("all_invertebrates")
  }
  if (case$construction == "manual") {
    spec <- spec + metabolism(if (warm) "binzer2016" else "miele2019") + mortality(0)
  }
  if (identical(case$nutrient_signal, "nodes")) spec <- spec + nutrient_nodes(2)
  if (case$growth_request != "auto") {
    growth <- switch(case$growth_request, logistic = logistic_growth(), nutrient = nutrient_intake(2))
    spec <- spec + growth
  }
  if (case$feeding_request != "auto") {
    feeding <- switch(case$feeding_request, bioenergetic = bioenergetic_response(),
                      classic = classic_response(), linear = linear_response() + efficiency("miele2019"))
    spec <- spec + feeding
  }
  spec
}

expect_combination_run <- function(case) {
  spec <- combination_spec(case)
  model <- build_model(spec)
  label <- paste(unlist(case[1:6], use.names = FALSE), collapse = "/")
  providers <- components(model)
  growth_id <- c(logistic = "logistic_growth", nutrient = "nutrient_intake")[[case$resolved_growth]]
  expect_identical(providers$id[providers$family == "producer_growth"], growth_id, info = label)
  expect_identical(providers$id[providers$family == "functional_response"],
                   paste0(case$resolved_feeding, "_response"), info = label)
  if (!is.na(case$temperature_K) && startsWith(case$construction, "infer")) {
    # A warm default only supplies Binzer rates for the parent it selected.
    growth_rate <- if (case$growth_request == "auto") "binzer2016" else "miele2019"
    feeding_rate <- if (case$feeding_request == "auto") "binzer2016" else "miele2019"
    ids <- c("growth_rate", "attack_rate", "handling_time")
    expect_identical(providers$variant[match(ids, providers$id)],
                     c(growth_rate, feeding_rate, feeding_rate), info = label)
  }
  active <- combination_layers(case)
  installed <- providers$id[providers$family == "nontrophic_layer"]
  expect_setequal(sub("_layer$", "", installed), active)
  for (layer in active) {
    edge <- combination_edges[[layer]]
    species_names <- names(combination_initial)
    links <- matrix(FALSE, 4L, 4L, dimnames = list(species_names, species_names))
    links[names(edge), edge[[1L]]] <- TRUE
    expect_identical(as.matrix(layer_links(model, layer)), links, info = label)
    expect_identical(model_property(model, paste0(layer, ".intensity")), 0.5, info = label)
  }
  nutrients <- if (case$resolved_growth == "nutrient") c(n1 = 0.8, n2 = 1.2)
  state <- c(combination_initial, nutrients)
  fixture_names <- c(names(combination_initial), if (length(nutrients)) c("nutrient_1", "nutrient_2"))
  slope <- as.numeric(case[paste0("d_", fixture_names)])
  terminal <- as.numeric(case[paste0("end_", fixture_names)])
  rates <- biomass_rates(0, state, model[["plan"]])
  expect_identical(names(rates), names(state), info = label)
  # Per-coordinate tolerances are those of the pinned fixture (README.md).
  expect_true(all(abs(rates - slope) <= 1e-12 + 1e-9 * abs(slope)), info = label)
  forced <- switch(case$resolved_feeding, bioenergetic = c("grouped", "sparse"),
                   classic = "sparse", linear = if (length(nutrients)) "sparse" else c("sparse", "dense"))
  for (request in c("auto", forced)) {
    kernel <- if (request == "auto") forced[1L] else request
    choice <- select_backend(model[["plan"]], request)
    compiled <- native_rates(model[["plan"]], state, pointer = choice$pointer)
    expect_identical(names(compiled), names(state), info = label)
    expect_true(all(abs(compiled - slope) <= 1e-12 + 1e-9 * abs(slope)), info = label)
    for (method in c("lsodar", "radau")) {
      solver <- solver_control(method = method, rtol = 1e-9, atol = 1e-11)
      for (input in list(model, spec)) {
        info <- paste(label, request, method, class(input))
        run <- simulate_model(input, combination_initial, c(0, 0.25), nutrients = nutrients,
                              solver = solver, extinction = NULL, backend = request,
                              show_degenerated = FALSE)
        expect_identical(backend_info(run)$effective, kernel, info = info)
        expect_true(run$native_calls[["rhs"]] > 0, info = info)
        expect_identical(run$status, "completed", info = info)
        expect_identical(run$time, c(0, 0.25), info = info)
        expect_identical(state_index(run)$name, names(state), info = info)
        values <- cbind(biomass_matrix(run), nutrient_matrix(run))
        expect_identical(values[1L, ], state, info = info)
        expect_true(all(abs(values[2L, ] - terminal) <= 1e-8 + 1e-6 * abs(terminal)), info = info)
        expect_identical(nrow(extinctions(run)), 0L, info = info)
      }
    }
  }
  invisible(rates)
}

expect_base_pair <- function(growth, feeding) {
  rows <- subset(combination_cases, layers == "none" & is.na(temperature_K) &
                   growth_request == growth & feeding_request == feeding &
                   construction %in% c("manual", "default"))
  expect_identical(rows$construction, c("manual", "default"))
  expect_identical(rows$outcome, c("run", "run"))
  for (i in seq_len(nrow(rows))) expect_combination_run(rows[i, ])
}

test_that("explicit logistic growth and bioenergetic feeding reproduce both reference runs", {
  expect_base_pair("logistic", "bioenergetic")
})

test_that("explicit logistic growth and classic feeding reproduce both reference runs", {
  expect_base_pair("logistic", "classic")
})

test_that("explicit logistic growth and linear feeding reproduce both reference runs", {
  expect_base_pair("logistic", "linear")
})

test_that("explicit nutrient growth and bioenergetic feeding reproduce both reference runs", {
  expect_base_pair("nutrient", "bioenergetic")
})

test_that("explicit nutrient growth and classic feeding reproduce both reference runs", {
  expect_base_pair("nutrient", "classic")
})

test_that("explicit nutrient growth and linear feeding reproduce both reference runs", {
  expect_base_pair("nutrient", "linear")
})

test_that("temperature permits all explicit manual pairs and guards the default recipe", {
  rows <- subset(combination_cases, construction %in% c("manual", "default") &
                   layers == "none" & !is.na(temperature_K))
  expect_identical(nrow(rows), 12L)
  expect_identical(sum(rows$outcome == "run"), 8L)
  for (i in seq_len(nrow(rows))) {
    case <- rows[i, ]
    if (case$outcome == "run") {
      expect_combination_run(case)
    } else {
      expect_identical(case$outcome, "temperature-guard")
      err <- expect_error(build_model(combination_spec(case)), class = "end_component_conflict")
      expect_identical(err$id, c("temperature", paste0(case$feeding_request, "_response")))
    }
  }
})

test_that("all full-layer subsets reproduce their directed effects on logistic-classic runs", {
  rows <- subset(combination_cases, growth_request == "logistic" & feeding_request == "classic" &
                   construction %in% c("manual", "default"))
  groups <- split(rows, paste(rows$construction, rows$temperature_K))
  expect_length(groups, 4L)
  for (group in groups) {
    expect_equal(nrow(group), 16L)
    expect_equal(length(unique(group$layers)), 16L)
    control <- expect_combination_run(group[group$layers == "none", ])
    layered <- group[group$layers != "none", ]
    for (i in seq_len(nrow(layered))) {
      rates <- expect_combination_run(layered[i, ])
      expect_true(any(abs(rates - control) > 1e-12), info = layered$layers[i])
    }
  }
})

test_that("all rejected combinations fail during construction for the reference reason", {
  expect_identical(nrow(combination_cases), 704L)
  expect_identical(sum(combination_cases$outcome == "run"), 186L)
  rejected <- subset(combination_cases, outcome != "run")
  expect_identical(sum(rejected$outcome == "temperature-guard"), 128L)
  expect_identical(sum(rejected$outcome == "layer-conflict"), 390L)
  for (i in seq_len(nrow(rejected))) {
    case <- rejected[i, ]
    label <- paste(unlist(case[1:6], use.names = FALSE), collapse = "/")
    spec <- combination_spec(case)
    declared <- components(spec)
    err <- expect_error(build_model(spec), class = "end_component_conflict")
    expect_identical(components(spec), declared, info = label)
    if (case$outcome == "temperature-guard") {
      expect_identical(err$id, c("temperature", paste0(case$feeding_request, "_response")), info = label)
    } else {
      active <- paste0(combination_layers(case), "_layer")
      incompatible <- c(if (case$growth_request == "nutrient" || identical(case$nutrient_signal, "nodes"))
                          "nutrient_intake",
                        if (case$feeding_request %in% c("bioenergetic", "linear"))
                          paste0(case$feeding_request, "_response"))
      expect_true(length(err$id) == 2L && err$id[1L] %in% active &&
                    err$id[2L] %in% incompatible, info = label)
    }
  }
})

test_that("inferred parents and their rates reproduce all successful reference cases", {
  inferred <- subset(combination_cases, startsWith(construction, "infer"))
  runs <- subset(inferred, outcome == "run")
  policies <- c("infer", "infer-growth", "infer-feeding")
  expect_identical(as.integer(table(factor(inferred$construction, policies))), c(64L, 192L, 64L))
  expect_identical(as.integer(table(factor(runs$construction, policies))), c(34L, 38L, 34L))
  for (i in seq_len(nrow(runs))) expect_combination_run(runs[i, ])
})
