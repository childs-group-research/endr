test_that("observation and event axes keep species, stocks and fungi distinct", {
  spec <- default_model(myco_web(), myco_law())
  hosts <- data.frame(fungus = names(myco_hosts), host = unname(myco_hosts))
  soil <- data.frame(stock = names(myco_stocks), nutrient = unname(myco_stocks))
  roots <- expand.grid(producer = c("clover", "ryegrass"), stock = names(myco_roots))
  roots$value <- 1
  fungi <- data.frame(fungus = c("f2", "f1", "f2"), stock = c("labile_P", "bound_P", "bound_P"),
                      value = c(.2, .8, .4))
  tab <- build_model(default_model(myco_web(), mycorrhizal_intake(hosts, soil, roots, fungi)))
  run <- function(m, f, method = "lsodar") {
    simulate_model(m, 1, 0:2, nutrients = c(bound_P = 1, nitrate = 4, labile_P = 1), fungi = f,
                   solver = solver_control(method = method))
  }
  for (method in c("lsodar", "radau")) {
    a <- run(spec, c(.4, .5), method)
    b <- run(tab, c(f2 = .5, f1 = .4), method)
    expect_myco_states(as.data.frame(a)$value, as.data.frame(b)$value)
    expect_identical(state_index(a)$name, c("clover", "ryegrass", names(myco_stocks), names(myco_hosts)))
    expect_identical(as.data.frame(a)$compartment, rep(state_index(a)$compartment, 3L))
    expect_identical(fungal_matrix(a, "f2")[1, 1], c(f2 = .5))
    expect_identical(nutrient_matrix(a, 2L)[1, 1], c(labile_P = 1))
    expect_equal(richness(a), richness(biomass_matrix(a)))
  }
  for (bad in list(NULL, c(f1 = .3), -1, Inf, c(f1 = 1, typo = 0))) {
    expect_error(run(tab, bad), class = "end_input_error")
  }
  old <- simulate_model(default_model(myco_web()), 1, 0:1)
  old$fungi <- NULL
  expect_identical(dim(fungal_matrix(old)), c(2L, 0L))
})

test_that("inoculation, host loss, environmental renewal and steady state respect compartments", {
  spec <- default_model(food_web(list(p = character())),
    mycorrhizal_intake(c(f = "p"), "P", list(), c(P = 1), growth_rate = 1,
                       host_supply = 0, fungal_loss = 1, turnover = 0), metabolism(0))
  inoculate <- state_event(1, function(t, s, m) { s$fungi["f"] <- 1; s$nutrients["P"] <- 2; s })
  remove <- state_event(2, function(t, s, m) { s$species["p"] <- .01; s })
  after <- state_event(2, function(t, s, m) { stopifnot(s$species["p"] == 0); s })
  for (method in c("lsodar", "radau")) {
    a <- simulate_model(spec, 1, 0:3, nutrients = 1, fungi = 0, events = list(inoculate, remove, after),
                        solver = solver_control(method = method), extinction = extinction_control(.1),
                        steady_state = steady_state_control(consecutive = 1), show_degenerated = FALSE)
    expect_equal(a$fungi[1:2, 1], c(0, 1))
    expect_equal(a$nutrients[1:2, 1], c(1, 2))
    expect_myco_states(a$fungi[4, 1], a$fungi[3, 1] * exp(-1))
    expect_identical(a$status, "completed")
    expect_equal(a$biomass[, 1], c(1, 1, 0, 0))
  }
  spec <- default_model(myco_web(), mycorrhizal_intake(character(), "P", list(), list(), growth_rate = 0))
  event <- state_event(1, function(t, s, m) { stopifnot(identical(names(s), c("species", "nutrients"))); s })
  a <- simulate_model(spec, 1, 0:3, nutrients = 0, steady_state = steady_state_control(consecutive = 1),
                      events = list(event))
  expect_identical(a$status, "completed")
  expect_identical(dim(fungal_matrix(a)), c(4L, 0L))
})
