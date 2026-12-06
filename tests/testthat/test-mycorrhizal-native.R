test_that("native plans keep host and class indices and one access layout", {
  web <- food_web(list(grazer = "clover", ryegrass = character()))
  m <- build_model(default_model(web, myco_law(), linear_response(efficiency = 1)))
  p <- m[["plan"]]
  y <- c(.25, 1, 1, 1, .5, 2, .2, .6)
  for (layout in c("routes", "profiles", "sparse", "dense")) {
    ptr <- make_native_plan(p, access_layout = layout)
    detail <- .Call(C_endr_plan_layout, ptr)
    expect_identical(detail$access, layout)
    expect_identical(detail$producer, 1:2)
    expect_identical(detail$host, c(0L, 0L))
    expect_identical(detail$stock_class, c(0L, 1L, 1L))
    expect_false(detail$signed)
    expect_true(detail$access_bytes > 0 && detail$scratch_bytes > 0)
    expect_myco_rates(native_rates(p, y, pointer = ptr), biomass_rates(0, y, p))
  }
  fallback <- make_native_plan(p, dense_byte_limit = 1, access_layout = "dense")
  expect_true(.Call(C_endr_plan_info, fallback)$access_fallback)
  expect_identical(.Call(C_endr_plan_layout, fallback)$access, "sparse")
  expect_myco_rates(native_rates(p, y, pointer = fallback), biomass_rates(0, y, p))
  expect_error(native_rates(p, y[-1], pointer = fallback), "state")
})

test_that("profile compression shares exactly equal rows and preserves fungal identities", {
  labels <- paste0("f", 1:80)
  hosts <- stats::setNames(rep("p", 80), labels)
  access <- stats::setNames(rep(list(c(N = 1)), 80), labels)
  access[[3]] <- c(N = 1 + .Machine$double.eps)
  access[[4]] <- numeric()
  spec <- default_model(food_web(list(p = character())), mycorrhizal_intake(hosts, "N", c(N = 1), access))
  inspect <- function(s, layout) {
    p <- build_model(s)[["plan"]]
    .Call(C_endr_plan_layout, make_native_plan(p, access_layout = layout))
  }
  a <- inspect(spec, "auto")
  expect_identical(a$access, "profiles")
  expect_equal(length(unique(a$profile)), 3L)
  expect_length(a$host, 80)
  expect_false(a$selective)
  expect_lt(a$access_bytes, inspect(spec, "routes")$access_bytes)
  b <- inspect(spec + host_selectivity(.5, .01), "auto")
  expect_equal(b$scratch_bytes - a$scratch_bytes, 8 * 81 * 2)
  expect_identical(a$profile, b$profile)
})

test_that("all four native layouts reproduce hand fluxes and demand-bearing rewards", {
  law <- mycorrhizal_intake(c(f = "p"), c(labile = "P", bound = "P"), c(labile = 1), c(bound = 1),
                            growth_rate = 1, concentration = .6, half_saturation = 1, host_supply = .1,
                            fungal_growth = 1, fungal_loss = .2, fungal_yield = .5, turnover = 0)
  p <- build_model(default_model(food_web(list(p = character())), law, mortality(.05), metabolism(0)))[["plan"]]
  beta <- 4 * log(2)
  selections <- list(selective_case(), selective_case(beta/(1+beta)), selective_case(1, .25),
                     selective_case(1, 1/16, c(P = 1), c(1, 2)),
                     selective_case(1, .75, list(a = c(P = 1e20))), selective_case(1, rates = c(0, 1)))
  payments <- list(c(.5, .5), c(2/3, 1/3), c(1, 0), c(1/3, 2/3), c(0, 0), c(0, 0))
  for (layout in c("routes", "profiles", "sparse", "dense")) {
    ptr <- make_native_plan(p, access_layout = layout)
    expect_myco_rates(native_rates(p, c(1, 1, 2, .5), pointer = ptr), c(31/60, -.2, -.2, -.05))
    for (y in list(c(0, 1, 2, .5), c(1, 0, 0, .5), c(1, 0, 2, 0), c(1, -1e-14, 2, .5))) {
      expect_myco_rates(native_rates(p, y, pointer = ptr), biomass_rates(0, y, p))
    }
    for (j in seq_along(selections)) {
      plan <- selections[[j]][["plan"]]
      values <- native_rates(plan, rep(1, 4), pointer = make_native_plan(plan, access_layout = layout))
      expect_myco_rates(tail(values, 2) + 1, payments[[j]])
      expect_myco_rates(values, biomass_rates(0, rep(1, 4), plan))
    }
  }
})

test_that("food-web masks and heterogeneous consumer diets leave gross nutrient accounting intact", {
  labels <- c("grazer", "p", "predator", "q")
  web <- food_web(list(grazer = c("p", "q"), predator = c("grazer", "p")))
  links <- data.frame(consumer = c("grazer", "grazer", "predator", "predator"),
                      resource = c("p", "q", "grazer", "p"), value = c(.2, .8, .4, .6))
  eff <- links
  eff$value <- c(.5, .4, .7, .2)
  for (feed in list(bioenergetic_response(efficiency = eff, consumers_preferences = links),
                    classic_response(efficiency = eff, consumers_preferences = links),
                    linear_response(efficiency = eff, consumers_preferences = links))) {
    hosts <- c(f1 = "q", f2 = "p")
    law <- mycorrhizal_intake(hosts, c("P", "N"), c(P = 1, N = 1), c(P = 2),
                             selectivity = host_selectivity(c(.3, 1), c(.1, .01)))
    p <- build_model(default_model(species(labels), web, law, feed))[["plan"]]
    y <- c(.2, 1, .1, .7, .3, .25, 0, .2)
    for (kernel in if (feed$id == "bioenergetic_response") c("grouped", "sparse") else "sparse") {
      for (layout in c("routes", "profiles", "dense", "sparse")) {
        ptr <- make_native_plan(p, kernel, access_layout = layout)
        for (live in list(rep(TRUE, 4), c(FALSE, TRUE, TRUE, FALSE))) {
          expect_myco_rates(native_rates(p, y, live, ptr), biomass_rates(0, y, p, live))
        }
      }
    }
  }
  fungi <- stats::setNames(rep("p", 80), paste0("f", 1:80))
  law <- mycorrhizal_intake(fungi, "P", c(P = 1), c(P = 2), selectivity = host_selectivity(.75, .01))
  p <- build_model(default_model(food_web(list(p = character())), law))[["plan"]]
  y <- c(1, 2, seq(.1, 1, length.out = 80))
  expect_myco_rates(native_rates(p, y, pointer = make_native_plan(p)), biomass_rates(0, y, p))
})
