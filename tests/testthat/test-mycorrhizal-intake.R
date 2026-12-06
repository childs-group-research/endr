test_that("growth composes, delegates and replays its mappings", {
  web <- myco_web()
  parent <- myco_law()
  base <- build_model(default_model(web, parent))
  roots <- root_access(myco_roots)
  soil <- nutrient_stocks(myco_stocks)
  partners <- fungal_hosts(myco_hosts)
  fungi <- fungal_access(myco_fungi)
  given <- mycorrhizal_intake(partners, root_access = roots, fungal_access = fungi)
  others <- list(build_model(default_model(web) + given + soil),
                 build_model(default_model(web) |> nutrient_stocks(myco_stocks) |>
                               mycorrhizal_intake(partners, root_access = roots, fungal_access = fungi)),
                 build_model(default_model(web, partners, roots, fungi, soil)),
                 build_model(model_recipe(base)), build_model(model_spec(web, parent, body_mass(1),
                                                                       metabolic_class("all_invertebrates"))))
  for (m in others) {
    expect_true(has_component(m, "mycorrhizal_intake"))
    expect_identical(m$mycorrhiza, base$mycorrhiza)
  }
  expect_true(any(components(base)$path == "roots[2].hosts"))
  expect_identical(blueprint_children(parent)$component[1:2], c("fungal_hosts", "nutrient_stocks"))
  expect_true(has_component(build_model(default_model(web, nutrient_nodes(1))), "nutrient_intake"))
  expect_error(build_model(default_model(web, given)), class = "end_missing_component")
  expect_error(build_model(default_model(web, parent, fungal_hosts(c(f = "clover")))), class = "end_component_conflict")
  expect_error(build_model(default_model(web, parent, logistic_growth())), class = "end_component_conflict")
  expect_error(build_model(default_model(web, parent, competition_layer(n_links = 0))), class = "end_component_conflict")
  expect_false(has_component(build_model(default_model(web, partners, soil, roots, fungi,
                                                       without = "producer_growth")), "producer_growth"))
  warm <- build_model(default_model(web, temperature(280), partners, soil, roots, fungi))
  expect_true("binzer2016" %in% subset(components(warm), id == "growth_rate")$variant)
  expect_true("miele2019" %in% subset(components(build_model(default_model(web, temperature(280), parent))),
                                     id == "growth_rate")$variant)
})

test_that("stock, class, producer and fungus parameters align to their own axes", {
  build <- function(...) build_model(default_model(myco_web(), myco_law(...)))
  req <- matrix(c(TRUE, FALSE, TRUE, TRUE), 2, dimnames = list(c("clover", "ryegrass"), c("N", "P")))
  m <- build(required = required_nutrients(req[2:1, 2:1]), turnover = c(bound_P = 0, labile_P = .2, nitrate = .3),
             host_supply = c(ryegrass = 2, clover = 1), fungal_growth = c(f2 = 3, f1 = 4))
  expect_identical(m$mycorrhiza$required, req)
  expect_equal(m$nutrients$concentration, req * .5)
  expect_identical(m$nutrients$turnover, c(nitrate = .3, labile_P = .2, bound_P = 0))
  expect_identical(m$mycorrhiza$host_supply, c(clover = 1, ryegrass = 2))
  expect_identical(m$mycorrhiza$fungal_growth, c(f1 = 4, f2 = 3))
  expect_identical(m$mycorrhiza$fungal_yield, c(f1 = .4, f2 = .4))
  expect_identical(m$mycorrhiza$fungal_loss, c(f1 = 1, f2 = 1))
  expect_equal(m$nutrients$half_saturation, req * 0 + .15)
  expect_identical(m$nutrients$supply, c(nitrate = 4, labile_P = 4, bound_P = 4))
  expect_error(build(required = FALSE), class = "end_input_error")
  expect_error(build(required = req, concentration = matrix(1, 2, 2)), class = "end_input_error")
  expect_error(build(half_saturation = 0), class = "end_input_error")
  expect_error(build(fungal_yield = 0), class = "end_input_error")
  expect_error(build(fungal_yield = 1.1), class = "end_input_error")
  expect_error(build(supply = c(N = 4, P = 4)), class = "end_input_error")
  expect_error(build(concentration = matrix(1, 2, 3)), class = "end_input_error")
  expect_error(build(concentration = data.frame(producer = "clover", nutrient = "N", value = .5)),
               class = "end_input_error")
  spec <- default_model(myco_web(), myco_law())
  expect_identical(build_model(spec + nutrient_nodes(rev(names(myco_stocks))))$nutrients$names, names(myco_stocks))
  expect_error(build_model(spec + nutrient_nodes(2)), class = "end_component_conflict")
})
