test_that("bundled layer additions reproduce separate recipes and preserve their base", {
  web <- food_web(list(snail = "kelp", urchin = c("kelp", "eelgrass")))
  base <- default_model(web)
  competition <- competition_layer(n_links = 2, intensity = 0.25)
  refuge <- refuge_layer(list(eelgrass = "kelp"), intensity = 0.5)
  settings <- list(competition = list(n_links = 2, intensity = 0.25),
                   refuge = list(topology = list(eelgrass = "kelp"), intensity = 0.5))
  layers <- do.call(nontrophic_layers, settings)
  expect_identical(components(layers), components(nontrophic_layers(competition, refuge)))
  expect_identical(base + nontrophic_layers(), base)

  separate <- build_model(base + competition + refuge, seed = 73)
  for (spec in list(base + layers, add_components(base, layers))) {
    model <- build_model(spec, seed = 73)
    expect_identical(components(model), components(separate))
    expect_true(has_component(model, "classic_response"))
    expect_identical(model$competition$intensity, 0.25)
    expect_identical(model$refuge$intensity, 0.5)
    for (layer in names(settings)) {
      expect_identical(layer_links(model, layer), layer_links(separate, layer))
      expect_identical(sum(components(model)$id == paste0(layer, "_layer")), 1L)
    }
    expect_identical(model$competition$links$number, 2L)
    expect_true(layer_links(model, "refuge")["eelgrass", "kelp"])
  }
  original <- build_model(base)
  expect_true(has_component(original, "bioenergetic_response"))
  expect_false(has_component(original, "nontrophic_layer"))
})

test_that("multiplex settings require exact layer names and unambiguous topology requests", {
  links <- matrix(FALSE, 2, 2)
  comp <- competition_layer(links)
  variants <- list(
    list(trophic = list(topology = links)),
    list(competition_topology = links),
    list(topology = list(competition = links)),
    list(competition = list(n_links = 2), competition = comp),
    list(competition = list(intensity = 1, intensity = 2, topology = links)),
    list(refuge = comp),
    list(refuge = list(topology = links, n_links = 0)),
    list(refuge = list(topology = links, connectance = 0)),
    list(refuge = list(topology = links, symmetric = FALSE)),
    list(refuge = list(n_links = 0, connectance = 0)),
    list(refuge = list(symmetric = TRUE)),
    list(interference = list(topology = links, functional_form = `+`))
  )
  for (inputs in variants) {
    expect_error(do.call(nontrophic_layers, inputs), class = "end_input_error")
  }
})
