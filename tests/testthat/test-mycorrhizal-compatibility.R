test_that("unit roots recover ordinary nutrient growth under each feeding law", {
  web <- food_web(list(grazer = "p", q = character()))
  law <- nutrient_intake(c("N", "P"), growth_rate = 1)
  for (feed in list(bioenergetic_response(), classic_response(), linear_response(efficiency = .5))) {
    old <- build_model(default_model(web, law, feed))
    for (f in list(character(), c(f = "p"))) {
      m <- build_model(default_model(web, feed, mycorrhizal_intake(f, c("N", "P"), c(N = 1, P = 1),
                                                                  c(P = 1), growth_rate = 1)))
      y <- c(.5, 1, 1, 2, .6)
      slope <- biomass_rates(0, c(y, numeric(length(f))), m[["plan"]])
      expect_myco_rates(slope, c(biomass_rates(0, y, old[["plan"]]), numeric(length(f))))
      for (method in c("lsodar", "radau")) {
        run <- function(model, fungi) {
          simulate_model(model, y[1:3], 0:2, nutrients = y[4:5], fungi = fungi,
                         solver = solver_control(method = method, rtol = 1e-10), show_degenerated = FALSE)
        }
        a <- run(old, NULL)
        b <- run(m, numeric(length(f)))
        expect_myco_states(b$biomass, a$biomass)
        expect_myco_states(b$nutrients, a$nutrients)
        expect_true(all(b$fungi == 0))
      }
    }
  }
})

test_that("structural nutrient links expose direct root access", {
  web <- food_web(list(grazer = "clover", ryegrass = character()))
  m <- build_model(default_model(web, myco_law()))
  direct <- as.matrix(adjacency_matrix(m, target = "nutrients"))
  expect_equal(direct["grazer", ], stats::setNames(rep(FALSE, 3), names(myco_stocks)))
  expect_equal(direct[c("clover", "ryegrass"), ], as.matrix(m$mycorrhiza$root_access) > 0)
  expect_identical(m$species$names, c("grazer", "clover", "ryegrass"))
  expect_identical(m$producers$indices, 2:3)
})
