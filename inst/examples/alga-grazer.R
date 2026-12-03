## ---- web
library(endr)

labels <- c("alga", "grazer")
feeding <- data.frame(consumer = "grazer", resource = "alga")

## ---- dynamics
growth <- logistic_growth(growth_rate = 1, carrying_capacity = 1)
intake <- bioenergetic_response(
  maximum_consumption = 4, half_saturation_density = 0.5,
  hill_exponent = 1, efficiency = 0.5, consumers_preferences = 1,
  intraspecific_interference = 0
)
metabolic_rates <- c(alga = 0, grazer = 0.2)

## ---- addition
added <- model_spec() + species(labels) + food_web(feeding) +
  growth + intake + metabolism(metabolic_rates) + mortality(0)
model <- build_model(added)
as.matrix(food_web_matrix(model))

## ---- pipe
piped <- model_spec() |>
  species(labels) |>
  food_web(feeding) |>
  add_components(growth, intake) |>
  metabolism(metabolic_rates) |>
  mortality(0)
piped_model <- build_model(piped)

## ---- simulation
initial <- c(alga = 0.5, grazer = 0.1)
times <- seq(0, 80, by = 0.25)
control <- solver_control(method = "lsodar", rtol = 1e-8, atol = 1e-10)
run <- simulate_model(model, initial, times, solver = control, extinction = NULL)

## ---- observations
biomass <- biomass_matrix(run)
last <- biomass[nrow(biomass), ]
round(last, 6)

## ---- figure
plot(run, col = c("#007F67", "#913C26"), lty = c(1, 2), lwd = 2)
