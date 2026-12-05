# Input generator from the December 2026 handoff (portfolio-evidence, inputs-density.R).
# Preserve the draw order so generated inputs reproduce the study's frozen files.
study_input <- function(n, density, seed, model, variant) {
  set.seed(seed + 997L * n + if (density == "dense") 11L else 0L)
  labels <- if (n == 2L) c("alga", "grazer") else if (n == 4L)
    c("snail", "alga", "limpet", "kelp") else sprintf("sp%03d", seq_len(n))
  dims <- list(labels, labels)
  a <- matrix(FALSE, n, n, dimnames = dims)
  if (n == 2L) a[2, 1] <- TRUE
  else if (n == 4L) a[cbind(c(1, 3, 3), c(2, 2, 4))] <- TRUE
  else {
    plants <- seq_len(max(2L, floor(n / 4)))
    feeders <- setdiff(seq_len(n), plants)
    top <- tail(feeders, max(2L, floor(n / 4)))
    medium <- setdiff(feeders, top)
    allowed <- a
    allowed[feeders, plants] <- TRUE
    allowed[top, medium] <- TRUE
    # A backbone spans every node and reserves two consumers with shared prey.
    for (k in seq_along(feeders)) a[feeders[k], plants[1L + (k - 1L) %% length(plants)]] <- TRUE
    a[feeders[2L], plants[1L]] <- TRUE
    if (length(plants) > 1L) for (k in seq_len(length(plants) - 1L)) a[feeders[k], plants[k + 1L]] <- TRUE
    pool <- which(allowed & !a)
    target <- if (startsWith(density, "pct"))
      max(sum(a), min(sum(allowed), round(as.numeric(sub("^pct", "", density)) * n^2 / 100)))
    else if (density == "dense") min(sum(allowed), round(.15 * n^2))
    else min(sum(allowed), if (n <= 10) round(1.6 * n) else 3L * n)
    extra <- target - sum(a)
    if (extra > 0L) {
      chosen <- if (startsWith(density, "pct")) sample.int(length(pool))[seq_len(extra)] else sample.int(length(pool), extra)
      a[pool[chosen]] <- TRUE
    }
  }
  plants <- which(rowSums(a) == 0L)
  feeders <- which(rowSums(a) > 0L)
  edges <- which(a, arr.ind = TRUE)
  links <- function(value) Matrix::sparseMatrix(i = edges[, 1L], j = edges[, 2L], x = value,
                                                  dims = c(n, n), dimnames = dims)
  hetero <- runif(nrow(edges), .45, 1.55)
  hetero <- hetero / as.numeric(rowsum(hetero, factor(edges[,1L], levels = feeders),
                                      reorder = TRUE))[match(edges[,1L], feeders)]
  w <- links(hetero)
  eff <- links(runif(nrow(edges), .35, .85))
  initial <- if (n == 2L) c(.5, .1) else if (n == 4L) c(.12, .54, .18, .7) else {
    biomass <- runif(n, .08, .17)
    biomass[plants] <- runif(length(plants), .45, .72)
    biomass
  }
  names(initial) <- labels
  web <- species(labels) + food_web(Matrix::Matrix(a, sparse = TRUE))
  layer_edges <- list()
  if (model == "bio") {
    spec <- if (variant == "default") default_model(web) else
      default_model(web, bioenergetic_response(
        consumers_preferences = if (variant %in% c("weights", "both")) w else "homogeneous",
        hill_exponent = if (variant %in% c("hill", "both")) 1.35 else 2))
  } else if (model == "linear") {
    consumption <- setNames(runif(length(feeders), .4, 1.2), labels[feeders])
    spec <- default_model(web, linear_response(consumption_rate = consumption,
                                                consumers_preferences = w, efficiency = eff),
                          logistic_growth(producers_competition = list(
                            diagonal = 1, off_diagonal = if (variant == "dense_comp") .4 / length(plants) else 0)))
  } else if (model == "classic") {
    if (variant == "layers") {
      if (n == 4L) {
        layer_edges <- list(competition = list(kelp = "alga"), facilitation = list(limpet = "alga"),
                            interference = list(snail = "limpet"), refuge = list(kelp = "alga"))
      } else {
        am <- Matrix::Matrix(a, sparse = TRUE)
        for (layer in c("competition", "facilitation", "interference", "refuge")) {
          eligible <- Matrix::which(endr:::eligible_layer_links(am, layer), arr.ind = TRUE)
          keep <- sample.int(nrow(eligible), min(n, nrow(eligible)))
          layer_edges[[layer]] <- Matrix::sparseMatrix(i = eligible[keep, 1L], j = eligible[keep, 2L],
                                    x = TRUE, dims = c(n, n), dimnames = dims)
        }
      }
      settings <- lapply(layer_edges, function(z) list(topology = z, intensity = .15))
      web <- web + do.call(nontrophic_layers, settings)
    }
    spec <- default_model(web, classic_response(attack_rate = .8, handling_time = .3,
                                                intraspecific_interference = .05))
  } else {
    count <- as.integer(sub("p", "", variant))
    # Vary both matrix axes. Keep uptake positive and away from a stiff boundary.
    half <- matrix(runif(length(plants) * count, .12, .65), length(plants), count)
    concentration <- matrix(runif(length(plants) * count, .06, .15), length(plants), count)
    spec <- default_model(web, nutrient_intake(count, concentration = concentration,
                           half_saturation = half, supply = 4 + .2 * length(plants), turnover = .3))
  }
  nutrient <- if (model == "nutrient") seq(1, 2, length.out = count)
  list(spec = spec, initial = initial, nutrients = nutrient, links = nrow(edges), producers = length(plants),
       labels = labels, n = n, density = density, seed = seed, model = model, variant = variant)
}

study_arguments <- function(d, method, workload) {
  controls <- list(initial = d$initial, times = seq(0, 20, by = 0.25),
                   nutrients = d$nutrients, solver = solver_control(method = method),
                   extinction = extinction_control(), events = list(), show_degenerated = TRUE)
  if (workload != "ordinary") {
    controls$events <- list(state_event(7.375, function(time, state, model) {
      state$species[length(state$species)] <- 0
      state
    }))
  }
  if (workload == "crossing") {
    threshold <- rep(1e-12, d$n)
    threshold[d$first_producer] <- 1.45
    controls$initial[d$first_producer] <- 1.5
    controls$extinction <- extinction_control(threshold)
  }
  controls
}
