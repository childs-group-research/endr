web_scalar <- function(value, field, whole = FALSE, minimum = 0) {
  if (!is.numeric(value) || is.object(value) || !is.null(dim(value)) ||
      length(value) != 1L || !is.finite(value) || value < minimum) {
    end_abort(sprintf("%s must be one finite number at least %s.", field, minimum), id = "food_web")
  }
  if (!whole) return(as.double(value))
  if (value != trunc(value) || value > .Machine$integer.max) {
    end_abort(sprintf("%s must be a whole number in the R integer range.", field), id = "food_web")
  }
  as.integer(value)
}

web_flag <- function(value, field) {
  if (!is.logical(value) || !is.null(dim(value)) || length(value) != 1L || is.na(value)) {
    end_abort(sprintf("%s must be TRUE or FALSE.", field), id = "food_web")
  }
  as.logical(value)
}

# Both the constrained constructor and the exported one-draw generators
# parameterise their sampling distributions by target connectance.
random_web_target <- function(model, n_species, connectance, n_links) {
  n_species <- web_scalar(n_species, "n_species", whole = TRUE, minimum = 1L)
  if (is.null(connectance) == is.null(n_links)) {
    end_abort("Supply exactly one target, connectance or n_links.", id = "food_web")
  }
  if (!is.null(n_links)) {
    n_links <- web_scalar(n_links, "n_links", whole = TRUE, minimum = if (model == "niche") 1L else 0L)
    connectance <- n_links / n_species^2
  } else {
    connectance <- web_scalar(connectance, "connectance")
  }
  if (model == "niche" && connectance == 0) {
    end_abort("Zero niche connectance awaits the random-web-bounds decision.", id = "food_web")
  }
  if (model == "niche" && connectance >= 0.5) {
    end_abort("Niche connectance must be less than 0.5.", id = "food_web")
  }
  if (model == "cascade" && connectance > (n_species - 1) / (2 * n_species)) {
    end_abort("Cascade connectance must be at most (n_species - 1) / (2 * n_species).", id = "food_web")
  }
  list(n_species = n_species, connectance = connectance, n_links = n_links)
}

random_web_recipe <- function(model, n_species, connectance, n_links,
                              tol_connectance, tol_links, reject_cycles,
                              reject_if_disconnected, max_iterations) {
  if (model == "cascade" && !is.null(n_links)) {
    end_abort("The constrained cascade model requires a connectance target.", id = "food_web")
  }
  target <- random_web_target(model, n_species, connectance, n_links)
  n <- target$n_species
  reject_cycles <- web_flag(reject_cycles, "reject_cycles")
  reject_if_disconnected <- web_flag(reject_if_disconnected, "reject_if_disconnected")
  max_iterations <- web_scalar(max_iterations, "max_iterations", whole = TRUE, minimum = 1L)

  if (target$connectance == 0) {
    end_abort("Zero connectance for a constrained web awaits the random-web-bounds decision.",
              id = "food_web")
  }
  if (target$connectance < (n - 1) / n^2) {
    if (reject_if_disconnected) {
      end_abort(sprintf("A connected web of %d species needs a target of at least %d links.",
                        n, n - 1L), id = "food_web")
    }
    end_abort("Disconnected targets below n_species - 1 links await the random-web-bounds decision.",
              id = "food_web")
  }
  if (is.null(n_links)) {
    if (!is.null(tol_links)) {
      end_abort("Use tol_connectance with a connectance target.", id = "food_web")
    }
    connectance <- target$connectance
    if (is.null(tol_connectance)) tol_connectance <- 0.1 * connectance
    tol_connectance <- web_scalar(tol_connectance, "tol_connectance")
  } else {
    if (!is.null(tol_connectance)) {
      end_abort("Use tol_links with an n_links target.", id = "food_web")
    }
    n_links <- target$n_links
    if (is.null(tol_links)) tol_links <- round(0.1 * n_links)
    tol_links <- web_scalar(tol_links, "tol_links", whole = TRUE)
  }
  new_blueprint("food_web", model, list(
    n_species = n, connectance = connectance, n_links = n_links,
    tol_connectance = tol_connectance, tol_links = tol_links,
    reject_cycles = reject_cycles, reject_if_disconnected = reject_if_disconnected,
    max_iterations = max_iterations
  ))
}
