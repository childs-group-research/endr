# Each column of the layer receives the biomass of its incoming actors.
layer_exposure <- function(layer, biomass) {
  layer$intensity * as.numeric(Matrix::crossprod(layer$links, biomass))
}

# A recipient can occur more than once when applying a form to feeding links.
layer_effect <- function(layer, name, values, recipients, biomass) {
  if (!length(values)) return(values)
  exposure <- layer_exposure(layer, biomass)[recipients]
  form <- layer$functional_form
  fail <- function(k, message) {
    species <- colnames(layer$links)[recipients[k]]
    end_abort(sprintf("%s functional form for %s: %s", name, species, message),
              id = paste0(name, "_functional_form"), species = species)
  }

  if (identical(form, default_layer_functions[[name]])) {
    result <- if (name == "competition") {
      ifelse(values < 0, values, pmax(0, values * (1 - exposure)))
    } else {
      form(values, exposure)
    }
    bad <- which(!is.finite(result))
    if (length(bad)) fail(bad[1L], "the effect must be finite.")
    return(result)
  }

  # User forms receive two scalars, including for recipients with no actors.
  result <- vapply(seq_along(values), function(k) {
    value <- tryCatch(form(values[[k]], exposure[[k]]),
                      error = function(e) fail(k, conditionMessage(e)))
    if (!is.numeric(value) || length(value) != 1L || !is.null(dim(value)) || !is.finite(value)) {
      fail(k, "return one finite numeric value.")
    }
    as.double(value)
  }, numeric(1))
  names(result) <- names(values)
  result
}

refuge_attack_rates <- function(layer, attacks, resources, biomass) {
  if (is.null(layer) || layer$intensity == 0 || Matrix::nnzero(layer$links) == 0L) {
    return(attacks)
  }
  # A zero baseline stays zero across input formats. All positive attacks
  # use the form, including attacks on prey with no incoming refuge actors.
  positive <- attacks > 0
  attacks[positive] <- layer_effect(layer, "refuge", attacks[positive], resources[positive], biomass)
  attacks
}
