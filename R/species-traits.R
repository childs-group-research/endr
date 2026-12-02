#' Set body mass and metabolic class
#'
#' Supply body masses directly, or specify the mass ratio between adjacent
#' trophic levels. For a ratio `z`, a species at trophic level `T` has mass
#' `z^(T - 1)`. The ratio and all body masses must be finite and nonnegative.
#'
#' Species with no resources in the food web have class `"producer"`. Each
#' consumer has class `"invertebrate"` or `"ectotherm"`. Class maps align to
#' the model's species names before the food web is checked.
#'
#' @param ... For `body_mass()`, supply exactly one of `x` and `z`. Raw
#'   masses in `x` may be one unnamed value for all species, a full vector in
#'   species order, or a complete named vector in any order. A scalar mass
#'   needs a species index, and a trophic ratio needs a food web.
#'   For `metabolic_class()`, supply a character vector `x` with one class
#'   per species, optionally named. Use `"all_invertebrates"` or
#'   `"all_ectotherms"` to set the class of every consumer from the food web.
#'   Both constructors accept a model specification as the first unnamed
#'   argument in a pipe.
#' @return A component blueprint, or the updated specification in a pipe.
#' @examples
#' web <- food_web(list(fish = "grazer", grazer = "alga"))
#' m <- model_spec(web) |>
#'   body_mass(z = 10) |>
#'   metabolic_class(c(alga = "producer", grazer = "invertebrate", fish = "ectotherm")) |>
#'   build_model()
#' m$body_mass
#' m$metabolic_class
#' @export
body_mass <- function(...) {
  component_call(body_mass_recipe, list(...))
}

body_mass_recipe <- function(x = NULL, z = NULL) {
  if (is.null(x) == is.null(z)) {
    end_abort("Supply exactly one of raw body masses in x and a trophic ratio in z.",
              id = "body_mass")
  }
  if (!is.null(x)) return(rate_recipe("body_mass", x))
  ratio <- rate_recipe("body_mass", z, scalar = TRUE)$value
  new_blueprint("body_mass", "z", ratio)
}

#' @rdname body_mass
#' @export
metabolic_class <- function(...) {
  component_call(metabolic_class_recipe, list(...))
}

metabolic_class_recipe <- function(x) {
  id <- "metabolic_class"
  keys <- names(x)
  classes <- species_labels(x, "Metabolic classes", id)
  if (is.null(keys) && length(classes) == 1L &&
      classes %in% c("all_invertebrates", "all_ectotherms")) {
    return(new_blueprint(id, classes, classes))
  }
  invalid <- setdiff(classes, c("producer", "invertebrate", "ectotherm"))
  if (length(invalid)) {
    end_abort(sprintf("Unknown metabolic class: %s. Use producer, invertebrate or ectotherm.",
                      paste(invalid, collapse = ", ")), id = id)
  }
  if (is.null(keys)) return(new_blueprint(id, "vector", classes))
  if (anyNA(keys) || any(!nzchar(keys)) || anyDuplicated(keys)) {
    end_abort("Supply unique, nonempty species labels for metabolic_class.", id = id)
  }
  new_blueprint(id, "map", stats::setNames(classes, keys))
}

realise_species_trait <- function(bp, labels, adjacency, levels, path) {
  id <- bp$id
  if (id == "body_mass" && bp$variant != "z") {
    if (is.null(labels)) {
      end_abort("Raw body masses require species.", "end_missing_component",
                id = id, path = path, missing = "species")
    }
    return(realise_node_values(bp, labels, rep(TRUE, length(labels)), path, complete = TRUE))
  }
  if (is.null(adjacency)) {
    end_abort(sprintf("%s requires a food web.", id), "end_missing_component",
              id = id, path = path, missing = "food_web")
  }
  if (id == "body_mass") {
    mass <- bp$value ^ (levels - 1)
    invalid <- labels[!is.finite(mass)]
    if (length(invalid)) {
      end_abort(sprintf("The trophic ratio gives non-finite body mass for %s.",
                        paste(invalid, collapse = ", ")), id = id, path = path, species = invalid)
    }
    return(stats::setNames(mass, labels))
  }

  producers <- Matrix::rowSums(adjacency) == 0
  if (bp$variant %in% c("all_invertebrates", "all_ectotherms")) {
    consumer <- if (bp$variant == "all_invertebrates") "invertebrate" else "ectotherm"
    classes <- rep(consumer, length(labels))
    classes[producers] <- "producer"
  } else {
    classes <- bp$value
    if (bp$variant == "map") {
      keys <- names(classes)
      if (!setequal(keys, labels)) {
        absent <- setdiff(labels, keys)
        unknown <- setdiff(keys, labels)
        details <- c(if (length(absent)) paste("missing", paste(absent, collapse = ", ")),
                     if (length(unknown)) paste("unknown", paste(unknown, collapse = ", ")))
        end_abort(sprintf("Metabolic classes must cover every species (%s).",
                          paste(details, collapse = ", ")),
                  id = id, path = path, species = c(absent, unknown))
      }
      classes <- classes[labels]
    } else if (length(classes) != length(labels)) {
      end_abort(sprintf("Expected %d metabolic classes in species order, received %d.",
                        length(labels), length(classes)), id = id, path = path)
    }
    invalid <- which((classes == "producer") != producers)
    if (length(invalid)) {
      i <- invalid[[1L]]
      role <- if (producers[[i]]) "producer" else "consumer"
      end_abort(sprintf("Species '%s' is a %s and cannot have metabolic class '%s'.",
                        labels[[i]], role, classes[[i]]), id = id, path = path, species = labels[invalid])
    }
  }
  stats::setNames(classes, labels)
}
