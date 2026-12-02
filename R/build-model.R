#' Build an ecological model
#'
#' Build the species index and trophic adjacency from the whole specification.
#' An explicit [species()] declaration fixes the order on both matrix axes.
#' Otherwise [food_web()] supplies the species in first-encounter order.
#' A specification may also be empty or contain only species.
#'
#' @param spec A specification from [model_spec()] or [default_model()].
#' @param seed An optional integer seed. Building a named web is deterministic
#'   and leaves the R random-number stream unchanged.
#' @return An `end_model`. Inspect the ordered labels with `model$species$names`
#'   and the labelled sparse logical adjacency with `model$trophic$matrix`.
#' @seealso [has_component()], [check_model()]
#' @export
build_model <- function(spec, seed = NULL) {
  if (missing(spec) || !inherits(spec, "end_spec")) {
    end_abort("Supply a model specification from model_spec().")
  }
  if (!is.null(seed) &&
      !(is.numeric(seed) && is.null(dim(seed)) && length(seed) == 1L &&
        is.finite(seed) && abs(seed) <= .Machine$integer.max && seed == trunc(seed))) {
    end_abort("Supply a single integer seed or NULL.")
  }

  roots <- spec$roots
  ids <- vapply(roots, `[[`, character(1), "id")
  positions <- split(seq_along(roots), ids)
  paths <- lapply(positions, function(i) sprintf("roots[%d]", i))
  declarations <- lapply(positions, resolve_root, roots = roots)
  properties <- list()
  labels <- declarations$species$value
  web <- declarations$food_web
  if (!is.null(web)) {
    if (is.null(labels)) {
      labels <- infer_web_species(web$value, paths$food_web[1L])
      paths$species <- paste0(paths$food_web, ".species")
    }
    adjacency <- realise_food_web(web$value, labels, paths$food_web[1L])
    properties$trophic <- structure(list(matrix = adjacency), class = "end_property_group")
  }
  if (!is.null(labels)) {
    properties$species <- structure(list(names = labels), class = "end_property_group")
  }
  parameters <- list()
  if (spec$policy == "default") {
    if (is.null(web)) {
      end_abort("A default model needs a food web.", "end_missing_component",
                missing = "food_web", property = "default_model")
    }
    parameters <- bare_web_defaults(adjacency)
    properties$trophic$levels <- parameters$trophic_levels
    parameters$trophic_levels <- NULL
    properties <- ecology_properties(properties, parameters)
    paths <- c(paths, bare_default_paths())
  }
  structure(list(recipe = spec, providers = paths, properties = properties,
                 parameters = parameters),
            class = "end_model")
}

# Keep the first declaration's observation order for species inference.
# Two edge tables can describe the same web in different row orders.
resolve_root <- function(positions, roots) {
  first <- roots[[positions[1L]]]
  if (length(positions) == 1L) return(first)
  key <- function(blueprint) {
    value <- blueprint$value
    if (blueprint$id == "food_web" && blueprint$variant == "edges") {
      rows <- order(value$consumer, value$resource, method = "radix")
      value <- value[rows, , drop = FALSE]
      row.names(value) <- NULL
    }
    list(variant = blueprint$variant, value = value)
  }
  expected <- key(first)
  for (i in positions[-1L]) {
    if (!identical(expected, key(roots[[i]]))) {
      paths <- sprintf("roots[%d]", c(positions[1L], i))
      end_abort(sprintf("Conflicting %s declarations at %s and %s.",
                        first$id, paths[1L], paths[2L]),
                "end_component_conflict", id = rep(first$id, 2L), path = paths)
    }
  }
  first
}

#' Check for a component
#'
#' A specification reports its declarations. A built model also reports
#' species inferred from a food web.
#'
#' @param x A model specification, blueprint, bundle or built model.
#' @param id One exact component ID, such as `"species"` or `"food_web"`.
#' @return One logical value.
#' @export
has_component <- function(x, id) {
  if (missing(id) || !is.character(id) || length(id) != 1L ||
      !is.null(dim(id)) || is.na(id) || !nzchar(id)) {
    end_abort("Supply one component ID as a nonempty string.")
  }
  if (!id %in% c("species", simulation_requirements, names(bare_default_paths()))) {
    end_abort(sprintf("Unknown component ID '%s'.", id), id = id)
  }
  if (missing(x)) end_abort("Supply a specification, component recipe, bundle or model.")
  if (inherits(x, "end_model")) return(id %in% component_families(names(x[["providers"]])))
  roots <- if (inherits(x, "end_spec")) x$roots else component_roots(x)
  id %in% component_families(vapply(roots, `[[`, character(1), "id"))
}

simulation_requirements <- c("food_web", "producer_growth", "functional_response",
                             "metabolism", "mortality")

#' Check model structure or simulation readiness
#'
#' @param model A model returned by [build_model()].
#' @param for_simulation A single logical. Use `FALSE` to check the built
#'   structure. The default also requires a nonempty food web, producer growth,
#'   a functional response, metabolism and mortality.
#' @return The model, invisibly, on success. Missing simulation providers
#'   raise an `end_incomplete_model` condition with their IDs in `missing`.
#' @export
check_model <- function(model, for_simulation = TRUE) {
  if (missing(model) || !inherits(model, "end_model")) {
    end_abort("Supply a built model from build_model().")
  }
  if (!is.logical(for_simulation) || length(for_simulation) != 1L ||
      !is.null(dim(for_simulation)) || is.na(for_simulation)) {
    end_abort("for_simulation must be TRUE or FALSE.")
  }
  # build_model() validates the structure before publishing the model.
  if (for_simulation) {
    present <- component_families(names(model[["providers"]]))
    if ("food_web" %in% present && !length(model$species$names)) {
      end_abort("Simulation requires a food web with at least one species.", id = "food_web")
    }
    missing_ids <- setdiff(simulation_requirements, present)
    if (length(missing_ids)) {
      end_abort(paste("Missing simulation components:", paste(missing_ids, collapse = ", ")),
                "end_incomplete_model", missing = missing_ids)
    }
  }
  invisible(model)
}

#' @export
`$.end_model` <- function(x, name) {
  properties <- x[["properties"]]
  if (name %in% names(properties)) return(properties[[name]])
  providers <- c(species = "species", trophic = "food_web")
  if (name %in% names(providers)) {
    id <- providers[[name]]
    end_abort(sprintf("Model property '%s' requires component '%s'.", name, id),
              "end_missing_component", missing = id, property = name)
  }
  end_abort(sprintf("Unknown model property '%s'.", name))
}

#' @export
`$.end_property_group` <- function(x, name) {
  if (!name %in% names(x)) end_abort(sprintf("Unknown property '%s'.", name))
  x[[name]]
}

#' @export
`$<-.end_model` <- function(x, name, value) {
  end_abort("Model properties are read-only. Change the specification and rebuild.")
}

end_abort <- function(message, class = "end_input_error", ..., call = NULL) {
  stop(errorCondition(message, ..., class = c(class, "end_error"), call = call))
}
