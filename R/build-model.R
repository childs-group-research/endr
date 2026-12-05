#' Build an ecological model
#'
#' Build the species index and trophic adjacency from the whole specification.
#' An explicit [species()] declaration fixes the order on both matrix axes.
#' Otherwise matrix input supplies the row order and edge input uses
#' first-encounter order or one-based integer positions.
#' A specification may also be empty or contain only species.
#' Random draws use the food web first, followed by competition, facilitation,
#' interference and refuge, regardless of declaration order.
#'
#' @param spec A specification from [model_spec()] or [default_model()].
#' @param seed An optional integer seed for sampling a random topology.
#'   A seeded build restores the caller's random-number stream on return,
#'   including after a failed draw. An unseeded draw advances that stream.
#' @param backend The default derivative backend. Choose `"auto"` for automatic
#'   selection or request an eligible `"grouped"`, `"sparse"` or `"dense"`
#'   kernel. See [backend_info()] for the selection rules.
#' @return An `end_model`. Inspect the ordered labels with `model$species$names`
#'   and the labelled sparse logical adjacency with `model$trophic$matrix`.
#' @seealso [has_component()], [check_model()]
#' @export
build_model <- function(spec, seed = NULL, backend = "auto") {
  if (missing(spec) || !inherits(spec, "end_spec")) {
    end_abort("Supply a model specification from model_spec().")
  }
  if (!is.null(seed) &&
      !(is.numeric(seed) && is.null(dim(seed)) && length(seed) == 1L &&
        is.finite(seed) && abs(seed) <= .Machine$integer.max && seed == trunc(seed))) {
    end_abort("Supply a single integer seed or NULL.")
  }

  records <- collect_recipes(spec$roots)
  random_entries <- Filter(function(entry) {
    bp <- entry$blueprint
    is_random_web(bp) || is_random_layer_topology(bp)
  }, records$entries)
  sampled_web <- NULL
  if (length(random_entries)) {
    # Include every declaration of each sampled component, even an explicit
    # matrix that conflicts with a random request for the same topology.
    ids <- unique(vapply(random_entries, function(entry) entry$blueprint$id, character(1)))
    validate_declarations(Filter(function(entry) entry$blueprint$id %in% ids, records$entries), NULL)
    if (!is.null(seed)) withr::local_seed(as.integer(seed))
    if ("food_web" %in% ids) {
      draw <- sample_random_web(records$recipes$food_web, records$paths$food_web[1L])
      sampled_web <- food_web_recipe(draw)
    }
  }
  layout <- resolve_structure(records, sampled_web, spec$without)
  if (spec$policy == "default" && is.null(layout$web)) {
    end_abort("A default model needs a food web.", "end_missing_component", missing = "food_web")
  }
  resolved <- resolve_ecology(spec, layout$properties, layout$records)
  model <- structure(list(recipe = spec, sampled_food_web = !is.null(sampled_web),
                 providers = resolved$paths, records = resolved$records,
                 properties = resolved$properties, parameters = resolved$parameters,
                 nutrient_links = resolved$nutrient_links, layers = resolved$layers,
                 plan = resolved$plan), class = "end_model")
  model <- prepare_model_backend(model, check_backend_request(backend))
  notice <- model[["plan"]]$cache$notice
  if (!is.null(notice)) message(notice)
  model
}

is_random_web <- function(bp) {
  bp$id == "food_web" && bp$variant %in% c("niche", "cascade")
}

is_random_layer_topology <- function(bp) {
  bp$variant %in% c("n_links", "connectance") && bp$id %in% paste0(layer_names, "_topology")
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
  component_catalog(id)
  if (missing(x)) end_abort("Supply a specification, component recipe, bundle or model.")
  if (inherits(x, "end_model")) return(id %in% component_families(names(x[["providers"]])))
  roots <- if (inherits(x, "end_spec")) x$roots else component_roots(x)
  id %in% component_families(names(collect_recipes(roots)$recipes))
}

simulation_requirements <- function(present) {
  c("food_web", "producer_growth", "functional_response", "metabolism", "mortality",
    if ("linear_response" %in% present) "efficiency")
}

#' Check model structure or simulation readiness
#'
#' @param model A model returned by [build_model()].
#' @param for_simulation A single logical. Use `FALSE` to check the built
#'   structure. The default also requires a nonempty food web, producer growth,
#'   a functional response, metabolism and mortality. A linear response
#'   also needs an explicitly supplied assimilation efficiency for simulation.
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
    missing_ids <- setdiff(simulation_requirements(present), present)
    if (length(missing_ids)) {
      end_abort(paste("Missing simulation components:", paste(missing_ids, collapse = ", ")),
                "end_incomplete_model", missing = missing_ids)
    }
    check_biomass_plan(model[["plan"]])
  }
  invisible(model)
}

#' @export
`$<-.end_model` <- function(x, name, value) {
  end_abort("Model properties are read-only. Change the specification and rebuild.")
}

end_abort <- function(message, class = "end_input_error", ..., call = NULL) {
  stop(errorCondition(message, ..., class = c(class, "end_error"), call = call))
}
