component_children <- c(list(logistic_growth = ordinary_growth_children,
                           nutrient_intake = c("nutrient_nodes", "growth_rate", nutrient_data_ids),
                           mycorrhizal_intake = c("fungal_hosts", "nutrient_stocks", "root_access", "fungal_access",
                                                  "growth_rate", nutrient_data_ids, "required_nutrients",
                                                  myco_rate_ids, "host_selectivity"),
                           bioenergetic_response = ordinary_feeding_children,
                           classic_response = c("body_mass", "efficiency", "hill_exponent",
                                                "consumers_preferences", "intraspecific_interference",
                                                "handling_time", "attack_rate"),
                           linear_response = c("consumption_rate", "consumers_preferences", "efficiency")),
                        layer_children)

layer_incompatible_laws <- c("nutrient_intake", "mycorrhizal_intake", "bioenergetic_response", "linear_response")

component_build_requirements <- function(id) {
  children <- component_children[[id]]
  if (id == "mycorrhizal_intake") return(c("food_web", "nutrient_nodes", setdiff(children, "host_selectivity")))
  if (id %in% layer_ids) return(c("body_mass", "metabolic_class", children))
  if (id == "linear_response") setdiff(children, "efficiency") else children
}

# Collect explicit and embedded declarations in input order before selecting
# defaults. Keep every provider path even when two equal recipes share a slot.
collect_recipes <- function(roots) {
  entries <- recipes <- list()
  paths <- list()
  origins <- list()
  add <- function(bp, path, origin) {
    id <- bp$id
    entries[[length(entries) + 1L]] <<- list(blueprint = bp, path = path, origin = origin)
    if (is.null(recipes[[id]])) recipes[[id]] <<- bp
    paths[[id]] <<- c(paths[[id]], path)
    origins[[id]] <<- c(origins[[id]], origin)
    if (bp$variant == "composite") {
      for (field in names(bp$value)) {
        child <- bp$value[[field]]
        if (!is.null(child)) add(child, paste(path, field, sep = "."), "embedded")
      }
    }
  }
  for (i in seq_along(roots)) add(roots[[i]], sprintf("roots[%d]", i), "explicit")
  list(recipes = recipes, paths = paths, origins = origins, entries = entries)
}

resolve_ecology <- function(spec, properties, records) {
  recipes <- records$recipes
  paths <- records$paths
  origins <- records$origins
  needs_default <- function(id) {
    is.null(recipes[[id]]) && !is_excluded_component(id, spec$without)
  }
  install <- function(bp, path, origin) {
    recipes[[bp$id]] <<- bp
    paths[[bp$id]] <<- path
    origins[[bp$id]] <<- origin
  }
  if (spec$policy == "default") {
    warm <- !is.null(recipes$temperature)
    incompatible <- intersect(c("bioenergetic_response", "linear_response"), names(recipes))
    if (warm && length(incompatible)) {
      ids <- c("temperature", incompatible)
      end_abort("Temperature in a default model requires classic feeding.",
                "end_component_conflict", id = ids, path = unname(unlist(paths[ids])))
    }
    nutrient_signal <- any(c("nutrient_nodes", nutrient_data_ids) %in% names(recipes))
    preset <- if (warm) "binzer2016" else "miele2019"
    growth <- if (any(myco_ids %in% names(recipes))) mycorrhizal_intake(growth_rate = preset) else
      if (nutrient_signal) nutrient_intake(growth_rate = preset) else
      logistic_growth(growth_rate = preset, carrying_capacity = if (warm) preset else 1)
    layered <- any(layer_ids %in% names(recipes))
    feeding <- if (warm || layered) classic_response(attack_rate = preset, handling_time = preset) else
      bioenergetic_response()
    parents <- list(growth, feeding)
    for (parent in parents) {
      if (component_slots(parent$id) %in% component_slots(names(recipes)) ||
          is_excluded_component(parent$id, spec$without)) next
      parent_path <- paste0("default.", parent$id)
      install(parent, parent_path, "default")
      for (field in names(parent$value)) {
        child <- parent$value[[field]]
        if (!is.null(child) && needs_default(child$id)) {
          install(child, paste(parent_path, field, sep = "."), "default")
        }
      }
    }
    if (needs_default("metabolism")) install(metabolism(preset), "default.metabolism", "default")
    if (needs_default("mortality")) install(mortality(0), "default.mortality", "default")
  }
  active_ids <- intersect(layer_ids, names(recipes))
  conflicts <- intersect(layer_incompatible_laws, names(recipes))
  if (length(active_ids) && length(conflicts)) {
    ids <- c(active_ids[1L], conflicts[1L])
    end_abort(sprintf("%s is incompatible with %s.", ids[1L], ids[2L]),
              "end_component_conflict", id = ids, path = unname(unlist(paths[ids])))
  }
  adjacency <- properties$trophic$matrix
  labels <- properties$species$names
  records$recipes <- recipes
  records$paths <- paths
  records$origins <- origins
  nutrients <- resolve_nutrient_nodes(records, properties, spec$without)
  records <- nutrients$records
  properties <- nutrients$properties
  recipes <- records$recipes
  paths <- records$paths
  origins <- records$origins
  producer_indices <- if (!is.null(adjacency)) which(Matrix::rowSums(adjacency) == 0)
  nutrient_names <- properties$nutrients$names
  myco <- mycorrhizal_membership(recipes, paths, labels, labels[producer_indices])
  access_actors <- list(root_access = labels[producer_indices], fungal_access = names(myco$hosts))
  for (id in intersect(names(access_actors), names(recipes))) {
    dependencies <- c(if (id == "root_access") "food_web" else "fungal_hosts", "nutrient_stocks")
    missing <- setdiff(dependencies, names(recipes))
    if (length(missing)) end_abort(sprintf("%s requires %s.", id, paste(missing, collapse = ", ")),
                                  "end_missing_component", id = id, missing = missing, path = paths[[id]][1L])
    myco[[id]] <- realise_access(recipes[[id]], access_actors[[id]], names(myco$stocks), paths[[id]][1L])
  }
  myco <- myco_parameters(myco, recipes, paths, labels, producer_indices)
  if (!is.null(myco$root_access) && !is.null(nutrient_names) && is.null(recipes$nutrient_intake)) {
    routes <- Matrix::summary(myco$root_access)
    nutrients$nutrient_links <- Matrix::sparseMatrix(i = producer_indices[routes$i], j = routes$j,
      x = rep(TRUE, nrow(routes)), dims = c(length(labels), length(nutrient_names)),
      dimnames = list(labels, nutrient_names))
  }
  if (length(myco)) properties$mycorrhiza <- structure(myco, class = "end_property_group")
  class_axis <- if (is.null(myco$stocks) || !is.null(recipes$nutrient_intake)) nutrient_names else myco$classes
  axes <- list(labels[producer_indices], class_axis, fungal = names(myco$hosts), stock = nutrient_names)
  validate_declarations(records$entries, labels, axes)
  data_ids <- setdiff(names(recipes), c("species", "food_web", "nutrient_nodes",
                                        myco_ids,
                                        names(component_children), layer_child_ids))
  traits <- c("body_mass", "metabolic_class")
  for (request in recipes) {
    thermal <- request$variant %in% c("binzer2016", "temperature_allometry")
    if (thermal && is.null(recipes$temperature)) {
      end_abort(sprintf("%s requires temperature.", request$id), "end_missing_component",
                id = request$id, missing = "temperature", path = paths[[request$id]])
    }
    required <- if (thermal || is_node_allometry(request) || request$id %in% layer_ids) traits else if (
      request$id == "classic_response" ||
      (request$id %in% c("attack_rate", "handling_time") && request$variant == "miele2019")
    ) "body_mass" else character()
    for (id in setdiff(required, names(recipes))) {
      if (spec$policy == "manual" || is_excluded_component(id, spec$without)) {
        end_abort(sprintf("%s requires %s.", request$id, id), "end_missing_component",
                  id = request$id, missing = id, path = paths[[request$id]])
      }
      hook <- if (id == "body_mass") body_mass(z = 10) else metabolic_class("all_invertebrates")
      install(hook, paste0("hook.", id), "hook")
    }
  }
  for (parent in intersect(names(recipes), names(component_children))) {
    missing_ids <- setdiff(component_build_requirements(parent), names(recipes))
    if (length(missing_ids)) {
      end_abort(sprintf("%s requires %s.", parent, paste(missing_ids, collapse = ", ")),
                "end_missing_component", id = parent, missing = missing_ids, path = paths[[parent]])
    }
  }
  parameters <- list()
  kelvin <- recipes$temperature$value
  if (!is.null(kelvin)) parameters$temperature <- kelvin
  levels <- NULL
  if (identical(recipes$body_mass$variant, "z") && !is.null(adjacency)) {
    levels <- web_trophic_levels(adjacency, Matrix::rowSums(adjacency))
    properties$trophic$levels <- levels
  }
  for (id in intersect(traits, names(recipes))) {
    parameters[[id]] <- realise_species_trait(recipes[[id]], labels, adjacency, levels, paths[[id]][1L])
  }
  competition_mask <- NULL
  for (id in setdiff(data_ids, c(traits, "temperature"))) {
    bp <- recipes[[id]]
    path <- paths[[id]][1L]
    if (id == "producers_competition") {
      competition <- realise_producer_competition(bp, adjacency, path)
      parameters[[id]] <- competition$matrix
      competition_mask <- competition$mask
    } else if (id %in% nutrient_data_ids) {
      if (id %in% nutrient_matrix_ids && is.null(adjacency)) {
        end_abort(sprintf("%s requires a food web.", id), "end_missing_component",
                  id = id, missing = "food_web", path = path)
      }
      if (is.null(nutrient_names)) {
        end_abort(sprintf("%s requires nutrient nodes.", id), "end_missing_component",
                  id = id, missing = "nutrient_nodes", path = path)
      }
      axis <- if (id %in% nutrient_matrix_ids) class_axis else nutrient_names
      value <- realise_nutrient_parameter(bp, labels, producer_indices, axis, path)
      if (!is.null(recipes$mycorrhizal_intake) && id == "nutrient_half_saturation" && any(value <= 0)) {
        end_abort("Mycorrhizal half-saturations must be positive.", id = id, path = path)
      }
      if (id == "nutrient_concentration" && !is.null(myco$required) && is.null(recipes$nutrient_intake)) {
        if (bp$variant == "scalar") value[!myco$required] <- 0
        if (any(value[!myco$required] != 0)) end_abort("Content must be zero outside required classes.",
                                                       id = id, path = path)
      }
      parameters[[id]] <- value
    } else if (id %in% c("attack_rate", "handling_time")) {
      parameters[[id]] <- realise_classic_coefficient(bp, adjacency, parameters$body_mass, path,
                                                      parameters$metabolic_class, kelvin)
    } else if (is_node_allometry(bp)) {
      parameters[[id]] <- realise_node_allometry(bp, parameters$body_mass, parameters$metabolic_class,
                                                 path, kelvin)
    } else {
      parameters[[id]] <- realise_parameter(bp, labels, adjacency, path)
    }
  }
  properties <- ecology_properties(properties, parameters, competition_mask)
  properties <- structural_properties(properties)
  layers <- realise_layer_data(recipes, paths, adjacency)
  properties <- layer_properties(properties, layers)
  plan <- NULL
  present <- component_families(names(paths))
  if (all(simulation_requirements(present) %in% present)) {
    laws <- intersect(names(law_families), names(recipes))
    response <- laws[law_families[laws] == "functional_response"]
    growth <- laws[law_families[laws] == "producer_growth"]
    plan <- make_biomass_plan(adjacency, parameters, response, growth, nutrient_names)
    if (growth == "mycorrhizal_intake") {
      plan$myco <- prepare_mycorrhiza(myco, plan)
      plan$fungal_labels <- names(myco$hosts)
    }
    plan$layers <- Filter(function(layer) layer$active, layers)
  }
  records <- list(recipes = recipes, paths = paths, origins = origins,
                  declared_paths = vapply(records$entries, `[[`, character(1), "path"))
  list(parameters = parameters, properties = properties, paths = paths, records = records,
       plan = plan, nutrient_links = nutrients$nutrient_links, layers = layers)
}

is_node_allometry <- function(bp) {
  bp$id %in% c("growth_rate", "carrying_capacity", "mortality", "metabolism", "maximum_consumption") &&
    bp$variant %in% c("miele2019", "allometry", "binzer2016", "temperature_allometry")
}

realise_parameter <- function(bp, labels, adjacency, path) {
  id <- bp$id
  v <- bp$value
  if (id == "hill_exponent") return(v)
  if (is.null(labels)) {
    end_abort(sprintf("%s requires species.", id), "end_missing_component", id = id,
              missing = "species", path = path)
  }
  if (is.null(adjacency) && !id %in% c("mortality", "metabolism")) {
    end_abort(sprintf("%s requires a food web.", id), "end_missing_component", id = id,
              missing = "food_web", path = path)
  }
  if (id %in% c("consumers_preferences", "efficiency")) {
    if (bp$variant %in% c("matrix", "edges")) return(realise_trophic_weights(bp, adjacency, path))
    if (bp$variant == "scalar") return(adjacency * v)
    return(preset_trophic_weights(bp, adjacency))
  }
  producer <- if (is.null(adjacency)) rep(FALSE, length(labels)) else Matrix::rowSums(adjacency) == 0
  eligible <- if (id %in% consumer_rate_ids) {
    !producer
  } else if (id %in% c("growth_rate", "carrying_capacity")) {
    producer
  } else {
    rep(TRUE, length(labels))
  }
  realise_node_values(bp, labels, eligible, path, complete = id %in% c("metabolism", "mortality"))
}
