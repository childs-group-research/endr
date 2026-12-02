component_children <- list(logistic_growth = ordinary_growth_children,
                           bioenergetic_response = ordinary_feeding_children)

# Collect explicit and embedded declarations in input order before selecting
# defaults. Keep every provider path even when two equal recipes share a slot.
collect_recipes <- function(roots) {
  recipes <- list()
  paths <- list()
  origins <- list()
  add <- function(bp, path, origin) {
    id <- bp$id
    if (id %in% names(recipes)) {
      old <- recipes[[id]]
      if (!id %in% c("species", "food_web") && !identical(old, bp)) {
        pair <- c(paths[[id]][1L], path)
        end_abort(sprintf("Conflicting %s declarations at %s and %s.", id, pair[1L], pair[2L]),
                  "end_component_conflict", id = rep(id, 2L), path = pair)
      }
    } else {
      recipes[[id]] <<- bp
    }
    paths[[id]] <<- c(paths[[id]], path)
    origins[[id]] <<- c(origins[[id]], origin)
    if (bp$variant == "composite") {
      for (child in Filter(Negate(is.null), bp$value)) {
        add(child, paste(path, child$id, sep = "."), "embedded")
      }
    }
  }
  for (i in seq_along(roots)) add(roots[[i]], sprintf("roots[%d]", i), "explicit")
  list(recipes = recipes, paths = paths, origins = origins)
}

resolve_ecology <- function(spec, properties, structure_paths) {
  records <- collect_recipes(spec$roots)
  recipes <- records$recipes
  paths <- records$paths
  origins <- records$origins
  for (id in setdiff(names(structure_paths), names(paths))) {
    paths[[id]] <- structure_paths[[id]]
    origins[[id]] <- rep("implied", length(paths[[id]]))
  }
  install <- function(bp, path, origin) {
    recipes[[bp$id]] <<- bp
    paths[[bp$id]] <<- path
    origins[[bp$id]] <<- origin
  }
  if (spec$policy == "default") {
    parents <- list(logistic_growth(), bioenergetic_response())
    for (parent in parents) {
      if (parent$id %in% names(recipes)) next
      parent_path <- paste0("default.", parent$id)
      install(parent, parent_path, "default")
      for (child in parent$value) {
        if (!is.null(child) && !child$id %in% names(recipes)) {
          install(child, paste(parent_path, child$id, sep = "."), "default")
        }
      }
    }
    if (is.null(recipes$metabolism)) install(metabolism("miele2019"), "default.metabolism", "default")
    if (is.null(recipes$mortality)) install(mortality(0), "default.mortality", "default")
  }
  for (parent in intersect(names(recipes), names(component_children))) {
    missing_ids <- setdiff(component_children[[parent]], names(recipes))
    if (length(missing_ids)) {
      end_abort(sprintf("%s requires %s.", parent, paste(missing_ids, collapse = ", ")),
                "end_missing_component", id = parent, missing = missing_ids, path = paths[[parent]])
    }
  }
  adjacency <- properties$trophic$matrix
  labels <- properties$species$names
  data_ids <- setdiff(names(recipes), c("species", "food_web", names(component_children)))
  templates <- list()
  if (length(data_ids) && !is.null(adjacency)) {
    templates <- bare_web_defaults(adjacency)
    properties$trophic$levels <- templates$trophic_levels
  }
  uses_traits <- any(vapply(recipes[intersect(data_ids, c("growth_rate", "metabolism",
                         "mortality", "maximum_consumption"))],
                     function(bp) bp$variant == "miele2019", logical(1)))
  if (uses_traits) {
    for (id in c("body_mass", "metabolic_class")) {
      if (is.null(recipes[[id]])) {
        if (spec$policy == "manual") {
          end_abort(sprintf("Miele allometry requires %s.", id), "end_missing_component", missing = id)
        }
        hook <- if (id == "body_mass") new_blueprint(id, "z", 10) else
          new_blueprint(id, "all_invertebrates", "all_invertebrates")
        install(hook, paste0("hook.", id), "hook")
      }
    }
  }
  parameters <- list()
  for (id in setdiff(names(recipes), c("species", "food_web", names(component_children)))) {
    parameters[[id]] <- realise_parameter(recipes[[id]], labels, adjacency, templates, paths[[id]][1L])
  }
  properties <- ecology_properties(properties, parameters)
  plan <- NULL
  present <- component_families(names(paths))
  if (all(simulation_requirements %in% present)) {
    plan <- make_biomass_plan(adjacency, parameters, "bioenergetic_response")
  }
  records <- list(recipes = recipes, paths = paths, origins = origins)
  list(parameters = parameters, properties = properties, paths = paths, records = records, plan = plan)
}

realise_parameter <- function(bp, labels, adjacency, templates, path) {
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
  if (id %in% c("body_mass", "metabolic_class")) return(templates[[id]])
  if (bp$variant %in% c("miele2019", "homogeneous")) {
    if (id == "mortality") {
      return(ifelse(templates$metabolic_class == "producer", 0.0138, 0.0314) * templates$body_mass^(-0.25))
    }
    if (id == "efficiency") {
      e <- templates$efficiency
      herb <- attr(v, "herbivorous", exact = TRUE)
      carn <- attr(v, "carnivorous", exact = TRUE)
      if (!is.null(herb) || !is.null(carn)) {
        links <- Matrix::summary(adjacency)
        producer <- Matrix::rowSums(adjacency) == 0
        weights <- ifelse(producer[links$j], if (is.null(herb)) 0.45 else herb,
                          if (is.null(carn)) 0.85 else carn)
        return(Matrix::sparseMatrix(i = links$i, j = links$j, x = weights,
                                    dims = dim(adjacency), dimnames = dimnames(adjacency)))
      }
    }
    return(templates[[id]])
  }
  if (id %in% c("consumers_preferences", "efficiency")) return(adjacency * v)
  producer <- if (is.null(adjacency)) rep(FALSE, length(labels)) else Matrix::rowSums(adjacency) == 0
  if (id == "producers_competition") {
    indices <- which(producer)
    i <- rep(indices, each = length(indices))
    j <- rep(indices, times = length(indices))
    weights <- if (bp$variant == "diagonal") ifelse(i == j, v$diagonal, v$off_diagonal) else rep(v, length(i))
    return(Matrix::drop0(Matrix::sparseMatrix(i = i, j = j, x = as.numeric(weights),
                                 dims = dim(adjacency), dimnames = dimnames(adjacency))))
  }
  eligible <- switch(id, growth_rate = , carrying_capacity = producer,
                     maximum_consumption = , half_saturation_density = ,
                     intraspecific_interference = !producer, rep(TRUE, length(labels)))
  result <- stats::setNames(numeric(length(labels)), labels)
  if (bp$variant == "scalar") {
    result[eligible] <- v
  } else if (bp$variant == "map") {
    if (any(!names(v) %in% labels[eligible])) {
      end_abort(sprintf("Invalid species for %s.", id), id = id, path = path)
    }
    result[names(v)] <- v
  } else {
    if (length(v) != length(labels) || any(v[!eligible] != 0)) {
      end_abort(sprintf("%s needs a full species vector with zeros outside its role.", id),
                id = id, path = path)
    }
    result[] <- v
  }
  result
}
