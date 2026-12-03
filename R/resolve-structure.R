# A matrix or a nonempty edge table can establish a species index. An empty
# edge table is still a valid web once another recipe supplies its species.
web_index_candidate <- function(web) {
  value <- web$value
  if (web$variant == "matrix") {
    if (is.null(rownames(value))) return(species_recipe(nrow(value)))
  } else {
    if (!nrow(value) && !length(attr(value, "listed_species"))) return(NULL)
    if (is.integer(value$consumer)) return(species_recipe(max(value$consumer, value$resource)))
  }
  species_recipe(web_species(web))
}

node_index_candidate <- function(bp) {
  all_species <- c("body_mass", "metabolic_class", "metabolism", "mortality")
  role_species <- c("growth_rate", "carrying_capacity", consumer_rate_ids)
  if (bp$variant == "map" && bp$id %in% all_species) {
    return(species_recipe(names(bp$value)))
  }
  if (bp$variant == "vector" && bp$id %in% c(all_species, role_species)) {
    return(species_recipe(length(bp$value)))
  }
  NULL
}

species_index_labels <- function(bp) {
  if (bp$variant == "names") bp$value else default_species_labels(bp$value)
}

structure_conflict <- function(target, first, second) {
  paths <- c(first$path, second$path)
  end_abort(sprintf("The %s inferred from %s and %s disagree. Declare it explicitly.",
                    target, paths[1L], paths[2L]), "end_component_conflict",
            id = c(first$blueprint$id, second$blueprint$id), path = paths)
}

add_implied_structure <- function(records, bp, paths) {
  paths <- unique(paths)
  records$recipes[[bp$id]] <- bp
  records$paths[[bp$id]] <- paths
  records$origins[[bp$id]] <- rep("implied", length(paths))
  records
}

resolve_structure <- function(records, sampled_web = NULL, without = character()) {
  declared_species <- records$recipes[["species"]]
  declared_web <- records$recipes[["food_web"]]
  if (!is.null(sampled_web)) declared_web <- sampled_web
  webs <- candidates <- list()
  trophic_weights <- c("efficiency", "consumers_preferences", "attack_rate", "handling_time")

  for (entry in records$entries) {
    bp <- entry$blueprint
    explicit_web <- bp$id == "food_web"
    measured_web <- bp$id %in% trophic_weights && bp$variant %in% c("matrix", "edges")
    if (explicit_web || measured_web) {
      if (measured_web && is.null(declared_web) && is_excluded_component("food_web", without)) {
        end_abort(sprintf("%s requires a food web. Declare food_web() explicitly.", bp$id),
                  "end_missing_component", id = bp$id, path = entry$path, missing = "food_web")
      }
      if (explicit_web && !is.null(sampled_web)) bp <- sampled_web
      web <- if (explicit_web) bp else weighted_web(bp)
      index <- web_index_candidate(web)
      provider_path <- if (explicit_web) entry$path else paste0(entry$path, ".food_web")
      if (measured_web && is.null(declared_web)) {
        webs[[length(webs) + 1L]] <- c(entry, list(web = web, provider_path = provider_path))
      }
      # A measurement table can cover just a subset of a declared web. A
      # labelled measurement matrix always describes the complete index.
      if (measured_web && !is.null(declared_web) && bp$variant == "edges") next
      priority <- if (explicit_web) 1L else 2L
    } else {
      index <- node_index_candidate(bp)
      provider_path <- entry$path
      priority <- 3L
    }
    if (is.null(index)) next
    if (index$variant == "count") priority <- 4L
    candidates[[length(candidates) + 1L]] <- c(entry, list(
      index = index, priority = priority, provider_path = paste0(provider_path, ".species")
    ))
  }

  index <- declared_species
  if (is.null(index) && length(candidates) && !is_excluded_component("species", without)) {
    ranks <- vapply(candidates, `[[`, integer(1), "priority")
    first <- candidates[[which.min(ranks)]]
    index <- first$index
    labels <- species_index_labels(index)
    paths <- character()
    for (candidate in candidates) {
      other <- candidate$index
      compatible <- if (other$variant == "count") {
        other$value == length(labels)
      } else {
        setequal(other$value, labels)
      }
      if (!compatible) structure_conflict("species index", first, candidate)
      if (other$variant == index$variant) paths <- c(paths, candidate$provider_path)
    }
    records <- add_implied_structure(records, index, paths)
  }
  labels <- if (!is.null(index)) species_index_labels(index)

  web <- declared_web
  if (is.null(web) && length(webs)) {
    web <- webs[[1L]]$web
    records <- add_implied_structure(records, web, vapply(webs, `[[`, character(1), "provider_path"))
  }
  properties <- list()
  if (!is.null(web)) {
    path <- records$paths$food_web[[1L]]
    if (is.null(labels)) {
      message <- if (is_excluded_component("species", without)) {
        "A food web requires species. Declare species() explicitly."
      } else {
        "Declare species for an empty feeding-link table."
      }
      end_abort(message, "end_missing_component",
                id = "food_web", path = path, missing = "species")
    }
    adjacency <- materialise_web(web, labels, path)
    for (other in webs[-1L]) {
      aligned <- materialise_web(other$web, labels, other$provider_path)
      if (Matrix::nnzero(adjacency != aligned)) structure_conflict("food web", webs[[1L]], other)
    }
    properties$trophic <- structure(list(matrix = adjacency), class = "end_property_group")
  }
  if (!is.null(index)) {
    properties$species <- structure(list(names = labels), class = "end_property_group")
  }
  list(properties = properties, records = records, web = web)
}
