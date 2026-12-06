#' Inspect model properties
#'
#' List the exact property paths available in a built model. A path such as
#' `"trophic.matrix"` returns the same value as `model$trophic$matrix`.
#' A namespace such as `"species"` returns a named list of available children.
#' To change the model, edit the recipe and rebuild it.
#'
#' @param model A model returned by [build_model()].
#' @param name One exact property path, with dots separating its names.
#' @return `property_names()` returns a sorted character vector of leaf paths.
#'   `model_property()` returns the requested value. A known property whose
#'   provider is absent raises an `end_missing_component` condition with the
#'   property path in `property` and the provider ID in `missing`.
#' @examples
#' m <- build_model(model_spec(food_web(list(grazer = "alga"))))
#' property_names(m)
#' model_property(m, "producers.indices")
#' m$producers$mask
#' @export
property_names <- function(model) {
  if (missing(model) || !inherits(model, "end_model")) {
    end_abort("Supply a built model from build_model().")
  }
  leaf_paths <- function(group, prefix = "") {
    out <- lapply(names(group), function(key) {
      path <- paste0(prefix, key)
      if (inherits(group[[key]], "end_property_group")) {
        leaf_paths(group[[key]], paste0(path, "."))
      } else {
        path
      }
    })
    as.character(unlist(out, use.names = FALSE))
  }
  sort(leaf_paths(model[["properties"]]), method = "radix")
}

#' @rdname property_names
#' @export
model_property <- function(model, name) {
  if (missing(model) || !inherits(model, "end_model")) {
    end_abort("Supply a built model from build_model().")
  }
  if (missing(name) || !is.character(name) || !is.null(dim(name)) ||
      length(name) != 1L || is.na(name) || !nzchar(name)) {
    end_abort("Supply one nonempty property path.")
  }
  keys <- strsplit(name, ".", fixed = TRUE)[[1L]]
  if (any(!nzchar(keys)) || endsWith(name, ".")) unavailable_property(name)
  group <- model[["properties"]]
  for (i in seq_along(keys)) {
    if (i > 1L && !inherits(group, "end_property_group")) unavailable_property(name)
    if (!keys[[i]] %in% names(group)) unavailable_property(name)
    if (inherits(group, "end_potential_links")) group <- materialise_link_group(group)
    group <- group[[keys[[i]]]]
  }
  qualify_namespace(group, name)
}

# Retain the full name on a returned namespace so a missing nested child can
# report its own provider, even when other children in the group are present.
qualify_namespace <- function(value, path) {
  if (inherits(value, "end_potential_links")) value <- materialise_link_group(value)
  if (inherits(value, "end_property_group")) {
    # A public namespace is an ordinary named group, including when its
    # children are extracted with [[ or the entire list is passed onward.
    if (inherits(value[["potential_links"]], "end_potential_links")) {
      value$potential_links <- materialise_link_group(value[["potential_links"]])
    }
    attr(value, "property_path") <- path
  }
  value
}

#' @export
`$.end_model` <- function(x, name) {
  if (!name %in% names(x[["properties"]])) unavailable_property(name, single_key = TRUE)
  qualify_namespace(x[["properties"]][[name]], name)
}

#' @export
`$.end_property_group` <- function(x, name) {
  prefix <- attr(x, "property_path", exact = TRUE)
  path <- if (is.null(prefix)) name else paste(prefix, name, sep = ".")
  if (!name %in% names(x)) unavailable_property(path, single_key = grepl(".", name, fixed = TRUE))
  qualify_namespace(x[[name]], path)
}

property_providers <- local({
  children <- function(group, keys, provider) {
    stats::setNames(rep(provider, length(keys)), paste(group, keys, sep = "."))
  }
  role_groups <- c("producers", "consumers", "prey", "tops")
  role_keys <- c("mask", "number", "indices", "sparse_index", "dense_index")
  layers <- unlist(lapply(layer_names, function(layer) {
    potential <- paste0(layer, ".potential_links")
    links <- paste0(layer, ".links")
    topology <- paste0(layer, "_topology")
    ids <- c(stats::setNames("food_web", layer),
             children(layer, "potential_links", "food_web"),
             children(potential, c("matrix", "number"), "food_web"),
             children(layer, "links", topology), children(links, c("matrix", "number"), topology),
             children(layer, "intensity", paste0(layer, "_intensity")))
    if (layer != "interference") {
      ids <- c(ids, children(layer, "functional_form", paste0(layer, "_functional_form")))
    }
    ids
  }))
  direct <- c("temperature", "body_mass", "metabolic_class", "mortality", "metabolism", "attack_rate", "handling_time",
              "consumption_rate", setdiff(c(ordinary_growth_children, ordinary_feeding_children),
                      c("producers_competition", "consumers_preferences")))
  c(stats::setNames(direct, direct), layers, species = "species", trophic = "food_web",
    mycorrhiza = "mycorrhizal_intake", mycorrhiza.hosts = "fungal_hosts",
    mycorrhiza.root_access = "root_access", mycorrhiza.fungal_access = "fungal_access",
    children("mycorrhiza", c("stocks", "classes"), "nutrient_stocks"),
    mycorrhiza.required = "required_nutrients",
    mycorrhiza.selectivity = "host_selectivity",
    stats::setNames(myco_rate_ids, paste0("mycorrhiza.", myco_rate_ids)),
    children("species", c("names", "number", "index"), "species"),
    nutrients = "nutrient_nodes", children("nutrients", c("names", "number", "index"), "nutrient_nodes"),
    stats::setNames(nutrient_data_ids, sub("^nutrient_", "nutrients.", nutrient_data_ids)),
    children("trophic", c("matrix", "n_links", "levels", "herbivory_matrix",
                          "carnivory_matrix"), "food_web"),
    stats::setNames(rep("food_web", length(role_groups)), role_groups),
    unlist(lapply(role_groups, children, keys = role_keys, provider = "food_web")),
    producers.matrix = "food_web", consumers.preferences = "consumers_preferences",
    producers.competition = "producers_competition",
    children("producers.competition", c("matrix", "mask"), "producers_competition"))
})

unavailable_property <- function(path, single_key = FALSE) {
  if ((!single_key || !grepl(".", path, fixed = TRUE)) && path %in% names(property_providers)) {
    id <- property_providers[[path]]
    end_abort(sprintf("Model property '%s' requires component '%s'.", path, id),
              "end_missing_component", missing = id, property = path)
  }
  end_abort(sprintf("Unknown model property '%s'.", path), property = path)
}

role_properties <- function(mask, labels, existing) {
  positions <- which(unname(mask))
  members <- labels[positions]
  role <- list(
    mask = stats::setNames(as.logical(mask), labels),
    number = length(positions), indices = positions,
    sparse_index = stats::setNames(positions, members),
    dense_index = stats::setNames(seq_along(positions), members)
  )
  existing[names(role)] <- role
  structure(existing, class = "end_property_group")
}

structural_properties <- function(properties) {
  if (is.null(properties[["species"]])) return(properties)
  labels <- properties$species$names
  properties$species$number <- length(labels)
  properties$species$index <- stats::setNames(seq_along(labels), labels)
  if (is.null(properties[["trophic"]])) return(properties)

  adjacency <- properties$trophic$matrix
  resources <- Matrix::rowSums(adjacency)
  producers <- resources == 0
  prey <- Matrix::colSums(adjacency) > 0
  roles <- list(producers = producers, consumers = !producers, prey = prey, tops = !prey)
  for (role in names(roles)) {
    properties[[role]] <- role_properties(roles[[role]], labels, properties[[role]])
  }
  links <- Matrix::summary(adjacency)
  properties$trophic$n_links <- nrow(links)
  levels <- properties$trophic[["levels"]]
  if (is.null(levels)) levels <- web_trophic_levels(adjacency, resources)
  properties$trophic$levels <- stats::setNames(levels, labels)
  mask_matrix <- function(i, j) {
    Matrix::sparseMatrix(i = i, j = j, x = rep(TRUE, length(i)),
                         dims = dim(adjacency), dimnames = dimnames(adjacency))
  }
  herbivory <- producers[links$j]
  properties$trophic$herbivory_matrix <- mask_matrix(links$i[herbivory], links$j[herbivory])
  properties$trophic$carnivory_matrix <- mask_matrix(links$i[!herbivory], links$j[!herbivory])
  p <- properties$producers$indices
  properties$producers$matrix <- mask_matrix(rep(p, each = length(p)), rep(p, times = length(p)))
  properties
}
