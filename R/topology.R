#' Inspect a model's topology or remove nodes from a copy
#'
#' A topology contains the original species and nutrient indices, the
#' installed interaction layers, and the set of nodes still present.
#' Removing a node also removes all its incident links. The model's trophic
#' roles and the indices of surviving nodes are preserved.
#'
#' @param x A built model or a solution from [simulate_model()].
#' @param ... Reserved. Supply selectors by their full argument names.
#' @param without_species,without_nutrients Nodes to remove from the copy.
#'   Use exact labels, positive whole-number indices within the original
#'   compartment, or a logical vector in original order. `NULL` and empty
#'   selections remove nothing. These selectors apply to model inputs.
#' @param date For a solution, a finite date in the simulated interval.
#'   The snapshot excludes every species recorded as extinct at or before
#'   this date, including between saved observations. The default uses the
#'   end of the run. To make further hypothetical removals, pass the
#'   resulting topology to [remove_species()].
#' @return An `end_topology`. Use [live_nodes()] to look up the retained
#'   labels and [food_web_matrix()] to inspect the remaining feeding links.
#' @examples
#' m <- build_model(model_spec(food_web(list(grazer = "alga"))))
#' without_prey <- get_topology(m, without_species = "alga")
#' live_nodes(without_prey, "consumers")
#' @export
get_topology <- function(x, ..., without_species = NULL, without_nutrients = NULL, date = NULL) {
  if (...length()) end_abort("Supply topology arguments using their exact names.")
  if (missing(x)) end_abort("Supply a built model or a solution.")
  if (inherits(x, "end_solution")) {
    if (!missing(without_species) || !missing(without_nutrients)) {
      end_abort("Use date with a solution. Apply hypothetical removals to its topology.")
    }
    removed <- extinctions(x, date)$index
    return(get_topology(get_model(x), without_species = removed))
  }
  if (!inherits(x, "end_model")) end_abort("Supply a built model or a solution.")
  if (!missing(date)) end_abort("The date argument requires a solution.")
  properties <- x[["properties"]]
  labels <- list()
  for (group in c("species", "nutrients")) {
    if (!is.null(properties[[group]])) labels[[group]] <- as.character(properties[[group]]$names)
  }
  edges <- list()
  roles <- NULL
  web <- properties[["trophic"]][["matrix"]]
  if (!is.null(web)) {
    edges$trophic <- list(species.species = web)
    edges$trophic$species.nutrients <- x[["nutrient_links"]]
    roles <- lapply(properties[c("producers", "consumers", "prey", "tops")], function(role) role$mask)
  }
  layers <- x[["layers"]]
  for (name in names(layers)) {
    if (!is.null(layers[[name]]$links)) edges[[name]] <- list(species.species = layers[[name]]$links)
  }
  topology <- structure(list(labels = labels, live = lapply(labels, function(x) rep(TRUE, length(x))),
                             edges = edges, roles = roles), class = "end_topology")
  topology <- remove_topology_nodes(topology, "species", without_species)
  remove_topology_nodes(topology, "nutrients", without_nutrients)
}

as_end_topology <- function(x) {
  if (missing(x)) end_abort("Supply a model, solution or topology.")
  if (inherits(x, "end_topology")) x else get_topology(x)
}

#' @rdname get_topology
#' @param topology A topology from [get_topology()].
#' @param species A selection of live species using the same rules as
#'   `without_species`.
#' @export
remove_species <- function(topology, species) {
  if (!inherits(topology, "end_topology")) end_abort("Supply a topology from get_topology().")
  if (missing(species)) end_abort("Supply the species to remove.")
  remove_topology_nodes(topology, "species", species)
}

remove_topology_nodes <- function(topology, group, select) {
  if (is.null(select)) return(topology)
  if (!is.null(dim(select)) || !(is.logical(select) || is.character(select) || is.numeric(select)) ||
      anyNA(select)) {
    end_abort(sprintf("Select %s by labels, positive indices or a logical mask.", group))
  }
  if (!length(select)) return(topology)
  labels <- topology$labels[[group]]
  if (is.null(labels)) end_abort(sprintf("The topology has no %s compartment.", group))
  if (is.logical(select)) {
    if (length(select) != length(labels)) end_abort(sprintf("Supply one logical per original %s node.", group))
    indices <- which(select)
  } else if (is.character(select)) {
    indices <- match(select, labels)
    if (anyNA(indices)) end_abort(sprintf("Unknown %s label: %s.", group, select[which(is.na(indices))[1L]]))
  } else {
    if (any(!is.finite(select) | select != trunc(select) | select < 1 | select > length(labels))) {
      end_abort(sprintf("Invalid original %s index.", group))
    }
    indices <- as.integer(select)
  }
  if (anyDuplicated(indices)) end_abort(sprintf("Repeated %s removal.", group))
  if (any(!topology$live[[group]][indices])) end_abort(sprintf("A selected %s node was already removed.", group))
  topology$live[[group]][indices] <- FALSE
  topology
}

#' List or count live nodes in their original order
#'
#' @param x A built model, topology snapshot, or solution. A solution uses
#'   its final topology. Use [get_topology()] with a date for an earlier view.
#' @param group One of `"species"`, `"nutrients"`, `"producers"`,
#'   `"consumers"`, `"prey"` or `"tops"`. Trophic roles refer to the
#'   original food web.
#' @return `live_nodes()` returns a data frame with the original one-based
#'   compartment `index` and `name`. `n_live()` returns the integer count.
#' @export
live_nodes <- function(x, group = "species") {
  g <- as_end_topology(x)
  if (!is.character(group) || length(group) != 1L || !is.null(dim(group)) || is.na(group) ||
      !group %in% c("species", "nutrients", "producers", "consumers", "prey", "tops")) {
    end_abort("Choose a species or nutrient compartment, or an original trophic role.")
  }
  compartment <- if (group == "nutrients") "nutrients" else "species"
  mask <- g$live[[compartment]]
  if (is.null(mask)) end_abort(sprintf("The topology has no %s compartment.", compartment))
  if (group != compartment) {
    if (is.null(g$roles)) end_abort("Trophic roles require a food web.")
    mask <- mask & g$roles[[group]]
  }
  indices <- unname(which(mask))
  data.frame(index = indices, name = g$labels[[compartment]][indices], stringsAsFactors = FALSE)
}

#' @rdname live_nodes
#' @export
n_live <- function(x, group = "species") nrow(live_nodes(x, group))
