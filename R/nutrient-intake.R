#' Specify nutrient-limited producer growth
#'
#' Each producer uses all nutrients. The concentration and half-saturation
#' matrices have one row per producer in model order and one column per
#' nutrient. The supply and turnover vectors follow the same nutrient order.
#'
#' @param ... The component arguments in order are `nodes`, `growth_rate`,
#'   `turnover`, `supply`, `concentration` and `half_saturation`. Each takes
#'   a component recipe or the raw input for its corresponding constructor.
#'   The defaults are the Miele 2019 growth preset, turnover 0.25, supply 4,
#'   concentration 0.5 and half-saturation 0.15. If `nodes` is omitted, the
#'   model uses the declared or inferred nutrient index and falls back to one
#'   nutrient per producer. Use `nodes = NULL` to require a separate declaration
#'   or data that establish the nutrient index. Pass `NULL` for another child
#'   to supply that component elsewhere. In a pipe, the model specification
#'   precedes these arguments.
#' @return A composite blueprint, or an updated model specification in a pipe.
#' @seealso [nutrient_parameters], [growth_rate()]
#' @examples
#' web <- food_web(list(grazer = "alga"))
#' law <- nutrient_intake(c("nitrogen", "phosphorus"), growth_rate = 1)
#' model <- build_model(model_spec(web, law))
#' model$nutrients$concentration
#' @export
nutrient_intake <- function(...) {
  component_call(nutrient_intake_recipe, list(...))
}

nutrient_intake_recipe <- function(nodes = NULL, growth_rate = "miele2019", turnover = 0.25,
                                   supply = 4, concentration = 0.5, half_saturation = 0.15) {
  fallback_nodes <- missing(nodes)
  bp <- composite_recipe("nutrient_intake", nutrient_nodes = nodes, growth_rate = growth_rate,
                         nutrient_turnover = turnover, nutrient_supply = supply,
                         nutrient_concentration = concentration,
                         nutrient_half_saturation = half_saturation)
  names(bp$value) <- c("nodes", "growth_rate", "turnover", "supply", "concentration", "half_saturation")
  bp$fallback_nodes <- fallback_nodes
  bp
}

# Complete producer-by-nutrient data identify the column order before a
# nutrient vector does. Positional inputs establish only the number of nodes.
nutrient_index_candidate <- function(bp) {
  value <- bp$value
  if (bp$variant == "matrix") {
    labels <- colnames(value)
    count <- ncol(value)
  } else if (bp$variant == "edges" && nrow(value)) {
    endpoints <- value$nutrient
    if (is.character(endpoints)) return(list(index = nutrient_nodes(unique(endpoints)), rank = 1L))
    labels <- NULL
    count <- max(endpoints)
  } else if (bp$variant %in% c("map", "vector")) {
    labels <- names(value)
    count <- length(value)
  } else {
    return(NULL)
  }
  if (is.null(labels)) return(list(index = nutrient_nodes(count), rank = 3L))
  list(index = nutrient_nodes(labels), rank = if (bp$variant == "matrix") 1L else 2L)
}

infer_nutrient_nodes <- function(records) {
  candidates <- list()
  for (id in intersect(names(records$recipes), nutrient_data_ids)) {
    bp <- records$recipes[[id]]
    candidate <- nutrient_index_candidate(bp)
    if (is.null(candidate)) next
    candidate$blueprint <- bp
    candidate$path <- records$paths[[id]][1L]
    candidates[[id]] <- candidate
  }
  if (!length(candidates)) return(records)

  ranks <- vapply(candidates, `[[`, integer(1), "rank")
  first <- candidates[[which.min(ranks)]]
  index <- first$index
  count <- if (index$variant == "count") index$value else length(index$value)
  paths <- character()
  for (candidate in candidates) {
    other <- candidate$index
    compatible <- if (other$variant == "count") {
      other$value == count
    } else {
      setequal(other$value, index$value)
    }
    if (!compatible) structure_conflict("nutrient index", first, candidate)
    if (other$variant == index$variant) {
      paths <- c(paths, paste0(records$paths[[candidate$blueprint$id]], ".nutrient_nodes"))
    }
  }
  add_implied_structure(records, index, paths)
}

resolve_nutrient_nodes <- function(records, properties, without = character()) {
  stocks <- records$recipes$nutrient_stocks$value
  if (is.null(records$recipes[["nutrient_nodes"]]) && !is_excluded_component("nutrient_nodes", without)) {
    if (!is.null(stocks)) {
      records <- add_implied_structure(records, nutrient_nodes(names(stocks)),
                                       paste0(records$paths$nutrient_stocks, ".nutrient_nodes"))
    } else if (is.null(records$recipes$mycorrhizal_intake)) {
      records <- infer_nutrient_nodes(records)
    }
    intake <- records$recipes[["nutrient_intake"]]
    if (is.null(records$recipes[["nutrient_nodes"]]) && isTRUE(intake$fallback_nodes)) {
      records$recipes$nutrient_nodes <- nutrient_nodes()
      records$paths$nutrient_nodes <- paste0(records$paths$nutrient_intake, ".nodes")
      records$origins$nutrient_nodes <- ifelse(records$origins$nutrient_intake == "default",
                                               "default", "implied")
    }
  }
  index <- records$recipes[["nutrient_nodes"]]
  links <- NULL
  if (!is.null(index)) {
    adjacency <- properties[["trophic"]][["matrix"]]
    species <- properties[["species"]][["names"]]
    producers <- if (!is.null(adjacency)) which(Matrix::rowSums(adjacency) == 0)
    path <- records$paths$nutrient_nodes[1L]
    labels <- index$value
    if (index$variant != "names") {
      count <- index$value
      if (index$variant == "per_producer") {
        if (is.null(adjacency)) {
          end_abort("Nutrients per producer requires a food web.", "end_missing_component",
                    id = index$id, path = path, missing = "food_web")
        }
        count <- as.double(count) * length(producers)
        if (count > .Machine$integer.max) end_abort("Too many nutrient nodes.", id = index$id, path = path)
      }
      labels <- if (count) paste0("n", seq_len(count)) else character()
    }
    collisions <- intersect(species, labels)
    if (!is.null(stocks)) {
      agrees <- if (index$variant == "names") setequal(labels, names(stocks)) else length(labels) == length(stocks)
      if (!agrees) end_abort("Nutrient nodes disagree with environmental stocks.", "end_component_conflict",
                             id = c("nutrient_nodes", "nutrient_stocks"),
                             path = c(path, records$paths$nutrient_stocks[1L]))
      labels <- names(stocks)
    }
    if (length(collisions)) {
      end_abort(sprintf("Nutrient names overlap with species names: %s.", paste(collisions, collapse = ", ")),
                id = index$id, path = path)
    }
    properties$nutrients <- structure(list(names = labels, number = length(labels),
                                           index = stats::setNames(seq_along(labels), labels)),
                                      class = "end_property_group")
    if (!is.null(adjacency) && (is.null(stocks) || !is.null(records$recipes$nutrient_intake))) {
      i <- rep(producers, times = length(labels))
      j <- rep(seq_along(labels), each = length(producers))
      links <- Matrix::sparseMatrix(i = i, j = j, x = rep(TRUE, length(i)),
                                    dims = c(length(species), length(labels)),
                                    dimnames = list(species, labels))
    }
  }
  list(records = records, properties = properties, nutrient_links = links)
}
