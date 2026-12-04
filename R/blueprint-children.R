#' Inspect the children of a component recipe
#'
#' Inspect one recipe before building it. A child is embedded when the recipe
#' contains its blueprint and implied when this declaration can supply the
#' child automatically. An absent field delegates its provider to another
#' declaration. Use [component_catalog()] for requirements outside the
#' recipe's child fields.
#'
#' For [nutrient_intake()], omitting `nodes` allows an automatic fallback
#' of one nutrient per producer. Its relation is implied when no embedded
#' nutrient data already establish the index. Passing `nodes = NULL` leaves
#' this field absent. Passing a node count, labels or a [nutrient_nodes()]
#' recipe embeds the corresponding blueprint.
#'
#' @param blueprint One component blueprint, such as [classic_response()].
#' @return A data frame with one row per direct child field in constructor
#'   order. The character columns `field`, `component` and `relation` name
#'   the field, its component ID and its relationship (`"absent"`,
#'   `"embedded"` or `"implied"`). The list-column `blueprint` contains the
#'   child recipe for an embedded field and `NULL` otherwise. A recipe with
#'   no child fields gives a zero-row table.
#' @examples
#' children <- blueprint_children(classic_response(handling_time = 0.5))
#' children[c("field", "component", "relation")]
#' blueprint_children(food_web(matrix(0, 2, 2)))
#' @export
blueprint_children <- function(blueprint) {
  if (missing(blueprint) || !inherits(blueprint, "end_blueprint")) {
    end_abort("Supply a single component blueprint.")
  }
  id <- blueprint$id
  if (blueprint$variant == "composite") {
    children <- blueprint$value
    fields <- names(children)
    ids <- component_children[[id]]
    relation <- ifelse(vapply(children, is.null, logical(1)), "absent", "embedded")
    if (id == "nutrient_intake" && isTRUE(blueprint$fallback_nodes)) {
      nutrient_data <- children[c("turnover", "supply", "concentration", "half_saturation")]
      supplies_index <- function(child) {
        !is.null(child) && !is.null(nutrient_index_candidate(child))
      }
      if (!any(vapply(nutrient_data, supplies_index, logical(1)))) relation["nodes"] <- "implied"
    }
  } else {
    catalogue <- component_catalog(id)
    ids <- catalogue$can_imply[[match(blueprint$variant, catalogue$variant)]]
    fields <- ids
    children <- vector("list", length(ids))
    relation <- rep("implied", length(ids))
    # An empty adjacency table has no endpoints to establish a node index.
    # A food-web adjacency list can still name isolated species.
    if (identical(blueprint$variant, "edges") && !nrow(blueprint$value) &&
        !length(attr(blueprint$value, "listed_species"))) {
      relation[ids %in% c("species", "nutrient_nodes")] <- "absent"
    }
  }
  result <- data.frame(field = fields, component = ids, relation = unname(relation),
                       stringsAsFactors = FALSE)
  result$blueprint <- unname(children)
  result
}
