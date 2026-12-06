#' Map host-specific fungi and environmental nutrient stocks
#'
#' @param ... For `fungal_hosts()`, a character vector named by fungus or a
#'   table with `fungus` and `host` columns. Several fungi may share a producer.
#'   Use `character()` to declare an empty fungal community. For
#'   `nutrient_stocks()`, supply a vector named by stock giving its nutrient
#'   class, or a table with `stock` and `nutrient` columns. An unnamed vector
#'   declares one same-named stock per class. Declaration order sets state
#'   order. A model specification can precede the data in a pipe.
#' @return A component blueprint or an extended specification.
#' @examples
#' fungal_hosts(c(first = "clover", second = "clover"))
#' nutrient_stocks(c(nitrate = "N", labile_P = "P", bound_P = "P"))
#' @export
fungal_hosts <- function(...) {
  component_call(function(x) membership_recipe("fungal_hosts", x, "fungus", "host"), list(...))
}

#' @rdname fungal_hosts
#' @export
nutrient_stocks <- function(...) {
  component_call(function(x) membership_recipe("nutrient_stocks", x, "stock", "nutrient"), list(...))
}

mapping_columns <- function(x, columns, id) {
  if (!all(vapply(columns, function(key) sum(names(x) == key) == 1L, logical(1)))) {
    end_abort(sprintf("%s needs one column for each of %s.", id, paste(columns, collapse = ", ")), id = id)
  }
}

mapping_labels <- function(x, id, unique_keys = FALSE) {
  if (is.factor(x)) x <- as.character(x)
  if (!is.character(x) || !is.null(dim(x)) || anyNA(x) || any(!nzchar(x)) ||
      (unique_keys && anyDuplicated(x))) {
    end_abort(sprintf("Invalid or repeated labels in %s.", id), id = id)
  }
  unname(x)
}

membership_recipe <- function(id, x, key, target) {
  table <- is.data.frame(x)
  if (table) {
    mapping_columns(x, c(key, target), id)
    keys <- x[[key]]
    values <- x[[target]]
  } else {
    keys <- names(x)
    values <- x
    if (is.null(keys) && (id == "nutrient_stocks" || !length(x))) keys <- x
  }
  keys <- mapping_labels(keys, id, TRUE)
  values <- mapping_labels(values, id)
  if (length(keys) != length(values) || (id == "nutrient_stocks" && !length(keys))) {
    end_abort(sprintf("Supply the complete membership map for %s.", id), id = id)
  }
  new_blueprint(id, if (table) "table" else "map", stats::setNames(values, keys))
}

mycorrhizal_membership <- function(recipes, paths, species, producers) {
  group <- list()
  hosts <- recipes$fungal_hosts$value
  stocks <- recipes$nutrient_stocks$value
  if (!is.null(hosts)) {
    if (is.null(recipes$food_web)) {
      end_abort("Fungal hosts require a food web.", "end_missing_component", id = "fungal_hosts",
                missing = "food_web", path = paths$fungal_hosts[1L])
    }
    if (any(!hosts %in% producers) || any(names(hosts) %in% species)) {
      end_abort("Each fungus needs a distinct state name and a producer host.",
                id = "fungal_hosts", path = paths$fungal_hosts[1L])
    }
    group$hosts <- hosts
  }
  if (!is.null(stocks)) {
    if (any(names(stocks) %in% c(species, names(hosts)))) {
      end_abort("Stock names overlap with species or fungi.", id = "nutrient_stocks",
                path = paths$nutrient_stocks[1L])
    }
    group$stocks <- stocks
    group$classes <- unique(unname(stocks))
  }
  group
}
