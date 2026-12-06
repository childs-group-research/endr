#' Specify nutrient-limited growth with host-specific fungal partners
#'
#' @param ... For `mycorrhizal_intake()` the first four fields are `hosts`,
#'   `stocks`, `root_access` and `fungal_access`. Supply raw mappings or their
#'   component recipes. Additional fields are `growth_rate` (Miele preset),
#'   `turnover` (0.25), `supply` (4), `concentration` (0.5), `half_saturation`
#'   (0.15), `required` (TRUE), `host_supply` (0.05), `fungal_growth` (2),
#'   `fungal_loss` (1), `fungal_yield` (0.4) and optional `selectivity`.
#'   A NULL field delegates to a separate component. Stock supply and turnover
#'   follow stock order. Content, positive half-saturations and logical
#'   requirements use producer rows and nutrient class columns. Each producer
#'   needs at least one class. Explicit content outside its requirements is zero.
#'   Host caps follow producer order. Fungal growth, loss and yield follow fungal
#'   order. Use a scalar, complete positional vector or complete named vector
#'   for each rate. Yield lies in (0, 1]. All constructors accept a leading
#'   specification in a pipe.
#' @return A blueprint or an extended specification.
#' @seealso [fungal_hosts()], [root_access()], [host_selectivity()], [nutrient_intake()]
#' @examples
#' law <- mycorrhizal_intake(c(f = "clover"), c(labile = "P", bound = "P"),
#'                          c(labile = 1), c(bound = 1))
#' build_model(default_model(food_web(list(clover = character())), law))$mycorrhiza$classes
#' @export
mycorrhizal_intake <- function(...) component_call(mycorrhizal_recipe, list(...))

mycorrhizal_recipe <- function(hosts = NULL, stocks = NULL, root_access = NULL, fungal_access = NULL,
                               growth_rate = "miele2019", turnover = 0.25, supply = 4,
                               concentration = 0.5, half_saturation = 0.15, required = TRUE,
                               host_supply = 0.05, fungal_growth = 2, fungal_loss = 1,
                               fungal_yield = 0.4, selectivity = NULL) {
  bp <- composite_recipe("mycorrhizal_intake", fungal_hosts = hosts, nutrient_stocks = stocks,
                         root_access = root_access, fungal_access = fungal_access,
                         growth_rate = growth_rate, nutrient_turnover = turnover, nutrient_supply = supply,
                         nutrient_concentration = concentration, nutrient_half_saturation = half_saturation,
                         required_nutrients = required, host_supply = host_supply, fungal_growth = fungal_growth,
                         fungal_loss = fungal_loss, fungal_yield = fungal_yield, host_selectivity = selectivity)
  names(bp$value) <- names(formals(mycorrhizal_recipe))
  bp
}

#' @rdname mycorrhizal_intake
#' @export
required_nutrients <- function(...) {
  component_call(function(x) {
    if (inherits(x, "Matrix")) x <- as.matrix(x)
    if (!is.logical(x) || anyNA(x) || (!is.matrix(x) && (length(x) != 1L || !is.null(names(x))))) {
      end_abort("Supply a logical scalar or producer-by-class requirement matrix.", id = "required_nutrients")
    }
    for (axis in dimnames(x)) if (!is.null(axis)) mapping_labels(axis, "required_nutrients", TRUE)
    new_blueprint("required_nutrients", if (is.matrix(x)) "matrix" else "scalar", x)
  }, list(...))
}

#' @rdname mycorrhizal_intake
#' @export
host_supply <- function(...) component_call(function(x) rate_recipe("host_supply", x), list(...))

#' @rdname mycorrhizal_intake
#' @export
fungal_growth <- function(...) component_call(function(x) rate_recipe("fungal_growth", x), list(...))

#' @rdname mycorrhizal_intake
#' @export
fungal_loss <- function(...) component_call(function(x) rate_recipe("fungal_loss", x), list(...))

#' @rdname mycorrhizal_intake
#' @export
fungal_yield <- function(...) {
  component_call(function(x) {
    bp <- rate_recipe("fungal_yield", x, upper = 1)
    if (any(bp$value <= 0)) end_abort("Fungal yields must be positive.", id = bp$id)
    bp
  }, list(...))
}

myco_parameters <- function(myco, recipes, paths, labels, producer_indices) {
  producers <- labels[producer_indices]
  selection <- recipes$host_selectivity
  if (!is.null(selection)) {
    if (is.null(recipes$food_web)) end_abort("Host selectivity requires a food web.", "end_missing_component",
      id = selection$id, missing = "food_web", path = paths$host_selectivity[1L])
    myco$selectivity <- lapply(selection$value, realise_axis_rate, axis = producers,
                              path = paths$host_selectivity[1L])
  }
  for (id in intersect(c(myco_rate_ids, "required_nutrients"), names(recipes))) {
    bp <- recipes[[id]]
    path <- paths[[id]][1L]
    dependencies <- if (id == "required_nutrients") c("food_web", "nutrient_stocks") else
      if (id == "host_supply") "food_web" else "fungal_hosts"
    missing <- setdiff(dependencies, names(recipes))
    if (length(missing)) end_abort(sprintf("%s requires %s.", id, paste(missing, collapse = ", ")),
                                  "end_missing_component", id = id, path = path, missing = missing)
    if (id == "required_nutrients") {
      required <- realise_nutrient_parameter(bp, labels, producer_indices, myco$classes, path)
      if (any(rowSums(required) == 0)) end_abort("Each producer needs at least one required class.",
                                                 id = id, path = path)
      myco$required <- required
    } else {
      axis <- if (id == "host_supply") producers else names(myco$hosts)
      myco[[id]] <- realise_axis_rate(bp, axis, path)
    }
  }
  myco
}

realise_axis_rate <- function(bp, axis, path) {
  value <- bp$value
  if (bp$variant == "scalar") value <- rep(value, length(axis))
  if (length(value) != length(axis) || (bp$variant == "map" && !setequal(names(value), axis))) {
    end_abort(sprintf("%s needs one value for each of %s.", bp$id, paste(axis, collapse = ", ")),
              id = bp$id, path = path)
  }
  if (bp$variant == "map") value <- value[axis]
  stats::setNames(as.double(value), axis)
}
