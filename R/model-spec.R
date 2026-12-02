#' Assemble a manual model specification
#'
#' Collect component recipes in declaration order. Components are resolved
#' together when you call [build_model()]. You can reuse a recipe, a bundle
#' of recipes, or a specification to build several models independently.
#'
#' @param ... Unnamed component recipes from [species()] or [food_web()], or
#'   bundles of recipes formed with `+`.
#' @param spec A specification returned by `model_spec()`.
#' @param e1,e2 Operands of `+`. The left operand may be a specification,
#'   a recipe, or a bundle. The right operand may be a recipe or a bundle.
#' @return `model_spec()` and `add_components()` return an `end_spec`. Adding
#'   to a specification returns a new specification. Adding recipes or
#'   bundles to each other returns a reusable `end_bundle`.
#' @examples
#' feeding <- data.frame(consumer = "grazer", resource = "alga")
#' web <- species(c("alga", "grazer")) + food_web(feeding)
#' model <- build_model(model_spec(web))
#' as.matrix(model$trophic$matrix)
#' @export
model_spec <- function(...) {
  spec <- structure(
    list(roots = list(), policy = "manual", without = character()),
    class = c("end_spec", "end_composable")
  )
  add_components(spec, ...)
}

#' @rdname model_spec
#' @export
add_components <- function(spec, ...) {
  if (missing(spec) || !inherits(spec, "end_spec")) {
    end_abort("Supply a model specification as the first argument.")
  }
  terms <- list(...)
  if (any(nzchar(names(terms)))) {
    end_abort("Supply component recipes and bundles as unnamed arguments.")
  }
  roots <- lapply(terms, component_roots)
  spec$roots <- c(spec$roots, unlist(roots, recursive = FALSE, use.names = FALSE))
  spec
}

#' @rdname model_spec
#' @export
`+.end_composable` <- function(e1, e2) {
  if (missing(e2)) {
    end_abort("Adding components requires two operands.")
  }
  if (inherits(e1, "end_spec")) {
    return(add_components(e1, e2))
  }
  roots <- c(component_roots(e1), component_roots(e2))
  structure(list(roots = roots), class = c("end_bundle", "end_composable"))
}

component_roots <- function(term) {
  if (inherits(term, "end_blueprint")) {
    return(list(term))
  }
  if (inherits(term, "end_bundle")) {
    return(term$roots)
  }
  end_abort("Expected a component recipe or a bundle of recipes.")
}

new_blueprint <- function(id, variant, value) {
  structure(
    list(id = id, variant = variant, value = value),
    class = c("end_blueprint", "end_composable")
  )
}

# Both named-web constructors take one ordinary argument, x. Match it after
# consuming a leading unnamed spec so that spec |> species(x = labels) works.
component_call <- function(make_recipe, inputs) {
  spec <- NULL
  first_unnamed <- is.null(names(inputs)) || identical(names(inputs)[1L], "")
  if (length(inputs) && first_unnamed && inherits(inputs[[1L]], "end_spec")) {
    spec <- inputs[[1L]]
    inputs <- inputs[-1L]
  }
  if (length(inputs) != 1L || any(!names(inputs) %in% c("", "x"))) {
    end_abort("Supply one component input, unnamed or named 'x'.")
  }
  blueprint <- make_recipe(inputs[[1L]])
  if (is.null(spec)) blueprint else add_components(spec, blueprint)
}
