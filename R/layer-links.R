#' Inspect the possible and realised links in an interaction layer
#'
#' Read a row as the species exerting the effect and a column as its
#' recipient. The food web determines which links are possible. A layer
#' topology supplies its realised links, including when it is declared
#' independently of a full layer.
#'
#' @param model A built ecological model.
#' @param layer One of `"competition"`, `"facilitation"`, `"interference"`
#'   or `"refuge"`.
#' @return A species-by-species sparse logical matrix in model order. Each
#'   `TRUE` is one directed link. A declared empty topology gives an all-false
#'   matrix. A missing provider raises `end_missing_component`.
#' @examples
#' web <- food_web(list(snail = "kelp", urchin = c("kelp", "eelgrass")))
#' model <- build_model(model_spec(web, layer_topology("refuge", list(eelgrass = "kelp"))))
#' sum(potential_links(model, "refuge"))
#' layer_links(model, "refuge")["eelgrass", "kelp"]
#' @export
potential_links <- function(model, layer) {
  check_layer_name(layer)
  model_property(model, paste0(layer, ".potential_links.matrix"))
}

#' @rdname potential_links
#' @export
layer_links <- function(model, layer) {
  check_layer_name(layer)
  model_property(model, paste0(layer, ".links.matrix"))
}
