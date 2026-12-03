#' Inspect the directed connections in a topology
#'
#' Rows identify species or nutrients exerting an effect and columns identify
#' the recipients. In the food web, rows identify consumers and columns their
#' resources. Producer-to-nutrient links occupy a separate rectangular matrix.
#'
#' @param x A built model or a topology snapshot from [get_topology()].
#' @param source,target Node compartments, each `"species"` or `"nutrients"`.
#' @param edge An installed edge type. Choose `"trophic"`, `"competition"`,
#'   `"facilitation"`, `"interference"` or `"refuge"`.
#' @param transpose Whether to exchange the resulting rows and columns.
#' @param prune Whether to drop removed nodes. With `FALSE`, removed nodes
#'   keep their original positions and have no incident links.
#' @return `adjacency_matrix()` returns a labelled sparse logical matrix.
#'   If the edge type and both compartments are installed, a compartment pair
#'   without links gives an all-false matrix of the corresponding size.
#'   `food_web_matrix()` returns the species-to-species trophic matrix.
#'   `trophic_adjacency()` returns a named list with one character vector of
#'   live prey per live species, all in original model order.
#' @examples
#' model <- build_model(model_spec(food_web(list(grazer = "alga")), nutrient_nodes(c("N", "P"))))
#' food_web_matrix(model)
#' adjacency_matrix(model, target = "nutrients")
#' trophic_adjacency(model)
#' @export
adjacency_matrix <- function(x, source = "species", edge = "trophic", target = "species",
                             transpose = FALSE, prune = TRUE) {
  g <- as_end_topology(x)
  for (flag in list(transpose, prune)) {
    if (!is.logical(flag) || !is.null(dim(flag)) || length(flag) != 1L || is.na(flag)) {
      end_abort("transpose and prune must each be TRUE or FALSE.")
    }
  }
  for (compartment in list(source, target)) {
    if (!is.character(compartment) || !is.null(dim(compartment)) || length(compartment) != 1L ||
        !compartment %in% c("species", "nutrients")) {
      end_abort("Choose 'species' or 'nutrients' for the source and target compartments.")
    }
    if (!compartment %in% names(g$labels)) {
      provider <- if (compartment == "species") "species" else "nutrient_nodes"
      end_abort(sprintf("The topology has no %s compartment.", compartment), missing = provider)
    }
  }
  if (!is.character(edge) || !is.null(dim(edge)) || length(edge) != 1L ||
      !edge %in% c("trophic", layer_names)) {
    end_abort("Supply an exact trophic or non-trophic edge type.")
  }
  if (!edge %in% names(g$edges)) {
    provider <- if (edge == "trophic") "food_web" else paste0(edge, "_topology")
    end_abort(sprintf("The topology has no %s edges installed.", edge), missing = provider)
  }

  axes <- list(g$labels[[source]], g$labels[[target]])
  from <- g$live[[source]]
  to <- g$live[[target]]
  links <- g$edges[[edge]][[paste(source, target, sep = ".")]]
  if (is.null(links)) {
    # An installed edge type can have no connections between these two
    # compartments, even when it connects species elsewhere in the graph.
    if (prune) axes <- list(axes[[1L]][from], axes[[2L]][to])
    links <- Matrix::sparseMatrix(i = integer(), j = integer(), x = logical(),
                                  dims = lengths(axes), dimnames = axes)
  } else if (!all(from) || !all(to)) {
    if (prune) {
      links <- links[from, to, drop = FALSE]
    } else {
      pairs <- Matrix::which(links, arr.ind = TRUE)
      keep <- from[pairs[, 1L]] & to[pairs[, 2L]]
      links <- Matrix::sparseMatrix(i = pairs[keep, 1L], j = pairs[keep, 2L],
                                    x = rep(TRUE, sum(keep)), dims = lengths(axes), dimnames = axes)
    }
  }
  if (transpose) Matrix::t(links) else links
}

#' @rdname adjacency_matrix
#' @export
food_web_matrix <- function(x, transpose = FALSE, prune = TRUE) {
  adjacency_matrix(x, transpose = transpose, prune = prune)
}

#' @rdname adjacency_matrix
#' @export
trophic_adjacency <- function(x) {
  links <- food_web_matrix(x)
  labels <- as.character(rownames(links))
  pairs <- Matrix::which(links, arr.ind = TRUE)
  # Sparse coordinates come in column order, so prey within each vector
  # already follow their species order. Keep a group for each live basal node.
  groups <- factor(pairs[, 1L], levels = seq_along(labels))
  stats::setNames(split(labels[pairs[, 2L]], groups), labels)
}
