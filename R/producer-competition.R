# Rows identify affected producers, columns the competitors exerting an effect.
realise_producer_competition <- function(bp, adjacency, path) {
  if (is.null(adjacency)) {
    end_abort("Producer competition requires a food web.", "end_missing_component",
              id = bp$id, missing = "food_web", path = path)
  }
  producer <- Matrix::rowSums(adjacency) == 0
  if (bp$variant %in% c("matrix", "edges")) {
    raw <- align_species_weights(bp, adjacency, path)
    coords <- raw$coordinates
    i <- coords[, 1L]
    j <- coords[, 2L]
    if (any(!producer[i] | !producer[j])) {
      end_abort("Both endpoints of a producer competition pair must be producers.",
                id = bp$id, path = path)
    }
    weights <- raw$matrix
    # A table identifies pairs independently of their recorded strengths.
    mask <- Matrix::sparseMatrix(i = i, j = j, x = rep(TRUE, length(i)),
                                 dims = dim(adjacency), dimnames = dimnames(adjacency))
  } else {
    indices <- which(producer)
    i <- rep(indices, each = length(indices))
    j <- rep(indices, times = length(indices))
    values <- if (bp$variant == "scalar") rep(bp$value, length(i)) else
      ifelse(i == j, bp$value$diagonal, bp$value$off_diagonal)
    weights <- Matrix::drop0(Matrix::sparseMatrix(i = i, j = j, x = as.double(values),
                             dims = dim(adjacency), dimnames = dimnames(adjacency)))
    mask <- weights != 0
  }
  list(matrix = weights, mask = mask)
}
