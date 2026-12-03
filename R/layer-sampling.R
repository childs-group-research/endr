# Draw in model index order from the same mask exposed by potential_links().
draw_layer_topology <- function(bp, path, adjacency, layer) {
  eligible <- eligible_layer_links(adjacency, layer)
  symmetric <- bp$value$symmetric
  if (symmetric && !Matrix::isSymmetric(eligible)) {
    end_abort(sprintf(paste("Symmetric sampling of a non-reciprocal %s mask awaits a policy decision.",
                            "Use symmetric = FALSE for a directed draw."), layer),
              id = bp$id, path = path)
  }
  pool <- Matrix::which(eligible, arr.ind = TRUE)
  if (symmetric) pool <- pool[pool[, 1L] < pool[, 2L], , drop = FALSE]

  target <- bp$value$target
  capacity <- nrow(pool)
  if (bp$variant == "connectance") {
    size <- round(target * capacity)
  } else {
    size <- if (symmetric) target / 2 else target
    if (size > capacity) {
      max_links <- if (symmetric) 2 * capacity else capacity
      end_abort(sprintf("%s requested %s directed links but only %s are eligible.",
                        bp$id, target, max_links),
                id = bp$id, path = path)
    }
  }
  selected <- if (size > 0) sample.int(capacity, size, replace = FALSE) else integer()
  pairs <- pool[selected, , drop = FALSE]
  if (symmetric) pairs <- rbind(pairs, pairs[, 2:1, drop = FALSE])
  Matrix::sparseMatrix(i = pairs[, 1L], j = pairs[, 2L], x = rep(TRUE, nrow(pairs)),
                       dims = dim(adjacency), dimnames = dimnames(adjacency))
}
