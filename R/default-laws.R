# Source of the trophic-level convention: v0.3.2 Internals/measures/structure.jl.
# Its diagonal is 1 + the self-feeding weight, including for cannibals.
web_trophic_levels <- function(adjacency, resource_count) {
  n <- nrow(adjacency)
  if (!n) return(numeric())
  system <- -as.matrix(adjacency) / pmax(resource_count, 1)
  diag(system) <- 1 - diag(system)
  if (det(system) != 0) {
    levels <- solve(system, rep(1, n), tol = 0)
  } else {
    # Closed feeding cycles can be singular. Apply the Moore-Penrose inverse
    # to the vector of ones using Julia's default relative singular-value cutoff.
    decomposition <- svd(system)
    keep <- decomposition$d > n * .Machine$double.eps * decomposition$d[1L]
    weights <- colSums(decomposition$u[, keep, drop = FALSE]) / decomposition$d[keep]
    levels <- as.vector(decomposition$v[, keep, drop = FALSE] %*% weights)
  }
  names(levels) <- rownames(adjacency)
  levels
}

# The homogeneous diet divides a consumer's intake equally across its resources.
# Miele assimilation efficiency depends on the resource's trophic role.
preset_trophic_weights <- function(bp, adjacency) {
  links <- Matrix::summary(adjacency)
  resource_count <- Matrix::rowSums(adjacency)
  if (bp$id == "consumers_preferences") {
    weights <- 1 / resource_count[links$i]
  } else {
    herb <- attr(bp$value, "herbivorous", exact = TRUE)
    carn <- attr(bp$value, "carnivorous", exact = TRUE)
    weights <- ifelse(resource_count[links$j] == 0, if (is.null(herb)) 0.45 else herb,
                      if (is.null(carn)) 0.85 else carn)
  }
  Matrix::sparseMatrix(i = links$i, j = links$j, x = as.double(weights),
                       dims = dim(adjacency), dimnames = dimnames(adjacency))
}
