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

bare_web_defaults <- function(adjacency) {
  resource_count <- Matrix::rowSums(adjacency)
  producer <- resource_count == 0
  consumer <- !producer
  labels <- rownames(adjacency)
  levels <- web_trophic_levels(adjacency, resource_count)
  mass <- 10^(levels - 1)
  node_values <- function(values) {
    names(values) <- labels
    values
  }
  # A sparse dgCMatrix stores only trophic links or producer diagonal entries.
  edge_values <- function(i, j, values) {
    Matrix::sparseMatrix(i = i, j = j, x = as.numeric(values),
                         dims = dim(adjacency), dimnames = dimnames(adjacency))
  }
  links <- Matrix::summary(Matrix::drop0(adjacency))
  producers <- which(producer)
  preference <- edge_values(links$i, links$j, 1 / resource_count[links$i])
  efficiency <- edge_values(links$i, links$j, ifelse(producer[links$j], 0.45, 0.85))
  competition <- edge_values(producers, producers, rep(1, length(producers)))
  growth <- metabolism <- numeric(length(labels))
  growth[producer] <- mass[producer]^(-0.25)
  metabolism[consumer] <- 0.314 * mass[consumer]^(-0.25)
  classes <- rep("invertebrate", length(labels))
  classes[producer] <- "producer"

  list(
    trophic_levels = levels,
    body_mass = mass,
    metabolic_class = node_values(classes),
    growth_rate = node_values(growth),
    carrying_capacity = node_values(as.numeric(producer)),
    producers_competition = competition,
    consumers_preferences = preference,
    efficiency = efficiency,
    hill_exponent = 2,
    intraspecific_interference = node_values(numeric(length(labels))),
    maximum_consumption = node_values(8 * consumer),
    half_saturation_density = node_values(0.5 * consumer),
    metabolism = node_values(metabolism),
    mortality = node_values(numeric(length(labels)))
  )
}
