# Weighted trophic edges use the same endpoint convention as food_web().
# Keep all rows of a table, including zeros that explicitly declare a link.
trophic_weight_recipe <- function(id, x, preset, upper = Inf) {
  species_weight_recipe(id, x, c("consumer", "resource"), preset, upper)
}

species_weight_recipe <- function(id, x, endpoints, preset = character(), upper = Inf) {
  if (is.matrix(x) || inherits(x, "Matrix")) {
    return(new_blueprint(id, "matrix", weighted_species_matrix(x, id, upper)))
  }
  if (!is.data.frame(x)) return(rate_recipe(id, x, preset, scalar = TRUE, upper = upper))
  required <- c(endpoints, "value")
  for (column in required) {
    if (sum(names(x) %in% column) != 1L) {
      end_abort(sprintf("The %s edge table needs exactly one %s column.", id, column), id = id)
    }
  }
  indices <- tryCatch(lapply(x[endpoints], web_endpoints), end_input_error = function(e) {
    e$id <- id
    stop(e)
  })
  if (endpoints[1L] == "consumer" && typeof(indices[[1L]]) != typeof(indices[[2L]])) {
    end_abort("Use the same endpoint type on both trophic axes.", id = id)
  }
  edges <- data.frame(consumer = indices[[1L]], resource = indices[[2L]])
  if (anyDuplicated(edges)) end_abort(sprintf("Duplicate pair in the %s edge table.", id), id = id)
  value <- x[["value"]]
  if (!is.numeric(value) || is.object(value) || !is.null(dim(value))) {
    end_abort(sprintf("The %s value column must be numeric.", id), id = id)
  }
  check_edge_values(value, id, upper)
  edges$value <- as.double(value)
  new_blueprint(id, "edges", edges)
}

check_edge_values <- function(values, id, upper) {
  if (any(!is.finite(values)) || any(values < 0 | values > upper)) {
    end_abort(sprintf("%s weights must be finite and between 0 and %s.", id, upper), id = id)
  }
}

weighted_species_matrix <- function(x, id, upper = Inf) {
  if (nrow(x) != ncol(x) || !(is.numeric(x) || inherits(x, c("dMatrix", "iMatrix")))) {
    end_abort(sprintf("%s requires a square numeric matrix.", id), id = id)
  }
  rows <- rownames(x)
  columns <- colnames(x)
  if (xor(is.null(rows), is.null(columns)) || anyNA(c(rows, columns)) ||
      any(!nzchar(c(rows, columns))) || anyDuplicated(rows) || anyDuplicated(columns) ||
      !setequal(rows, columns)) {
    end_abort(sprintf("Both axes of %s must be fully labelled or both positional.", id), id = id)
  }
  if (anyNA(x)) end_abort(sprintf("%s weights cannot contain missing values.", id), id = id)
  coords <- Matrix::which(x != 0, arr.ind = TRUE)
  values <- as.double(x[coords])
  check_edge_values(values, id, upper)
  Matrix::sparseMatrix(i = coords[, 1L], j = coords[, 2L], x = values,
                       dims = dim(x), dimnames = list(rows, columns))
}

weighted_web <- function(bp) {
  if (bp$variant == "matrix") return(food_web(bp$value != 0))
  food_web(bp$value)
}

align_species_weights <- function(bp, adjacency, path) {
  labels <- rownames(adjacency)
  weights <- bp$value
  if (bp$variant == "matrix") {
    if (nrow(weights) != nrow(adjacency) ||
        (!is.null(rownames(weights)) && !setequal(rownames(weights), labels))) {
      end_abort(sprintf("%s matrix axes must cover all model species.", bp$id),
                id = bp$id, path = path)
    }
    if (!is.null(rownames(weights))) weights <- weights[labels, labels, drop = FALSE]
    dimnames(weights) <- dimnames(adjacency)
    coords <- Matrix::which(weights != 0, arr.ind = TRUE)
  } else {
    index <- function(ref) if (is.integer(ref)) ref else match(ref, labels)
    i <- index(weights$consumer)
    j <- index(weights$resource)
    if (anyNA(i) || anyNA(j) || any(i > length(labels) | j > length(labels))) {
      end_abort(sprintf("%s references species outside the model.", bp$id),
                id = bp$id, path = path)
    }
    coords <- cbind(i, j)
    weights <- Matrix::sparseMatrix(i = i, j = j, x = weights$value,
                                    dims = dim(adjacency), dimnames = dimnames(adjacency))
  }
  list(matrix = weights, coordinates = coords)
}

realise_trophic_weights <- function(bp, adjacency, path) {
  weights <- align_species_weights(bp, adjacency, path)
  if (any(!adjacency[weights$coordinates])) {
    end_abort(sprintf("%s includes a pair outside the food web.", bp$id), id = bp$id, path = path)
  }
  weights$matrix
}
