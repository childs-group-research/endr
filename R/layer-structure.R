# Trophic rows identify consumers and columns identify their resources.
# Non-trophic rows identify actors and columns identify recipients.
layer_endpoint_roles <- function(adjacency, layer) {
  producer <- Matrix::rowSums(adjacency) == 0
  switch(layer,
         competition = list(actor = producer, recipient = producer),
         facilitation = list(actor = rep(TRUE, nrow(adjacency)), recipient = producer),
         refuge = list(actor = producer, recipient = Matrix::colSums(adjacency) > 0))
}

eligible_layer_links <- function(adjacency, layer) {
  if (layer == "interference") {
    # The Boolean product marks consumers with at least one shared resource.
    # Using both operands stores both directions in a general sparse matrix.
    shared <- Matrix::tcrossprod(adjacency, adjacency, boolArith = TRUE) != 0
    Matrix::diag(shared) <- FALSE
    return(Matrix::drop0(shared))
  }
  roles <- layer_endpoint_roles(adjacency, layer)
  actors <- which(roles$actor)
  recipients <- which(roles$recipient)
  i <- rep(actors, times = length(recipients))
  j <- rep(recipients, each = length(actors))
  allowed <- i != j
  Matrix::sparseMatrix(i = i[allowed], j = j[allowed], x = rep(TRUE, sum(allowed)),
                       dims = dim(adjacency), dimnames = dimnames(adjacency))
}

realise_layer_topology <- function(bp, path, adjacency, layer) {
  if (is.null(adjacency)) {
    end_abort(sprintf("%s requires a food web.", bp$id), "end_missing_component",
              id = bp$id, missing = "food_web", path = path)
  }
  links <- with_layer_topology_diagnostics(materialise_web(bp, rownames(adjacency), path), bp$id)
  pairs <- Matrix::which(links, arr.ind = TRUE)
  if (!nrow(pairs)) return(links)
  i <- pairs[, 1L]
  j <- pairs[, 2L]
  # Check the declared links directly. Computing the complete eligible mask
  # for a mostly empty competition or facilitation layer can be quadratic.
  if (layer == "interference") {
    shared <- adjacency[i, , drop = FALSE] & adjacency[j, , drop = FALSE]
    eligible <- Matrix::rowSums(shared) > 0
  } else {
    roles <- layer_endpoint_roles(adjacency, layer)
    eligible <- roles$actor[i] & roles$recipient[j]
  }
  bad <- which(i == j | !eligible)
  if (length(bad)) {
    k <- bad[1L]
    labels <- rownames(adjacency)
    end_abort(sprintf("%s is ineligible from %s to %s.", bp$id, labels[i[k]], labels[j[k]]),
              id = bp$id, path = path)
  }
  links
}

realise_layer_data <- function(recipes, paths, adjacency) {
  result <- list()
  for (layer in layer_names) {
    id <- paste0(layer, "_layer")
    children <- paste(layer, layer_fields(layer), sep = "_")
    if (!any(c(id, children) %in% names(recipes))) next
    topology <- recipes[[paste0(layer, "_topology")]]
    links <- if (!is.null(topology)) {
      realise_layer_topology(topology, paths[[topology$id]][1L], adjacency, layer)
    }
    result[[layer]] <- list(links = links,
                            intensity = recipes[[paste0(layer, "_intensity")]]$value,
                            functional_form = recipes[[paste0(layer, "_functional_form")]]$value,
                            active = !is.null(recipes[[id]]))
  }
  result
}
