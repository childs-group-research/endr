#' Diagnose connections in an ecological topology
#'
#' `disconnected_components()` groups live species and nutrients into weakly
#' connected components. Any installed link connects its two endpoints for
#' this purpose. `isolated_producers()` finds live original producers with no
#' other live neighbour, including nutrients. `starving_consumers()` finds live
#' original consumers that cannot reach a live original producer by following
#' feeding links from consumer to prey.
#'
#' @inheritParams live_nodes
#' @return `disconnected_components()` returns a list of topology snapshots,
#'   ordered by the first live original node in each (species before nutrients).
#'   An empty graph yields an empty list. The other two functions return
#'   data frames with original species `index` and `name` in model order.
#' @examples
#' model <- build_model(model_spec(species(c("alga", "snail", "kelp")),
#'                                 food_web(list(snail = "alga"))))
#' isolated_producers(model)
#' starving_consumers(get_topology(model, without_species = "alga"))
#' @name topology_diagnostics
NULL

#' @rdname topology_diagnostics
#' @export
disconnected_components <- function(x) {
  g <- as_end_topology(x)
  live <- unlist(g$live, use.names = FALSE)
  seeds <- which(as.logical(live))
  if (!length(seeds)) return(list())

  edges <- diagnostic_edges(g, g$edges)
  from <- edges[, 1L]
  to <- edges[, 2L]
  groups <- traversal_groups(length(live), c(from, to), c(to, from), seeds)
  compartments <- names(g$live)
  by_compartment <- split(groups, factor(rep(compartments, lengths(g$live)), levels = compartments))
  lapply(seq_len(max(groups)), function(id) {
    component <- g
    component$live <- lapply(by_compartment, function(group) group == id)
    component
  })
}

#' @rdname topology_diagnostics
#' @export
isolated_producers <- function(x) {
  g <- as_end_topology(x)
  producers <- live_nodes(g, "producers")
  edges <- diagnostic_edges(g, g$edges)
  neighbours <- edges[edges[, 1L] != edges[, 2L], , drop = FALSE]
  producers <- producers[!producers$index %in% neighbours, , drop = FALSE]
  rownames(producers) <- NULL
  producers
}

#' @rdname topology_diagnostics
#' @export
starving_consumers <- function(x) {
  g <- as_end_topology(x)
  consumers <- live_nodes(g, "consumers")
  producers <- live_nodes(g, "producers")
  feeding <- diagnostic_edges(g, list(g$edges$trophic["species.species"]))
  # Start at all living producers and follow feeding arrows in reverse.
  reached <- traversal_groups(length(g$labels$species), feeding[, 2L], feeding[, 1L],
                              producers$index)
  consumers <- consumers[reached[consumers$index] == 0L, , drop = FALSE]
  rownames(consumers) <- NULL
  consumers
}

# Pool live links into one coordinate system: species followed by nutrients.
diagnostic_edges <- function(g, edges) {
  sizes <- lengths(g$labels)
  offsets <- cumsum(sizes) - sizes
  pairs <- list()
  for (edge in edges) {
    for (block in names(edge)) {
      axes <- strsplit(block, ".", fixed = TRUE)[[1L]]
      nodes <- Matrix::which(edge[[block]], arr.ind = TRUE)
      from <- nodes[, 1L]
      to <- nodes[, 2L]
      keep <- g$live[[axes[1L]]][from] & g$live[[axes[2L]]][to]
      if (any(keep)) {
        pairs[[length(pairs) + 1L]] <- cbind(from[keep] + offsets[[axes[1L]]],
                                             to[keep] + offsets[[axes[2L]]])
      }
    }
  }
  if (!length(pairs)) return(matrix(integer(), nrow = 0L, ncol = 2L))
  do.call(rbind, pairs)
}

# Flood each previously unreached seed in turn. Unvisited nodes retain ID 0.
traversal_groups <- function(n, from, to, seeds) {
  neighbours <- split(to, factor(from, levels = seq_len(n)))
  groups <- integer(n)
  queue <- integer(n)
  id <- 0L
  for (seed in seeds) {
    if (groups[seed] != 0L) next
    id <- id + 1L
    groups[seed] <- id
    first <- last <- 1L
    queue[1L] <- seed
    while (first <= last) {
      adjacent <- neighbours[[queue[first]]]
      first <- first + 1L
      new <- unique(adjacent[groups[adjacent] == 0L])
      if (!length(new)) next
      groups[new] <- id
      queue[last + seq_along(new)] <- new
      last <- last + length(new)
    }
  }
  groups
}

report_final_topology <- function(solution) {
  topology <- get_topology(solution)
  components <- disconnected_components(topology)
  if (!length(components)) {
    message("The final topology is empty.")
    return(invisible(NULL))
  }

  details <- character()
  if (length(components) > 1L) {
    details <- sprintf("The final topology has %d disconnected components.", length(components))
    for (i in seq_along(components)) {
      component <- components[[i]]
      nodes <- live_nodes(component)$name
      if (!is.null(component$labels$nutrients)) {
        nutrients <- live_nodes(component, "nutrients")$name
        if (length(nutrients)) nodes <- c(nodes, sprintf("%s (nutrient)", nutrients))
      }
      details <- c(details, sprintf("Component %d contains %s.", i, paste(nodes, collapse = ", ")))
    }
  }
  isolated <- isolated_producers(topology)$name
  starving <- starving_consumers(topology)$name
  if (length(isolated)) {
    details <- c(details, sprintf("Isolated producers include %s.", paste(isolated, collapse = ", ")))
  }
  if (length(starving)) {
    details <- c(details, sprintf("Starving consumers include %s.", paste(starving, collapse = ", ")))
  }
  if (length(details)) message(paste(details, collapse = "\n"))
  invisible(NULL)
}
