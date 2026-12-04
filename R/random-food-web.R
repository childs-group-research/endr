#' Draw one niche or cascade food web
#'
#' The niche model assigns each consumer a feeding interval on a ranked niche
#' axis. The lowest-ranked species has no prey. The cascade model draws links
#' independently to lower-ranked species and always produces an acyclic web.
#' Sampling uses the current R random stream. A single draw can differ
#' from its requested connectance or link count. Use [food_web()] to request
#' a tolerance and reject unsuitable draws when building a model.
#'
#' @param ... In order, `n_species` (a positive whole number),
#'   `connectance = NULL` and `n_links = NULL`. Supply exactly one target.
#'   Target connectance is the target link count divided by `n_species^2`.
#'   Zero connectance returns a matrix of `FALSE` for either generator.
#'   Niche connectance must be below one half, and its `n_links` argument
#'   requires a positive count. Cascade connectance can be at most
#'   `(n_species - 1) / (2 * n_species)` and its count can be zero.
#' @return An unlabelled square logical matrix in decreasing rank order. Rows
#'   are consumers and columns are resources.
#' @examples
#' set.seed(19)
#' niche_model(8, connectance = 0.2)
#' cascade_model(8, n_links = 12)
#' @name random_food_web
NULL

#' @rdname random_food_web
#' @export
niche_model <- function(...) {
  single_random_web("niche", list(...))
}

#' @rdname random_food_web
#' @export
cascade_model <- function(...) {
  single_random_web("cascade", list(...))
}

single_random_web <- function(generator, args) {
  if (length(args) && inherits(args[[1L]], "end_spec")) {
    end_abort("A single draw takes a species count and one target.", id = "food_web")
  }
  component_call(function(n_species, connectance = NULL, n_links = NULL) {
    target <- random_web_target(generator, n_species, connectance, n_links)
    draw_random_web(generator, target$n_species, target$connectance)
  }, args)
}

draw_random_web <- function(generator, size, connectance) {
  web <- matrix(FALSE, size, size)
  # At zero connectance all niche feeding intervals have zero width.
  if (generator == "niche" && connectance == 0) return(web)
  ranks <- sort(stats::runif(size), decreasing = TRUE)
  if (generator == "cascade") {
    if (size == 1L) return(web)
    p <- 2 * connectance * size / (size - 1)
    for (consumer in seq_len(size)) {
      resources <- which(ranks < ranks[consumer])
      web[consumer, resources] <- stats::runif(length(resources)) < p
    }
  } else {
    ranges <- ranks * stats::rbeta(size, 1, 1 / (2 * connectance) - 1)
    centres <- stats::runif(size, ranges / 2, ranks)
    ranges[size] <- 0
    for (consumer in seq_len(size)) {
      half <- ranges[consumer] / 2
      web[consumer, ] <- centres[consumer] - half < ranks & ranks < centres[consumer] + half
    }
  }
  web
}

# Repeatedly remove all species with no remaining resources. Species on
# directed cycles, including single-species self-links, cannot be removed.
web_is_acyclic <- function(web) {
  remaining <- rowSums(web)
  basal <- which(remaining == 0)
  removed <- 0L
  while (length(basal)) {
    removed <- removed + length(basal)
    remaining[basal] <- -1
    remaining <- remaining - rowSums(web[, basal, drop = FALSE])
    basal <- which(remaining == 0)
  }
  removed == nrow(web)
}

web_is_connected <- function(web) {
  seen <- rep(FALSE, nrow(web))
  seen[1L] <- TRUE
  frontier <- 1L
  while (length(frontier)) {
    neighbours <- colSums(web[frontier, , drop = FALSE]) > 0 |
      rowSums(web[, frontier, drop = FALSE]) > 0
    frontier <- which(neighbours & !seen)
    seen[frontier] <- TRUE
  }
  all(seen)
}

sample_random_web <- function(bp, path) {
  v <- bp$value
  by_links <- !is.null(v$n_links)
  target_type <- if (by_links) "n_links" else "connectance"
  target <- v[[target_type]]
  tolerance <- if (by_links) v$tol_links else v$tol_connectance
  cells <- as.double(v$n_species)^2
  connectance <- if (by_links) target / cells else target
  for (i in seq_len(v$max_iterations)) {
    web <- draw_random_web(bp$variant, v$n_species, connectance)
    observed <- if (by_links) sum(web) else sum(web) / cells
    if (abs(observed - target) > tolerance) next
    if (v$reject_cycles && !web_is_acyclic(web)) next
    if (v$reject_if_disconnected && !web_is_connected(web)) next
    return(web)
  }
  end_abort(sprintf("The %s model exhausted %d draws for %s %s with tolerance %s.",
                    bp$variant, v$max_iterations, target_type, target, tolerance),
            "end_generation_error", id = bp$id, path = path, generator = bp$variant,
            target_type = target_type, target = target, tolerance = tolerance, attempts = v$max_iterations)
}
