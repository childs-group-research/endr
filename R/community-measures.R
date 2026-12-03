#' Measure biomass and diversity in a community
#'
#' Each observation is analysed separately. Richness counts species whose
#' biomass exceeds `threshold`. Persistence divides richness by the number
#' of species supplied, including extinct ones. Total biomass sums all
#' species. Shannon diversity is the effective number of species, given by
#' `exp(-sum(p * log(p)))` for the biomass shares of the retained species.
#'
#' @param x A numeric vector of species biomasses, a numeric matrix with
#'   one observation per row and one species per column, or a species-only
#'   solution. For a solution with dynamic nutrients, select its species
#'   explicitly using [biomass_matrix()]. All values must be finite and
#'   nonnegative.
#' @param threshold One finite nonnegative biomass cutoff. The strict
#'   comparison applies only to the analysis and leaves the run's extinction
#'   records unchanged.
#' @return One value per observation, in input order. Richness is integer.
#'   The other measures return doubles. Persistence returns `NA_real_` for
#'   zero input species. Shannon diversity currently requires at least one
#'   species above the cutoff in each observation.
#' @examples
#' community <- rbind(c(alga = 0.5, kelp = 0.5), c(alga = 0, kelp = 0.8))
#' richness(community)
#' persistence(community)
#' total_biomass(community)
#' shannon_diversity(community)
#' @name community_measures
NULL

community_matrix <- function(x) {
  if (missing(x)) end_abort("Supply species biomasses or a solution from simulate_model().")
  if (inherits(x, "end_solution")) {
    if (ncol(nutrient_matrix(x))) {
      end_abort("Select biomass_matrix(x) to measure species in a solution with dynamic nutrients.")
    }
    x <- biomass_matrix(x)
  }
  if (!is.numeric(x) || (!is.null(dim(x)) && !is.matrix(x)) ||
      any(!is.finite(x)) || any(x < 0)) {
    end_abort("Supply finite nonnegative biomasses as a numeric vector or an observation-by-species matrix.")
  }
  if (is.null(dim(x))) matrix(x, nrow = 1L) else x
}

check_biomass_cutoff <- function(threshold) {
  if (!is.numeric(threshold) || !is.null(dim(threshold)) || length(threshold) != 1L ||
      !is.finite(threshold) || threshold < 0) {
    end_abort("Supply one finite nonnegative biomass cutoff.")
  }
}

#' @rdname community_measures
#' @export
richness <- function(x, threshold = 0) {
  check_biomass_cutoff(threshold)
  as.integer(rowSums(community_matrix(x) > threshold))
}

#' @rdname community_measures
#' @export
persistence <- function(x, threshold = 0) {
  check_biomass_cutoff(threshold)
  values <- community_matrix(x)
  if (!ncol(values)) return(rep(NA_real_, nrow(values)))
  as.double(rowSums(values > threshold)) / ncol(values)
}

#' @rdname community_measures
#' @export
total_biomass <- function(x) {
  as.double(rowSums(community_matrix(x)))
}

#' @rdname community_measures
#' @export
shannon_diversity <- function(x, threshold = 0) {
  check_biomass_cutoff(threshold)
  values <- community_matrix(x)
  vapply(seq_len(nrow(values)), function(i) {
    row <- values[i, ]
    retained <- row[row > threshold]
    if (!length(retained)) {
      end_abort(sprintf("Shannon diversity for an empty retained community is awaiting a porting decision (observation %d).", i))
    }
    # Scaling before summation also works when the original biomass sum
    # exceeds the floating-point range. A vanishing share contributes zero.
    weights <- retained / max(retained)
    p <- weights / sum(weights)
    p <- p[p > 0]
    exp(-sum(p * log(p)))
  }, numeric(1))
}
