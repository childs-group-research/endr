#' Weight fungal payments by relief of host limitation
#'
#' @param ... `strength` lies between zero and one inclusive. `min_benefit` is an explicit
#'   positive minimum improvement in the limiting growth factor. Each takes a
#'   scalar or a complete vector by producer. Zero strength funds demand,
#'   intermediate strengths discount lower benefits, and strength one funds
#'   the best qualifying partners in proportion to demand. A model
#'   specification may precede the two arguments in a pipe.
#' @return A component blueprint or an extended specification.
#' @seealso [mycorrhizal_intake()]
#' @export
host_selectivity <- function(...) {
  component_call(function(strength, min_benefit) {
    id <- "host_selectivity"
    if (missing(strength) || missing(min_benefit)) end_abort("Supply strength and min_benefit.", id = id)
    s <- rate_recipe(id, strength, upper = 1)
    d <- rate_recipe(id, min_benefit)
    if (any(d$value <= 0)) end_abort("Minimum benefit must be positive.", id = id)
    new_blueprint(id, "benefit", list(strength = s, min_benefit = d))
  }, list(...))
}

accepted_demand <- function(m, half, root, fungal, available, limitation, demand) {
  select <- m$selectivity
  benefit <- numeric(length(demand))
  accepted <- demand
  for (i in which(select$strength > 0)) {
    partners <- m$partners[[i]]
    active <- partners[demand[partners] > 0]
    required <- which(m$required[i, ])
    for (f in active) {
      remaining <- available[i, required] - fungal[f, required]
      dominant <- required[fungal[f, required] > available[i, required] / 2]
      for (k in dominant) {
        remaining[match(k, required)] <- root[i, k] + sum(fungal[partners[partners != f], k])
      }
      without <- min(remaining / (remaining + half[i, required]))
      benefit[f] <- max(0, limitation[i] - without)
    }
    best <- max(select$min_benefit[i], benefit[active])
    s <- select$strength[i]
    fraction <- if (s == 1) as.double(benefit[active] == best) else
      exp((-s / (1 - s)) * (best - benefit[active]))
    accepted[active] <- demand[active] * fraction
  }
  list(demand = accepted, benefit = benefit)
}
