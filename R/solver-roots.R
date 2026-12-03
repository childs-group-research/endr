# deSolve's RADAU root detector applies an absolute test to its root values.
# Scale each signed distance by the local biomass change in one time unit:
# a slowly decaying 1e-12 species should not appear to be at zero merely
# because of its units. A positive denominator preserves the root location.
downward_root_values <- function(gap, slope, start_gap) {
  # A live species starts above threshold. Cap its scaling by the starting
  # gap so even a close first crossing starts with a distinguishable sign.
  scale <- pmin(abs(slope), start_gap)
  value <- gap / pmax(abs(gap), scale, .Machine$double.xmin)
  value[gap >= 0 & slope >= 0] <- 1
  unname(value)
}

root_time_roundoff <- function(time) {
  32 * .Machine$double.eps * max(1, abs(time))
}

segment_crossing <- function(active, threshold, state, slope, time, reported) {
  # Only falling species can cross from above. deSolve sometimes reports a
  # single index for two simultaneous crossings, and sometimes flags a second
  # nearby root. Compare local crossing times for all falling species.
  at <- active[slope[active] < 0]
  offset <- (threshold[at] - state[at]) / slope[at]
  roundoff <- root_time_roundoff(time)
  # The root time from RADAU's dense interpolant can have a residual of
  # approximately 1e-9 time units. This allowance validates the report.
  # Only floating-point roundoff is used to group roots, or to recognize
  # a crossing at an ordinarily completed final boundary.
  allowed <- if (reported) roundoff + 1e-8 else roundoff
  near <- which(abs(offset) <= allowed)
  if (!length(near)) return(list(indices = integer(), offset = 0))
  first <- near[which.min(offset[near])]
  tied <- near[abs(offset[near] - offset[first]) <= roundoff]
  list(indices = unname(at[tied]), offset = offset[first])
}
