# Constructors have already checked that values are finite, nonnegative and
# uniquely named where applicable. The assembled model supplies the index and
# the producer or consumer mask needed to validate their coordinates.
realise_node_values <- function(bp, labels, eligible, path, complete = FALSE) {
  value <- bp$value
  result <- stats::setNames(numeric(length(labels)), labels)
  if (bp$variant == "scalar") {
    result[eligible] <- value
    return(result)
  }

  if (bp$variant == "map") {
    keys <- names(value)
    positions <- match(keys, labels)
    if (anyNA(positions)) {
      unknown <- keys[is.na(positions)]
      end_abort(sprintf("%s refers to unknown species: %s.", bp$id, paste(unknown, collapse = ", ")),
                id = bp$id, path = path, species = unknown)
    }
    if (length(keys) < length(labels)) {
      if (complete) {
        absent <- setdiff(labels, keys)
        end_abort(sprintf("%s needs values for every species. Missing: %s.",
                          bp$id, paste(absent, collapse = ", ")),
                  id = bp$id, path = path, species = absent)
      }
      # A sparse map declares its listed coordinates, including explicit zeros.
      forbidden <- keys[!eligible[positions]]
      if (length(forbidden)) {
        end_abort(sprintf("%s lists species outside its eligible role: %s.",
                          bp$id, paste(forbidden, collapse = ", ")),
                  id = bp$id, path = path, species = forbidden)
      }
    }
    result[positions] <- value
  } else {
    if (length(value) != length(labels)) {
      end_abort(sprintf("%s needs %d species values in model order, but received %d.",
                        bp$id, length(labels), length(value)), id = bp$id, path = path)
    }
    result[] <- value
  }

  forbidden <- labels[!eligible & result != 0]
  if (length(forbidden)) {
    end_abort(sprintf("%s requires zero values outside its eligible role: %s.",
                      bp$id, paste(forbidden, collapse = ", ")),
              id = bp$id, path = path, species = forbidden)
  }
  result
}
