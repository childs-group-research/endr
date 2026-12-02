# Keep variants distinct even when their realized values happen to agree.
recipe_key <- function(bp, labels) {
  value <- bp$value
  if (bp$variant == "composite") {
    value <- lapply(value, function(child) if (!is.null(child)) recipe_key(child, labels))
  } else if (bp$variant == "matrix") {
    rows <- rownames(value)
    if (!is.null(rows)) {
      order <- if (setequal(rows, labels)) labels else sort(rows, method = "radix")
      value <- value[order, order, drop = FALSE]
    } else if (nrow(value) == length(labels)) {
      dimnames(value) <- list(labels, labels)
    }
    # Sparse matrix classes may carry different cached factorizations.
    value <- list(dims = dim(value), axes = dimnames(value), entries = Matrix::summary(value))
  } else if (bp$variant == "edges") {
    rows <- order(value$consumer, value$resource, method = "radix")
    isolates <- setdiff(attr(value, "listed_species"), c(value$consumer, value$resource))
    value <- list(columns = lapply(value, `[`, rows),
                  isolates = sort(as.character(isolates), method = "radix"))
  } else if (bp$variant == "map") {
    value <- value[order(names(value), method = "radix")]
  }
  list(id = bp$id, variant = bp$variant, value = value)
}

validate_declarations <- function(entries, labels) {
  ids <- vapply(entries, function(entry) entry$blueprint$id, character(1))
  laws <- intersect(ids, names(law_families))
  families <- component_slots(laws)
  if (anyDuplicated(families)) {
    family <- families[anyDuplicated(families)]
    alternatives <- laws[families == family][1:2]
    paths <- vapply(entries[match(alternatives, ids)], `[[`, character(1), "path")
    end_abort(sprintf("%s at %s and %s at %s both supply %s.", alternatives[1L],
                      paths[1L], alternatives[2L], paths[2L], family),
              "end_component_conflict", id = alternatives, path = paths)
  }
  for (id in unique(ids[duplicated(ids)])) {
    group <- entries[ids == id]
    first <- group[[1L]]
    expected <- recipe_key(first$blueprint, labels)
    for (other in group[-1L]) {
      if (!identical(expected, recipe_key(other$blueprint, labels))) {
        pair <- c(first$path, other$path)
        end_abort(sprintf("Conflicting %s declarations at %s and %s.", id, pair[1L], pair[2L]),
                  "end_component_conflict", id = rep(id, 2L), path = pair)
      }
    }
  }
}

#' Inspect component declarations and resolved providers
#'
#' @param x A blueprint, bundle, model specification or built model.
#' @return A data frame with one row per provider path. The columns give the
#'   component ID, family, recipe variant, origin and path. A built model
#'   includes implied components, policy defaults and dependencies added on
#'   demand. Equal declarations retain all their paths.
#' @examples
#' components(default_model(mortality(0)))
#' @export
components <- function(x) {
  if (missing(x)) end_abort("Supply a specification, component recipe, bundle or model.")
  if (inherits(x, "end_model")) {
    records <- x[["records"]]
    ids <- rep(names(records$paths), lengths(records$paths))
    paths <- as.character(unlist(records$paths, use.names = FALSE))
    origins <- as.character(unlist(records$origins, use.names = FALSE))
    order <- match(c(records$declared_paths, setdiff(paths, records$declared_paths)), paths)
    paths <- paths[order]
    ids <- ids[order]
    origins <- origins[order]
    blueprints <- records$recipes[ids]
  } else {
    roots <- if (inherits(x, "end_spec")) x$roots else component_roots(x)
    entries <- collect_recipes(roots)$entries
    blueprints <- lapply(entries, `[[`, "blueprint")
    ids <- vapply(blueprints, `[[`, character(1), "id")
    paths <- vapply(entries, `[[`, character(1), "path")
    origins <- vapply(entries, `[[`, character(1), "origin")
  }
  ids <- as.character(ids)
  variants <- vapply(blueprints, `[[`, character(1), "variant", USE.NAMES = FALSE)
  data.frame(id = ids, family = component_slots(ids), variant = variants,
             origin = origins, path = paths)
}
