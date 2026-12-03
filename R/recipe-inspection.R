#' Replace one explicitly declared component
#'
#' @param spec A manual or default model specification.
#' @param blueprint A single replacement blueprint. It matches the same
#'   component ID or another law in the same feeding or growth family.
#' @return A specification with the matching root replaced in its original
#'   position. Embedded children are owned by their parent. To change one,
#'   replace the parent. To change an automatic default, add a declaration.
#' @examples
#' original <- model_spec(species(c("alga", "grazer")), mortality(0))
#' branch <- replace_component(original, mortality(0.1))
#' build_model(branch)$mortality
#' @export
replace_component <- function(spec, blueprint) {
  if (missing(spec) || !inherits(spec, "end_spec")) end_abort("Supply a model specification.")
  if (missing(blueprint) || !inherits(blueprint, "end_blueprint")) {
    end_abort("Supply a single replacement blueprint.")
  }
  id <- blueprint$id
  roots <- vapply(spec$roots, `[[`, character(1), "id")
  slots <- component_slots(roots)
  hits <- which(slots == component_slots(id))
  if (length(hits) != 1L) {
    paths <- if (length(hits)) sprintf("roots[%d]", hits) else character()
    detail <- if (length(hits)) paste(paths, collapse = ", ") else "no matching root"
    end_abort(sprintf("Replacing %s requires one explicit root. Found %s.", id, detail),
              id = id, path = paths)
  }
  spec$roots[[hits]] <- blueprint
  spec
}

#' Recover the specification of a built model
#'
#' @param model A built model.
#' @param freeze_random One logical value. By default keep the realised food
#'   web and layer topologies fixed on replay, including topologies embedded
#'   inside a full layer. Set to `FALSE` to recover the original declarations.
#' @return An `end_spec` retaining the original assembly policy and explicit
#'   choices. Use [replace_component()] or [add_components()] to branch it.
#' @export
model_recipe <- function(model, freeze_random = TRUE) {
  if (missing(model) || !inherits(model, "end_model")) end_abort("Supply a built model.")
  if (!is.logical(freeze_random) || length(freeze_random) != 1L ||
      !is.null(dim(freeze_random)) || is.na(freeze_random)) {
    end_abort("freeze_random must be TRUE or FALSE.")
  }
  spec <- model[["recipe"]]
  if (!freeze_random) return(spec)
  freeze <- function(bp) {
    if (is_random_web(bp)) return(food_web(model$trophic$matrix))
    if (is_random_layer_topology(bp)) {
      layer <- sub("_topology$", "", bp$id)
      return(layer_topology(layer, layer_links(model, layer)))
    }
    if (bp$id %in% layer_ids && !is.null(bp$value$topology)) {
      bp$value$topology <- freeze(bp$value$topology)
    }
    bp
  }
  spec$roots <- lapply(spec$roots, freeze)
  spec
}

#' @export
print.end_composable <- function(x, ...) {
  kind <- if (inherits(x, "end_spec")) paste(x$policy, "model specification") else
    if (inherits(x, "end_bundle")) "component bundle" else "component blueprint"
  print_providers(x, kind)
}

#' @export
print.end_model <- function(x, ...) {
  print_providers(x, "built model")
}

print_providers <- function(x, kind) {
  providers <- components(x)
  cat(sprintf("endr %s (%d provider paths)\n", kind, nrow(providers)))
  if (nrow(providers)) {
    cat(sprintf("  %s  %s (%s, %s)\n", providers$path, providers$id,
                providers$variant, providers$origin), sep = "")
  }
  invisible(x)
}
