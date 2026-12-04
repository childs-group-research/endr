#' Specify non-trophic interactions
#'
#' A layer link runs from the species exerting the effect (row) to the
#' species receiving it (column). Competition for space links two producers.
#' Facilitation targets producers. Interference links consumers sharing at
#' least one prey. Refuge providers are producers, and their recipients are
#' prey. All four layers exclude self-links.
#'
#' A full layer can embed its components or refer to independent declarations.
#' Supply an explicit `NULL` for a field to get that component from a separate
#' declaration. The automatic model selects classic feeding and logistic
#' growth when given a full layer, including a layer with zero links.
#'
#' Facilitation adjusts the recipient producer's intrinsic growth rate before
#' logistic crowding. Competition adjusts net production after metabolic losses
#' and before predation and background mortality. The default competition
#' function reduces positive net production to a minimum of zero and leaves
#' negative net production unchanged. Custom functions receive the original
#' quantity and the intensity-weighted sum of incoming actor biomasses.
#'
#' In classic feeding, interference from other consumers adds to the
#' recipient's feeding denominator before multiplication by its body mass.
#' Refuge changes each positive attack rate in both the intake numerator
#' and the shared handling denominator. Its default divides the attack rate
#' by one plus the incoming refuge effect on the prey. Zero baseline attack
#' rates stay zero for every input format. Zero refuge intensity or an empty
#' refuge topology bypasses the function entirely.
#'
#' @param ... For a full layer, supply `topology` as an actor-by-recipient
#'   binary matrix, a named adjacency list, a table of `from` and `to`
#'   endpoints, or a matching topology blueprint. For a separate component,
#'   supply the layer name (`"competition"`, `"facilitation"`, `"interference"`,
#'   or `"refuge"`), followed by `topology` or `value` as appropriate.
#'   The standalone functional form defaults to `value = "default"`.
#'   An unnamed leading model specification appends the component.
#' @param n_links A nonnegative whole number of directed links to draw at
#'   build time. Omit `topology` entirely when supplying a random target.
#'   Use exactly one of `n_links` and `connectance`.
#' @param connectance A fraction between zero and one of the eligible links
#'   to draw. Directed draws use the rounded number of directed links.
#'   Symmetric draws round the number of unordered pairs and add both arrows.
#' @param symmetric One logical value for a random draw. The default is
#'   `TRUE` for competition and interference, and `FALSE` for facilitation
#'   and refuge. Directed draws work with any eligibility mask. Symmetric
#'   draws sample only pairs eligible in both directions. With `P` such pairs,
#'   the maximum directed link count is `2 * P`. An explicit symmetric count
#'   must be even. Symmetric connectance is the fraction of those pairs.
#' @param intensity One finite nonnegative scalar or a matching intensity
#'   blueprint. The intensity multiplies the summed biomass of the actors
#'   targeting each recipient.
#' @param functional_form The string `"default"`, a matching functional-form
#'   blueprint, or a function taking the original quantity and the incoming
#'   effect and returning one finite number. Interference uses a fixed additive
#'   effect. For the other layers, supply this option by its full name. If
#'   a primitive such as `sqrt` cannot accept both inputs, the simulation
#'   reports the layer and recipient species when it evaluates the effect.
#' @return A component blueprint, or the updated specification in a pipe.
#' @examples
#' web <- food_web(list(snail = "kelp", urchin = c("kelp", "eelgrass")))
#' layer <- refuge_layer(list(eelgrass = "kelp"), intensity = 0.25)
#' model <- build_model(default_model(web, layer))
#' has_component(model, "refuge_layer")
#' sampled <- build_model(default_model(web, competition_layer(n_links = 2)), seed = 41)
#' sum(layer_links(sampled, "competition"))
#' @name nontrophic_layer_components
NULL

#' @rdname nontrophic_layer_components
#' @export
competition_layer <- function(..., n_links = NULL, connectance = NULL, symmetric = NULL,
                              intensity = 1, functional_form = "default") {
  layer_composite_call("competition", list(...), n_links, connectance, symmetric, intensity, functional_form)
}

#' @rdname nontrophic_layer_components
#' @export
facilitation_layer <- function(..., n_links = NULL, connectance = NULL, symmetric = NULL,
                               intensity = 1, functional_form = "default") {
  layer_composite_call("facilitation", list(...), n_links, connectance, symmetric, intensity, functional_form)
}

#' @rdname nontrophic_layer_components
#' @export
interference_layer <- function(..., n_links = NULL, connectance = NULL, symmetric = NULL, intensity = 1) {
  layer_composite_call("interference", list(...), n_links, connectance, symmetric, intensity)
}

#' @rdname nontrophic_layer_components
#' @export
refuge_layer <- function(..., n_links = NULL, connectance = NULL, symmetric = NULL,
                         intensity = 1, functional_form = "default") {
  layer_composite_call("refuge", list(...), n_links, connectance, symmetric, intensity, functional_form)
}

#' @rdname nontrophic_layer_components
#' @export
layer_topology <- function(..., n_links = NULL, connectance = NULL, symmetric = NULL) {
  component_call(function(layer, topology = NULL) {
    choose_layer_topology(layer, topology, missing(topology), n_links, connectance, symmetric)
  }, list(...))
}

#' @rdname nontrophic_layer_components
#' @export
layer_intensity <- function(...) {
  component_call(layer_intensity_recipe, list(...))
}

#' @rdname nontrophic_layer_components
#' @export
layer_functional_form <- function(...) {
  component_call(layer_functional_form_recipe, list(...))
}

#' Bundle non-trophic layers
#'
#' @param ... Full layer blueprints or named lists of arguments for the
#'   corresponding layer constructors. Use the exact names `competition`,
#'   `facilitation`, `interference`, and `refuge`. A blueprint can be
#'   unnamed or named for its own layer. Specify each layer at most once.
#' @return A component bundle with the layers in input order. With no
#'   arguments, the bundle is empty.
#' @seealso [competition_layer()], [facilitation_layer()], [interference_layer()],
#'   [refuge_layer()], [add_components()]
#' @examples
#' web <- food_web(list(snail = "kelp", urchin = c("eelgrass", "kelp")))
#' layers <- nontrophic_layers(
#'   facilitation_layer(list(snail = "kelp")),
#'   refuge = list(topology = list(eelgrass = "kelp"), intensity = 0.25)
#' )
#' model <- build_model(default_model(web, layers))
#' has_component(model, "refuge_layer")
#' @export
nontrophic_layers <- function(...) {
  inputs <- list(...)
  labels <- names(inputs)
  if (is.null(labels)) labels <- rep("", length(inputs))
  roots <- vector("list", length(inputs))
  for (i in seq_along(inputs)) {
    value <- inputs[[i]]
    layer <- labels[[i]]
    if (is.na(layer) || (nzchar(layer) && !layer %in% layer_names)) {
      end_abort(sprintf("Unknown layer name at argument %d.", i))
    }
    if (inherits(value, "end_blueprint")) {
      if (!value$id %in% layer_ids) end_abort("Supply a full non-trophic layer blueprint.", id = value$id)
      if (nzchar(layer) && value$id != paste0(layer, "_layer")) {
        end_abort(sprintf("The %s argument received a %s blueprint.", layer, value$id), id = value$id)
      }
      roots[[i]] <- value
    } else {
      if (!nzchar(layer) || !is.list(value) || is.object(value) || !is.null(dim(value))) {
        end_abort("Supply a full layer blueprint or a layer name with a named list of settings.")
      }
      id <- paste0(layer, "_layer")
      make <- get(id, envir = environment(nontrophic_layers), inherits = FALSE)
      fields <- names(value)
      allowed <- c("topology", setdiff(names(formals(make)), "..."))
      if (length(value) && (is.null(fields) || anyNA(fields) || anyDuplicated(fields) ||
                            any(!fields %in% allowed))) {
        end_abort(sprintf("Supply each %s setting once using its exact name.", layer), id = id)
      }
      roots[[i]] <- do.call(make, value, quote = TRUE)
    }
  }
  ids <- vapply(roots, `[[`, character(1), "id")
  repeated <- anyDuplicated(ids)
  if (repeated) end_abort(sprintf("Repeated layer: %s.", ids[[repeated]]), id = ids[[repeated]])
  structure(list(roots = roots), class = c("end_bundle", "end_composable"))
}

check_layer_name <- function(layer) {
  if (!is.character(layer) || length(layer) != 1L || !is.null(attributes(layer)) ||
      is.na(layer) || !layer %in% layer_names) {
    end_abort("Supply one exact layer name: competition, facilitation, interference or refuge.")
  }
}

layer_composite_call <- function(layer, inputs, n_links, connectance, symmetric, intensity,
                                 functional_form = NULL) {
  component_call(function(topology = NULL) {
    child <- choose_layer_topology(layer, topology, missing(topology), n_links, connectance,
                                   symmetric, embedded = TRUE)
    layer_composite_recipe(layer, child, intensity, functional_form)
  }, inputs)
}

choose_layer_topology <- function(layer, topology, omitted, n_links, connectance, symmetric,
                                  embedded = FALSE) {
  check_layer_name(layer)
  id <- paste0(layer, "_topology")
  if (!omitted) {
    if (!is.null(n_links) || !is.null(connectance) || !is.null(symmetric)) {
      end_abort("Omit topology when supplying random layer options.", id = id)
    }
    if (embedded && (is.null(topology) || inherits(topology, "end_blueprint"))) return(topology)
    return(layer_topology_recipe(layer, topology))
  }
  if (is.null(n_links) == is.null(connectance)) {
    end_abort("Supply a topology or exactly one of n_links and connectance.", id = id)
  }
  if (is.null(symmetric)) {
    symmetric <- layer %in% c("competition", "interference")
  } else {
    symmetric <- with_layer_topology_diagnostics(web_flag(symmetric, "symmetric"), id)
  }
  if (!is.null(n_links)) {
    variant <- "n_links"
    target <- with_layer_topology_diagnostics(web_scalar(n_links, variant, whole = TRUE), id)
    if (symmetric && target %% 2L != 0L) end_abort("A symmetric draw needs an even n_links.", id = id)
  } else {
    variant <- "connectance"
    target <- with_layer_topology_diagnostics(web_scalar(connectance, variant), id)
    if (target > 1) end_abort("Layer connectance must lie between zero and one.", id = id)
  }
  new_blueprint(id, variant, list(target = target, symmetric = symmetric))
}

layer_composite_recipe <- function(layer, topology, intensity, functional_form = NULL) {
  id <- paste0(layer, "_layer")
  children <- list(topology = topology, intensity = intensity)
  if (layer != "interference") children["functional_form"] <- list(functional_form)
  for (field in layer_fields(layer)) {
    child <- children[[field]]
    if (is.null(child)) next
    if (inherits(child, "end_blueprint")) {
      expected <- paste(layer, field, sep = "_")
      if (child$id != expected) end_abort(sprintf("Expected %s in %s.", expected, id), id = id)
    } else {
      make <- switch(field, intensity = layer_intensity_recipe,
                     functional_form = layer_functional_form_recipe)
      children[[field]] <- make(layer, child)
    }
  }
  new_blueprint(id, "composite", children)
}

layer_topology_recipe <- function(layer, topology) {
  id <- paste0(layer, "_topology")
  if (is.data.frame(topology)) {
    if (sum(names(topology) %in% "from") != 1L || sum(names(topology) %in% "to") != 1L) {
      end_abort(sprintf("%s requires exactly one from and one to column.", id), id = id)
    }
    topology <- topology[c("from", "to")]
    names(topology) <- c("consumer", "resource")
  } else if (inherits(topology, "end_composable") ||
             !(is.matrix(topology) || inherits(topology, "Matrix") || is.list(topology))) {
    end_abort(sprintf("Supply a binary matrix, from/to table or named adjacency list for %s.", id), id = id)
  }
  bp <- with_layer_topology_diagnostics(food_web_recipe(topology), id)
  new_blueprint(id, bp$variant, bp$value)
}

with_layer_topology_diagnostics <- function(expr, id) {
  tryCatch(expr, end_input_error = function(e) {
    detail <- sub("food[- ]web|feeding", "layer", conditionMessage(e), ignore.case = TRUE)
    detail <- sub("consumers and resources", "actors and recipients", detail, fixed = TRUE)
    detail <- sub("consumer names", "actor names", detail, fixed = TRUE)
    detail <- sub("Adjacency-list resources", "Adjacency-list recipients", detail, fixed = TRUE)
    e$message <- paste0(id, ": ", sub(" consumes ", " targets ", detail, fixed = TRUE))
    e$id <- id
    stop(e)
  })
}

layer_intensity_recipe <- function(layer, value) {
  check_layer_name(layer)
  rate_recipe(paste0(layer, "_intensity"), value, scalar = TRUE)
}

default_layer_functions <- list(
  competition = function(x, dx) if (x < 0) x else max(0, x * (1 - dx)),
  facilitation = function(x, dx) x * (1 + dx),
  refuge = function(x, dx) x / (1 + dx)
)

layer_functional_form_recipe <- function(layer, value = "default") {
  check_layer_name(layer)
  id <- paste0(layer, "_functional_form")
  if (layer == "interference") end_abort("Interference has a fixed additive effect.", id = id)
  if (identical(value, "default")) return(new_blueprint(id, "default", default_layer_functions[[layer]]))
  if (!is.function(value)) end_abort(sprintf("Supply a function or \"default\" for %s.", id), id = id)
  if (!is.primitive(value)) {
    matched <- tryCatch(match.call(value, quote(f(1, 1))), error = function(e) NULL)
    args <- formals(value)
    required <- names(args)[vapply(args, identical, logical(1), quote(expr = ))]
    if (is.null(matched) || !all(setdiff(required, "...") %in% names(matched))) {
      end_abort(sprintf("%s needs a function callable with two positional arguments.", id), id = id)
    }
  }
  new_blueprint(id, "function", value)
}
