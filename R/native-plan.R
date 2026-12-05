custom_layer_forms <- function(plan) {
  forms <- intersect(names(plan$layers), names(default_layer_functions))
  forms[!vapply(forms, function(name) {
    identical(plan$layers[[name]]$functional_form, default_layer_functions[[name]])
  }, logical(1))]
}

check_backend_request <- function(request) {
  if (!is.character(request) || !is.null(dim(request)) || length(request) != 1L ||
      !request %in% c("auto", "grouped", "sparse", "dense")) {
    end_abort("Choose exactly one backend from 'auto', 'grouped', 'sparse' and 'dense'.")
  }
  unname(request)
}

backend_record <- function(requested, effective = NA_character_, density = NA_real_,
                           reason = NA_character_) {
  list(requested = requested, effective = effective, density = density, reason = reason)
}

select_backend <- function(plan, request) {
  custom <- custom_layer_forms(plan)
  logistic <- identical(plan$growth, "logistic_growth")
  supported_growth <- logistic || identical(plan$growth, "nutrient_intake")
  eligible <- character()
  if (supported_growth && !length(custom)) {
    eligible <- switch(plan$response,
      bioenergetic_response = c("grouped", "sparse"),
      linear_response = if (logistic && !length(plan$layers)) c("sparse", "dense") else "sparse",
      classic_response = "sparse", character())
  }
  if (request != "auto" && !request %in% eligible) {
    choices <- paste(c("auto", eligible), collapse = ", ")
    end_abort(sprintf("Backend '%s' is unavailable for %s with %s. Eligible choices are %s.",
                      request, plan$growth, plan$response, choices))
  }
  if (!length(eligible)) {
    reason <- if (length(custom)) paste("Custom R layer function in", paste(custom, collapse = ", "))
              else paste("R equations for", plan$growth, "with", plan$response)
    return(list(info = backend_record(request, "r", reason = reason), pointer = NULL))
  }
  # The signed coefficient builder makes the fixed linear density decision.
  kernel <- if (request != "auto" || "dense" %in% eligible) request else eligible[1L]
  cached <- plan$cache
  if (.Call(C_endr_plan_alive, cached$pointer) &&
      (identical(kernel, cached$info$effective) ||
       (kernel == "auto" && cached$info$requested == "auto" && is.na(cached$info$reason)))) {
    usage <- cached$info
    usage$requested <- request
    if (request != "auto") usage$reason <- NA_character_
    return(list(info = usage, pointer = cached$pointer))
  }
  pointer <- make_native_plan(plan, kernel)
  if (is.null(pointer)) {
    reason <- "A signed logistic-linear coefficient exceeds the range of a double."
    if (request != "auto") {
      end_abort(sprintf("Backend '%s' is unavailable for %s with %s. %s Use backend = \"auto\".",
                        request, plan$growth, plan$response, reason))
    }
    return(list(info = backend_record(request, "r", reason = reason), pointer = NULL,
                notice = paste("Using the R backend.", reason)))
  }
  native <- .Call(C_endr_plan_info, pointer)
  list(info = backend_record(request, native$effective, native$density, native$reason), pointer = pointer)
}

prepare_model_backend <- function(model, request) {
  plan <- model[["plan"]]
  ready <- length(plan$labels) > 0L &&
    tryCatch({ check_biomass_plan(plan); TRUE }, end_input_error = function(e) FALSE)
  if (ready) {
    choice <- select_backend(plan, request)
    cache <- plan$cache
    if (is.null(cache)) cache <- new.env(parent = emptyenv())
    cache$pointer <- choice$pointer
    cache$info <- choice$info
    cache$notice <- choice$notice
    model[["plan"]][["cache"]] <- cache
  }
  model[["backend"]] <- if (ready) choice$info else
    backend_record(request, reason = "Pending simulation readiness.")
  model
}

restore_native_model <- function(model) {
  info <- model[["backend"]]
  if (is.null(info)) return(prepare_model_backend(model, "auto"))
  cache <- model[["plan"]]$cache
  if (is.null(cache) || (info$effective != "r" && !.Call(C_endr_plan_alive, cache$pointer))) {
    # An external pointer saved in an RDS loses its address in a fresh process.
    model <- prepare_model_backend(model, info$requested)
  }
  model
}

#' Inspect the derivative backend of a model or simulation
#'
#' Automatic selection uses grouped feeding for bioenergetic responses.
#' For logistic growth with fixed linear feeding it uses dense storage when the
#' original model has at least 128 species and at least 20 percent of the signed
#' interaction matrix is occupied. Other built-in combinations use sparse
#' storage. A custom active layer function runs through the R equations.
#' When a signed logistic-linear coefficient exceeds the range of a double,
#' automatic selection uses R and emits a console message with the reason.
#' An explicit sparse or dense request then raises an input error.
#'
#' Sparse is eligible for every native-capable built-in model. Grouped requires
#' bioenergetic feeding. Dense is eligible at any size for fixed logistic-linear
#' models with representable coefficients. Scheduled R interventions work with
#' each native kernel.
#'
#' @param x A built model or a solution from [simulate_model()].
#' @return A list with the requested and effective backend, signed matrix
#'   density when applicable and a reason for a fallback or pending choice.
#'   A model reports its build default and a solution reports its own run.
#'   A model awaiting simulation readiness has an `NA` effective backend.
#'   Solutions also report their deSolve callback adapter.
#' @examples
#' spec <- default_model(food_web(list(grazer = "alga")))
#' model <- build_model(spec, backend = "sparse")
#' backend_info(model)
#' run <- simulate_model(model, 0.2, 0:1, backend = "auto")
#' backend_info(run)
#' @export
backend_info <- function(x) {
  if (!missing(x) && inherits(x, "end_model")) {
    info <- x[["backend"]]
    if (is.null(info)) info <- prepare_model_backend(x, "auto")[["backend"]]
    return(info)
  }
  if (!missing(x) && inherits(x, "end_solution")) {
    info <- x[["backend"]]
    if (is.null(info)) info <- c(backend_record("auto", "r", reason = "Saved R simulation."),
                                 list(adapter = "r"))
    return(info)
  }
  end_abort("Supply a built model or a solution from simulate_model().")
}

make_native_plan <- function(plan, kernel = "sparse", dense_byte_limit = Inf) {
  # Edge coefficients already follow the realised (consumer, resource) coordinates.
  numeric_sparse <- function(x) methods::as(methods::as(x * 1, "generalMatrix"), "CsparseMatrix")
  crowding <- plan$parameters$producers_competition
  if (!is.null(crowding)) crowding <- numeric_sparse(crowding)
  exposure <- lapply(plan$layers, function(layer) {
    numeric_sparse(Matrix::t(layer$links) * layer$intensity)
  })
  .Call(C_endr_prepare, plan, crowding, exposure, kernel, dense_byte_limit)
}

native_rates <- function(plan, state, live = rep(TRUE, length(plan$labels)), pointer = plan$cache$pointer) {
  values <- .Call(C_endr_rates, pointer, as.double(state), live)
  stats::setNames(values, c(plan$labels, plan$nutrient_labels))
}
