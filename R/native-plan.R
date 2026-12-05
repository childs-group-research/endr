custom_layer_forms <- function(plan) {
  forms <- intersect(names(plan$layers), names(default_layer_functions))
  forms[!vapply(forms, function(name) {
    identical(plan$layers[[name]]$functional_form, default_layer_functions[[name]])
  }, logical(1))]
}

prepare_native_cache <- function(plan) {
  if (!length(plan$labels) || length(custom_layer_forms(plan))) return(NULL)
  ready <- tryCatch({ check_biomass_plan(plan); TRUE }, end_input_error = function(e) FALSE)
  if (!ready) return(NULL)
  cache <- new.env(parent = emptyenv())
  cache$sparse <- make_native_plan(plan)
  cache
}

restore_native_model <- function(model) {
  plan <- model[["plan"]]
  if (is.null(plan$cache)) {
    # Models saved by the R-only package carry the realised coefficients.
    model[["plan"]][["cache"]] <- prepare_native_cache(plan)
  } else if (!.Call(C_endr_plan_alive, plan$cache$sparse)) {
    plan$cache$sparse <- make_native_plan(plan)
  }
  model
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

native_rates <- function(plan, state, live = rep(TRUE, length(plan$labels)), pointer = plan$cache$sparse) {
  values <- .Call(C_endr_rates, pointer, as.double(state), live)
  stats::setNames(values, c(plan$labels, plan$nutrient_labels))
}
