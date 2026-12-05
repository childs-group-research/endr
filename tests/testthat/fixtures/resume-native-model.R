# Run by the fresh-process RDS test with the same package and library paths.
args <- commandArgs(TRUE)
# Restore the package namespace before deserialising its built-in functions.
.libPaths(args[-(1:3)])
package <- args[3L]
if (file.exists(file.path(package, "Meta", "package.rds"))) {
  library(endr, lib.loc = dirname(package))
} else {
  pkgload::load_all(package, helpers = FALSE, quiet = TRUE)
}
model <- readRDS(args[1L])
set.seed(2026)
before <- .Random.seed
run <- simulate_model(model, 0.3, c(0, 0.1), show_degenerated = FALSE)
stopifnot(identical(.Random.seed, before), all(run$native_calls > 0))
symbols <- c("endr_rhs", "endr_root_lsodar", "endr_root_radau")
arity <- vapply(symbols, function(name) getNativeSymbolInfo(name, PACKAGE = "endr")$numParameters,
                integer(1))
decay <- default_model(species("plant"), food_web(matrix(FALSE, 1, 1)),
                       growth_rate(0), metabolism(0), mortality(1))
crossings <- lapply(c("lsodar", "radau"), function(method) {
  result <- simulate_model(decay, 1, 0:2, solver = solver_control(method = method),
                           extinction = extinction_control(0.5), show_degenerated = FALSE)
  stopifnot(identical(backend_info(result)$adapter, "native"), all(result$native_calls > 0),
            identical(extinctions(result)$cause, "threshold"),
            identical(unname(biomass_matrix(result)[, 1]), c(1, 0, 0)))
  extinctions(result)$time
})
saveRDS(list(biomass = biomass_matrix(run), web = get_model(run)$trophic$matrix,
             layer = layer_links(get_model(run), "facilitation"),
             arity = arity, crossings = unlist(crossings)), args[2L])
