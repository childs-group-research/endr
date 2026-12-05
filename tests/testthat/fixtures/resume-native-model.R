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
saveRDS(list(biomass = biomass_matrix(run), web = get_model(run)$trophic$matrix,
             layer = layer_links(get_model(run), "facilitation")), args[2L])
