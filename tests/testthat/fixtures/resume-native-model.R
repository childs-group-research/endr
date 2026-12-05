# Run by the fresh-process RDS test with the same package and library paths.
args <- commandArgs(TRUE)
data <- readRDS(args[1L])
.libPaths(data$libraries)
if (file.exists(file.path(data$package, "Meta", "package.rds"))) {
  library(endr, lib.loc = dirname(data$package))
} else {
  pkgload::load_all(data$package, helpers = FALSE, quiet = TRUE)
}
set.seed(2026)
before <- .Random.seed
run <- simulate_model(data$model, 0.3, c(0, 0.1), show_degenerated = FALSE)
stopifnot(identical(.Random.seed, before), all(run$native_calls > 0))
saveRDS(list(biomass = biomass_matrix(run), web = get_model(run)$trophic$matrix,
             layer = layer_links(get_model(run), "facilitation")), args[2L])
