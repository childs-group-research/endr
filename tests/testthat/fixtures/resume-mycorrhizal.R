args <- commandArgs(TRUE)
.libPaths(args[-(1:3)])
if (file.exists(file.path(args[3], "Meta", "package.rds"))) {
  library(endr, lib.loc = dirname(args[3]))
} else {
  pkgload::load_all(args[3], helpers = FALSE)
}
model <- readRDS(args[1])
run <- simulate_model(model, 1, c(0, .1), nutrients = 1, fungi = .3, show_degenerated = FALSE)
saveRDS(list(data = as.data.frame(run), calls = run$native_calls, backend = backend_info(run)), args[2])
