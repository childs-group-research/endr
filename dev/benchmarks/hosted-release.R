# Run on the existing check matrix while verifying the compiled backend release.
args <- commandArgs(trailingOnly = TRUE)
check <- normalizePath(args[1L], mustWork = TRUE)
out <- "platform-evidence"
dir.create(out, showWarnings = FALSE)
.libPaths(c(check, .libPaths()))
library(endr, lib.loc = check)

symbols <- c("endr_rhs", "endr_root_lsodar", "endr_root_radau")
arity <- vapply(symbols, function(name) getNativeSymbolInfo(name, PACKAGE = "endr")$numParameters,
                integer(1))
stopifnot(identical(unname(arity), c(6L, 7L, 5L)))
spec <- default_model(species("plant"), food_web(matrix(FALSE, 1, 1)),
                      growth_rate(0), metabolism(0), mortality(1))
crossings <- lapply(c("lsodar", "radau"), function(method) {
  fit <- simulate_model(spec, 1, 0:2, solver = solver_control(method = method),
                        extinction = extinction_control(0.5), show_degenerated = FALSE)
  log <- extinctions(fit)
  info <- backend_info(fit)
  stopifnot(identical(info$adapter, "native"), all(fit$native_calls > 0),
            identical(log$cause, "threshold"), abs(log$time - log(2)) <= 1e-7,
            identical(unname(biomass_matrix(fit)[, 1]), c(1, 0, 0)))
  data.frame(method, adapter = info$adapter, kernel = info$effective,
             rhs_arity = arity[[1L]], root_arity = arity[[paste0("endr_root_", method)]],
             time = log$time, rhs_calls = fit$native_calls[["rhs"]], root_calls = fit$native_calls[["root"]])
})
write.table(do.call(rbind, crossings), file.path(out, "crossings.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

check_log <- readLines(file.path(check, "00check.log"), warn = FALSE)
test_log <- readLines(file.path(check, "tests", "testthat.Rout"), warn = FALSE)
test_summary <- grep("FAIL.*WARN.*SKIP.*PASS", test_log, value = TRUE)
stopifnot(length(test_summary) > 0L)
cpu <- switch(Sys.info()[["sysname"]],
              Darwin = system2("sysctl", c("-n", "machdep.cpu.brand_string"), stdout = TRUE),
              Linux = sub("^model name\\s*:\\s*", "", grep("^model name", readLines("/proc/cpuinfo"),
                                                            value = TRUE)[1L]),
              Sys.getenv("PROCESSOR_IDENTIFIER"))
writeLines(c(R.version.string, paste("deSolve", packageVersion("deSolve")), Sys.info()[["machine"]],
             cpu, paste(parallel::detectCores(), "logical CPUs"), paste("runner image", Sys.getenv("ImageVersion")),
             grep("used C\\+\\+ compiler|Status:| WARN(ING)?$| NOTE$| ERROR$", check_log, value = TRUE),
             tail(test_summary, 1L)), file.path(out, "check.txt"))
stopifnot(file.copy(file.path(check, "00check.log"), file.path(out, "00check.log")))
print(do.call(rbind, crossings))

if (identical(args[2L], "release")) {
  root <- tempfile("endr-reference-")
  source_dir <- file.path(root, "source")
  reference_lib <- file.path(root, "library")
  dir.create(source_dir, recursive = TRUE)
  dir.create(reference_lib)
  archive <- file.path(root, "reference.tar")
  stopifnot(system2("git", c("archive", "-o", shQuote(archive),
                             "6eeb68aa2e077d9c2c069495defa33c44fc0f984",
                             "DESCRIPTION", "LICENSE", "NAMESPACE", "R", "man")) == 0L)
  utils::untar(archive, exdir = source_dir)
  install.packages(source_dir, lib = reference_lib, repos = NULL, type = "source")
  stopifnot(file.exists(file.path(reference_lib, "endr", "Meta", "package.rds")))
  source("dev/benchmarks/compiled-backends.R")
  results <- file.path(out, "study")
  run_study(c(reference_lib, results, "^linear-diag-128-pct(08|12)-41081|^linear-dense_comp-512-pct08-41081"))
  stopifnot(nrow(read.delim(file.path(results, "comparisons.tsv"))) == 6L)
}
