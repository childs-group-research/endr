# Run with installed native and pre-refactor R packages. See README.md in this directory.
library(endr)
source("dev/benchmarks/inputs.R")

study_cases <- function() {
  grid <- function(phase, model, variant, n, density, seed = 17011L,
                   method = "lsodar", workload = "ordinary") {
    expand.grid(phase = phase, model = model, variant = variant, n = n, density = density,
                seed = seed, method = method, workload = workload, stringsAsFactors = FALSE)
  }
  seeds <- c(17011L, 35023L, 68041L)
  primary <- c(bio = "default", linear = "diag", classic = "layers")
  sizes <- c(32L, 64L, 128L, 256L, 512L)
  densities <- c("sparse", "dense")
  cases <- list()
  for (model in names(primary)) {
    variant <- unname(primary[model])
    small <- if (model == "classic") 4L else c(2L, 4L)
    cases <- c(cases, list(grid("headline", model, variant, small, "small"),
                           grid("headline", model, variant, 10L, "small", seeds),
                           grid("headline", model, variant, sizes, densities, seeds)))
    for (size in c(10L, 256L)) {
      density <- if (size == 10L) "small" else densities
      cases <- c(cases, list(grid("solver", model, variant, size, density, method = "radau"),
                             grid("events", model, variant, size, density, workload = "removal"),
                             grid("events", model, variant, size, density, method = c("radau", "lsodar"),
                                  workload = "crossing")))
    }
  }
  for (size in c(10L, 256L)) {
    density <- if (size == 10L) "small" else densities
    cases <- c(cases, list(grid("diet", "bio", c("weights", "hill"), size, density),
                           grid("crowding", "linear", "dense_comp", size, density),
                           grid("layers", "classic", "off", size, density),
                           grid("nutrients", "nutrient", c("p2", "p16"), size, density, seeds)))
  }
  cases <- c(cases, list(grid("density", "linear", c("diag", "dense_comp"),
                              c(128L, 256L, 512L), c("pct04", "pct08", "pct12"), c(41081L, 59009L)),
                         grid("density", "linear", c("diag", "dense_comp"),
                              64L, c("pct08", "pct12"), c(41081L, 59009L))))
  cases <- do.call(rbind, cases)
  cases$id <- do.call(paste, c(cases[-1L], sep = "-"))
  stopifnot(!anyDuplicated(cases$id))
  cases
}

read_input <- function(case, archives) {
  stem <- with(case, paste(model, variant, n, density, seed, sep = "-"))
  entry <- paste0("inputs/", stem, ".rds")
  for (archive in names(archives)) {
    if (entry %in% archives[[archive]]) {
      con <- gzcon(unz(archive, entry, "rb"))
      on.exit(close(con))
      return(readRDS(con))
    }
  }
  with(case, study_input(n, density, seed, model, variant))
}

# Measure only the full public call. Suppressed messages are still constructed.
timed_solve <- function(input, controls, backend = NULL) {
  args <- c(list(model = input), controls)
  if (!is.null(backend)) args$backend <- backend
  start <- as.numeric(Sys.time())
  run <- suppressMessages(do.call(simulate_model, args))
  ms <- 1000 * (as.numeric(Sys.time()) - start)
  stopifnot(is.finite(ms), ms > 0)
  list(run = run, ms = ms)
}

observations <- function(run) {
  list(time = run$time, status = run$status, states = cbind(biomass_matrix(run), nutrient_matrix(run)),
       log = extinctions(run))
}

compare_run <- function(run, expected) {
  actual <- observations(run)
  keys <- c("index", "species", "cause")
  stopifnot(identical(actual$time, expected$time), identical(actual$status, expected$status),
            identical(dimnames(actual$states), dimnames(expected$states)),
            identical(actual$log[keys], expected$log[keys]))
  state_error <- max(abs(actual$states - expected$states) / (1e-8 + 1e-6 * abs(expected$states)))
  event_error <- max(c(0, abs(actual$log$time - expected$log$time)))
  if (!is.finite(state_error) || state_error > 1 || !is.finite(event_error) || event_error > 1e-7)
    stop(sprintf("State error %.9g times the bound, maximum extinction time error %.9g.", state_error, event_error))
  c(state_scaled = state_error, event_abs = event_error)
}

# Only the reference process loads the R-only build. No IPC cost enters the timer.
warm_reference <- function(d, controls, workload) {
  model <- build_model(d$spec)
  built <- timed_solve(model, controls)$run
  expected <- observations(built)
  stopifnot(identical(expected$status, "completed"), identical(expected$time, controls$times))
  log <- expected$log
  if (workload != "ordinary")
    stopifnot(any(log$index == d$n & log$cause == "intervention" & log$time == 7.375))
  if (workload == "crossing")
    stopifnot(any(log$index == d$first_producer & log$cause == "threshold"))
  compare_run(timed_solve(d$spec, controls)$run, expected)
  reference_case <<- list(spec = d$spec, model = model, controls = controls, expected = expected)
  expected
}

time_reference <- function(mode) {
  input <- if (mode == "first") reference_case$spec else reference_case$model
  result <- timed_solve(input, reference_case$controls)
  compare_run(result$run, reference_case$expected)
  result$ms
}

# Trace an untimed, separately installed worker. Each clock covers its named R call.
profile_setup <- function() {
  clocks <- new.env(parent = emptyenv())
  options(endr.benchmark.clocks = clocks)
  for (name in c("build_model", "web_trophic_levels", "make_native_plan", "integrate_states",
                 "report_final_topology")) {
    finish <- substitute(assign(KEY, 1000 * (as.numeric(Sys.time()) - benchmark_start),
                                envir = getOption("endr.benchmark.clocks")), list(KEY = name))
    suppressMessages(trace(name, where = asNamespace("endr"), print = FALSE,
                           tracer = quote(benchmark_start <- as.numeric(Sys.time())), exit = finish))
  }
}

profile_candidate <- function(spec, controls, key) {
  invisible(timed_solve(spec, controls, key))
  clocks <- getOption("endr.benchmark.clocks")
  for (name in ls(clocks)) clocks[[name]] <- 0
  result <- timed_solve(spec, controls, key)
  model <- get_model(result$run)
  bytes <- .Call(getNativeSymbolInfo("endr_plan_bytes", PACKAGE = "endr"),
                 model[["plan"]]$cache$pointer)
  # The enclosing build time includes preparation. Output includes input validation,
  # matrix projections and reporting, measured as the residual of this same call.
  data.frame(candidate = key, build_r_ms = clocks$build_model - clocks$make_native_plan,
             trophic_ms = if (is.null(clocks$web_trophic_levels)) 0 else clocks$web_trophic_levels,
             prepare_ms = clocks$make_native_plan, plan_bytes = bytes,
             integrate_ms = clocks$integrate_states, topology_ms = clocks$report_final_topology,
             output_ms = result$ms - clocks$build_model - clocks$integrate_states,
             rhs_calls = result$run$native_calls[["rhs"]], root_calls = result$run$native_calls[["root"]])
}

start_worker <- function(lib) {
  library_paths <- c(normalizePath(lib, mustWork = TRUE), .libPaths())
  worker <- callr::r_session$new(options = callr::r_session_options(libpath = library_paths))
  worker$run(function(path) { source(path, local = .GlobalEnv); TRUE },
             args = list(normalizePath("dev/benchmarks/compiled-backends.R")))
  worker
}

measure_case <- function(case, archives, ref, profiler, blocks) {
  d <- read_input(case, archives)
  candidates <- switch(case$model, bio = c("grouped", "sparse"), nutrient = c("grouped", "sparse"),
                       linear = c("sparse", "dense"), classic = "sparse")
  keys <- c("auto", candidates)
  models <- setNames(lapply(keys, function(key) build_model(d$spec, backend = key)), keys)
  d$first_producer <- unname(models$auto[["plan"]]$producer[1L])
  controls <- study_arguments(d, case$method, case$workload)
  expected <- ref$run(function(d, controls, workload) warm_reference(d, controls, workload),
                      args = list(d, controls, case$workload))
  auto <- backend_info(models$auto)
  # Study webs have no reciprocal feeding or self-predation. This occupancy is
  # independent of the engine's signed coefficient builder.
  signed_density <- NA_real_
  if (case$model == "linear") {
    crowding <- if (case$variant == "dense_comp") d$producers^2 else d$producers
    signed_density <- (2 * d$links + crowding) / d$n^2
    stopifnot(identical(auto$density, signed_density))
  }
  selected <- switch(case$model, bio = "grouped", nutrient = "grouped", classic = "sparse",
                     linear = if (d$n >= 128 && signed_density >= .2) "dense" else "sparse")
  stopifnot(identical(auto$effective, selected))
  plan <- models$auto[["plan"]]
  state <- c(controls$initial, setNames(as.double(controls$nutrients), plan$nutrient_labels))
  slope <- endr:::biomass_rates(0, state, plan)
  accuracy <- setNames(vector("list", length(keys)), keys)
  check <- function(run, key) {
    effective <- if (key == "auto") selected else key
    stopifnot(identical(backend_info(run)$effective, effective),
              identical(backend_info(run)$adapter, "native"), all(run$native_calls > 0))
    compare_run(run, expected)
  }
  for (key in keys) {
    native <- endr:::native_rates(models[[key]][["plan"]], state)
    slope_error <- max(abs(native - slope) / (1e-12 + 1e-9 * abs(slope)))
    stopifnot(identical(names(native), names(slope)), is.finite(slope_error), slope_error <= 1)
    first <- check(timed_solve(d$spec, controls, key)$run, key)
    reused <- check(timed_solve(models[[key]], controls)$run, key)
    accuracy[[key]] <- data.frame(candidate = key, derivative_scaled = slope_error,
                                  state_scaled = max(first[1], reused[1]), event_abs = max(first[2], reused[2]))
  }
  tasks <- expand.grid(candidate = c(keys, "r"), mode = c("first", "reuse"), stringsAsFactors = FALSE)
  set.seed(19001L + sum(utf8ToInt(case$id)))
  records <- vector("list", blocks)
  for (block in seq_len(blocks)) {
    rows <- tasks[sample.int(nrow(tasks)), ]
    rows$block <- block
    rows$slot <- seq_len(nrow(rows))
    for (i in seq_len(nrow(rows))) {
      key <- rows$candidate[i]
      mode <- rows$mode[i]
      if (key == "r") {
        elapsed <- ref$run(function(mode) time_reference(mode), args = list(mode))
      } else {
        result <- if (mode == "first") timed_solve(d$spec, controls, key) else timed_solve(models[[key]], controls)
        check(result$run, key)
        elapsed <- result$ms
      }
      rows$ms[i] <- elapsed
    }
    records[[block]] <- rows
  }
  profiles <- profiler$run(function(spec, controls, keys) {
    do.call(rbind, lapply(keys, function(key) profile_candidate(spec, controls, key)))
  }, args = list(d$spec, controls, keys))
  details <- cbind(case, links = d$links, producers = d$producers, trophic_connectance = d$links / d$n^2,
                   signed_density = signed_density, auto = selected, adapter = "native", removals = nrow(expected$log))
  list(case = details, timings = do.call(rbind, records), accuracy = do.call(rbind, accuracy), profiles = profiles)
}

paired_summary <- function(record) {
  timings <- record$timings
  rows <- lapply(c("first", "reuse"), function(mode) {
    times <- timings[timings$mode == mode, ]
    paired <- reshape(times[c("candidate", "block", "ms")], idvar = "block", timevar = "candidate",
                      v.names = "ms", direction = "wide")
    names(paired) <- sub("^ms\\.", "", names(paired))
    candidates <- setdiff(names(paired), c("block", "auto", "r"))
    gm <- function(x) exp(mean(log(x)))
    elapsed <- vapply(paired[candidates], gm, numeric(1))
    best <- names(which.min(elapsed))
    log_ratio <- log(paired$auto / paired[[best]])
    error <- qt(.975, length(log_ratio) - 1L) * sd(log_ratio) / sqrt(length(log_ratio))
    lower <- exp(mean(log_ratio) - error)
    upper <- exp(mean(log_ratio) + error)
    data.frame(mode = mode, blocks = nrow(paired), auto_ms = gm(paired$auto), reference_ms = gm(paired$r),
               fastest = best, fastest_ms = unname(elapsed[best]), ratio = exp(mean(log_ratio)),
               lower95 = lower, upper95 = upper, within_5pct = upper <= 1.05)
  })
  do.call(rbind, rows)
}

write_results <- function(files, output) {
  records <- lapply(files, readRDS)
  tables <- c("timings", "accuracy", "profiles", "comparisons")
  for (table in tables) {
    rows <- lapply(records, function(r) {
      values <- if (table == "comparisons") paired_summary(r) else r[[table]]
      if (table == "comparisons") cbind(r$case[rep(1L, nrow(values)), ], values)
      else cbind(id = r$case$id, values)
    })
    write.table(do.call(rbind, rows), file.path(output, paste0(table, ".tsv")),
                quote = FALSE, row.names = FALSE, sep = "\t", na = "NA")
  }
}

record_environment <- function(reference_lib, output) {
  hash <- function(path) unname(tools::md5sum(path))
  runtime <- Sys.info()[c("sysname", "release", "machine")]
  packages <- c("deSolve", "Rcpp", "RcppEigen", "Matrix", "callr")
  versions <- vapply(packages, function(x) as.character(packageVersion(x)), character(1))
  config <- function(key) system2(file.path(R.home("bin"), "R"), c("CMD", "config", key), stdout = TRUE)
  details <- c(runtime, R = R.version.string, versions, BLAS = basename(extSoftVersion()[["BLAS"]]),
               CXX = config("CXX"), CXXFLAGS = config("CXXFLAGS"),
               native_dll_md5 = hash(getLoadedDLLs()[["endr"]][["path"]]),
               native_R_md5 = hash(system.file("R", "endr.rdb", package = "endr")),
               reference_R_md5 = hash(file.path(reference_lib, "endr", "R", "endr.rdb")),
               driver_md5 = hash("dev/benchmarks/compiled-backends.R"),
               inputs_md5 = hash("dev/benchmarks/inputs.R"))
  if (anyNA(details)) stop("The package or driver fingerprint could not be read.")
  metadata <- data.frame(field = names(details), value = unname(details))
  path <- file.path(output, "environment.tsv")
  if (file.exists(path)) {
    previous <- read.delim(path, colClasses = "character", quote = "", na.strings = NULL)
    if (!identical(previous, metadata))
      stop("The host, packages or driver differ from the saved study. Use a fresh output directory.")
  } else {
    write.table(metadata, path, row.names = FALSE, sep = "\t", quote = FALSE)
  }
}

run_study <- function(args) {
  if (length(args) < 2L || length(args) > 3L)
    stop("Supply the reference library directory, output directory and optional case ID regex.")
  output <- args[2L]
  cache <- file.path(output, "cases")
  dir.create(cache, recursive = TRUE, showWarnings = FALSE)
  record_environment(args[1L], output)
  ref <- start_worker(args[1L])
  on.exit(ref$close(), add = TRUE)
  stopifnot(ref$run(function() !"backend" %in% names(formals(build_model))))
  profiler <- start_worker(dirname(system.file(package = "endr")))
  on.exit(profiler$close(), add = TRUE)
  profiler$run(function() { profile_setup(); TRUE })
  archive_dir <- Sys.getenv("ENDR_STUDY_ARCHIVES")
  archives <- if (nzchar(archive_dir)) list.files(archive_dir, pattern = "^(compiled|portfolio)-evidence\\.zip$",
                                                  full.names = TRUE) else character()
  entries <- setNames(lapply(archives, function(path) unzip(path, list = TRUE)$Name), archives)
  cases <- study_cases()
  if (length(args) == 3L) cases <- cases[grepl(args[3L], cases$id), ]
  stopifnot(nrow(cases) > 0L)
  for (i in seq_len(nrow(cases))) {
    case <- cases[i, ]
    path <- file.path(cache, paste0(case$id, ".rds"))
    if (file.exists(path)) next
    cat(sprintf("[%d/%d] %s\n", i, nrow(cases), case$id))
    flush.console()
    record <- measure_case(case, entries, ref, profiler, blocks = 5L)
    staging <- tempfile(tmpdir = cache)
    saveRDS(record, staging)
    stopifnot(file.rename(staging, path))
  }
  write_results(file.path(cache, paste0(cases$id, ".rds")), output)
}

if (sys.nframe() == 0L) run_study(commandArgs(TRUE))
