# Rscript --vanilla dev/benchmarks/mycorrhizal/package.R OUTPUT [smoke|hosted] [LIBRARY]
# Use an installed endr. Native layout overrides and the R-only reference are private to this process.
args <- commandArgs(TRUE)
stopifnot(length(args) %in% 1:3)
if (length(args) == 3L) {
  checked <- normalizePath(args[3L], mustWork = TRUE)
  .libPaths(c(checked, .libPaths()))
  library(endr, lib.loc = checked)
} else {
  library(endr)
}
out <- args[1]
suite <- if (length(args) == 1L) "full" else match.arg(args[2L], c("smoke", "hosted"))
dir.create(out, showWarnings = FALSE, recursive = TRUE)
ns <- asNamespace("endr")
stopifnot(file.exists(system.file("Meta", "package.rds", package = "endr")))
message("Benchmarking installed endr ", packageVersion("endr"), " with ", R.version.string)
clock <- function() as.numeric(Sys.time())
save_table <- function(x, name) {
  con <- gzfile(file.path(out, paste0(name, ".tsv.gz")), "wt")
  on.exit(close(con))
  write.table(x, con, sep = "\t", quote = FALSE, row.names = FALSE)
}

cases <- data.frame(case = c("pair", "empty", "sparse", "crossover", "dense", "six-profiles",
                             "partial-sharing", "mixed-diets", "broad-diets", "radau", "inoculation"),
  plants = c(2, 2, 128, 128, 128, 128, 64, 64, 128, 24, 2),
  fungi = c(2, 0, 256, 256, 256, 256, 128, 128, 256, 48, 2),
  stocks = c(3, 3, 32, 32, 32, 32, 24, 24, 32, 12, 3),
  consumers = c(1, 0, 0, 0, 0, 0, 8, 64, 64, 12, 1),
  density = c(.3, .5, .03, .19, 1, 1, .6, .15, .08, .3, .5),
  profiles = c(NA, NA, NA, NA, NA, 6, 48, NA, NA, NA, NA),
  strength = c(1, 0, 0, 0, 0, 0, .5, 0, .5, .5, 0),
  degree = c(1, 0, 0, 0, 0, 0, 3, 24, 64, 3, 1))
if (suite == "smoke") cases <- cases[c(1, 11), ]
if (suite == "hosted") cases <- cases[c(1, 4, 6, 9, 11), ]
seeds <- if (suite == "smoke") 17011L else c(17011L, 35023L, 68041L)
blocks <- if (suite == "smoke") 2L else 5L

community <- function(d, seed) {
  set.seed(seed)
  labels <- function(prefix, n) if (n) paste0(prefix, seq_len(n)) else character()
  plant <- labels("p", d$plants)
  fungal <- labels("f", d$fungi)
  stock <- labels("x", d$stocks)
  grazer <- labels("c", d$consumers)
  web <- stats::setNames(rep(list(character()), length(plant)), plant)
  for (g in grazer) web[[g]] <- sample(plant, d$degree)
  n <- d$plants + d$fungi
  u <- if (is.na(d$profiles)) n else d$profiles
  x <- matrix(runif(u * d$stocks), u, d$stocks)
  x[x > d$density] <- 0
  x <- x[rep(seq_len(u), length.out = n), , drop = FALSE]
  colnames(x) <- stock
  hosts <- stats::setNames(sample(plant, d$fungi, TRUE), fungal)
  if (length(hosts)) hosts[1] <- plant[1]
  # Interleaved nutrient classes, including unequal numbers of forms.
  cls <- paste0("k", pmin(4, seq_along(stock) %% 5 + 1))
  intake <- mycorrhizal_intake(hosts, stats::setNames(cls, stock), x[seq_along(plant), , drop = FALSE],
    x[d$plants + seq_along(fungal), , drop = FALSE], growth_rate = .5, half_saturation = 1,
    selectivity = if (d$strength > 0) host_selectivity(d$strength, .005), host_supply = .02)
  spec <- default_model(species(c(plant, grazer)), food_web(web), intake, metabolism(0.05))
  if (d$degree > 16) {
    edges <- data.frame(consumer = rep(grazer, lengths(web[grazer])), resource = unlist(web[grazer], use.names = FALSE))
    vary <- if (d$case == "mixed-diets") match(edges$consumer, grazer) %% 2 == 0 else rep(TRUE, nrow(edges))
    edges$value <- .5
    edges$value[vary] <- runif(sum(vary), .2, .8)
    spec <- spec + efficiency(edges)
  }
  initial <- rep(1, length(plant) + length(grazer))
  init_f <- rep(.25, length(fungal))
  method <- if (d$case %in% c("radau", "pair")) "radau" else "lsodar"
  controls <- list(initial = initial, times = c(0, .025, .05), nutrients = 1, fungi = init_f,
                   solver = solver_control(method = method, rtol = 1e-9, atol = 1e-11),
                   extinction = NULL, show_degenerated = FALSE)
  if (d$case == "inoculation") {
    spec <- spec + mortality(stats::setNames(c(2, rep(0, length(initial) - 1)), c(plant, grazer)))
    controls$fungi[1] <- 0
    controls$extinction <- extinction_control(.94)
    controls$events <- list(state_event(.01, function(time, state, model) {
      state$fungi[1] <- .6
      state$nutrients[1] <- 2
      state
    }))
  }
  list(spec = spec, controls = controls)
}

# Install timing wrappers only during the separate profiling pass. Each duration
# records its whole call, so subtract nested stages when reporting the breakdown.
run_study <- function() {
  setting <- new.env(parent = emptyenv())
  setting$candidate <- "auto"
  make <- get("make_native_plan", ns)
  choose <- get("select_backend", ns)
  override <- function(plan, kernel = "sparse", dense_byte_limit = Inf, access_layout = "auto") {
    if (setting$candidate %in% c("routes", "profiles", "sparse-access", "dense-access", "fallback"))
      access_layout <- switch(setting$candidate, `sparse-access` = "sparse", `dense-access` = "dense",
                              fallback = "dense", setting$candidate)
    make(plan, kernel, if (setting$candidate == "fallback") 0 else dense_byte_limit, access_layout)
  }
  select <- function(plan, request) {
    if (setting$candidate == "R") return(list(pointer = NULL, info = endr:::backend_record("auto", "r")))
    choose(plan, request)
  }
  utils::assignInNamespace("make_native_plan", override, ns)
  utils::assignInNamespace("select_backend", select, ns)
  on.exit({ utils::assignInNamespace("make_native_plan", make, ns)
            utils::assignInNamespace("select_backend", choose, ns) })
  profiles <- timings <- accuracy <- list()
  original <- list()
  stages <- c("build_model", "make_native_plan", "integrate_states", "solve_segment")
  for (phase in c("timing", "profile")) {
    if (phase == "profile") {
      for (key in stages) {
        original[[key]] <- get(key, ns)
        wrap <- function(fun, key) {
          force(fun)
          force(key)
          function(...) {
            start <- clock()
            on.exit({ setting$durations[key] <- setting$durations[key] + (clock() - start) * 1000
                      setting$counts[key] <- setting$counts[key] + 1L })
            fun(...)
          }
        }
        utils::assignInNamespace(key, wrap(original[[key]], key), ns)
      }
    }
    for (row in seq_len(nrow(cases))) for (seed in seeds) {
      d <- cases[row, ]
      x <- community(d, seed)
      candidates <- c("auto", "routes", "profiles", "sparse-access", "dense-access", "R")
      if (d$consumers > 0) candidates <- c(candidates, "sparse-feeding", "grouped-feeding")
      if (d$case == "crossover") candidates <- c(candidates, "fallback")
      backend <- function(candidate) switch(candidate, `sparse-feeding` = "sparse", `grouped-feeding` = "grouped", "auto")
      setting$durations <- setting$counts <- stats::setNames(numeric(length(stages)), stages)
      models <- lapply(stats::setNames(candidates, candidates), function(candidate) {
        setting$candidate <- candidate
        build_model(x$spec, backend = backend(candidate))
      })
      solve <- function(candidate, mode) {
        setting$candidate <- candidate
        input <- if (mode == "first") x$spec else models[[candidate]]
        controls <- x$controls
        if (mode == "first") controls$backend <- backend(candidate)
        do.call(simulate_model, c(list(input), controls))
      }
      states <- function(s) cbind(s$biomass, s$nutrients, s$fungi)
      ref <- solve("R", "reuse")
      expected <- states(ref)
      log <- extinctions(ref)
      if (d$case == "inoculation") stopifnot("threshold" %in% log$cause)
      grid <- expand.grid(candidate = candidates, mode = c("first", "reuse"), stringsAsFactors = FALSE)
      # Warm each path and check all coordinates outside the timer.
      for (i in seq_len(nrow(grid))) {
        s <- solve(grid$candidate[i], grid$mode[i])
        got <- states(s)
        removed <- extinctions(s)
        error_ratio <- max(abs(got - expected) / (1e-8 + 1e-6 * abs(expected)))
        event_error <- max(c(0, abs(removed$time - log$time)))
        stopifnot(identical(s$time, ref$time), identical(s$status, ref$status), identical(dimnames(got), dimnames(expected)),
                  identical(removed$species, log$species), identical(removed$cause, log$cause),
                  event_error <= 1e-7, error_ratio <= 1)
        if (phase == "timing") accuracy[[length(accuracy) + 1L]] <- data.frame(
          case = d$case, seed = seed, grid[i, ], method = s$solver$method,
          state_error_ratio = error_ratio, extinction_time_error = event_error)
      }
      set.seed(seed + row)
      for (block in seq_len(if (phase == "timing") blocks else 1L)) {
        for (i in sample(seq_len(nrow(grid)))) {
          key <- grid$candidate[i]
          mode <- grid$mode[i]
          setting$durations[] <- setting$counts[] <- 0
          start <- clock()
          s <- solve(key, mode)
          elapsed <- (clock() - start) * 1000
          id <- data.frame(case = d$case, seed = seed, mode = mode, candidate = key, block = block,
                           ms = elapsed, method = s$solver$method, rhs = s$native_calls[[1]],
                           roots = s$native_calls[[2]])
          if (phase == "timing") {
            timings[[length(timings) + 1L]] <- id
          } else {
            ptr <- get_model(s)[["plan"]]$cache$pointer
            detail <- if (!is.null(ptr)) .Call(endr:::C_endr_plan_layout, ptr)
            info <- backend_info(s)
            stages_ms <- setting$durations
            profiles[[length(profiles) + 1L]] <- cbind(id, layout = if (is.null(ptr)) "R" else info$access_layout,
              feeding = info$effective, plan_bytes = if (is.null(ptr)) 0 else .Call(endr:::C_endr_plan_bytes, ptr),
              access_bytes = if (is.null(ptr)) 0 else detail$access_bytes,
              scratch_bytes = if (is.null(ptr)) 0 else detail$scratch_bytes,
              r_build_ms = unname(stages_ms[1] - stages_ms[2]), native_ms = unname(stages_ms[2]),
              segment_ms = unname(stages_ms[4]), segments = unname(setting$counts[4]),
              driver_ms = unname(stages_ms[3] - stages_ms[4]),
              public_overhead_ms = elapsed - unname(stages_ms[1] + stages_ms[3]))
          }
        }
      }
      cat(phase, d$case, seed, "\n")
      flush.console()
    }
    if (phase == "timing") {
      save_table(do.call(rbind, timings), "timings")
      save_table(do.call(rbind, accuracy), "accuracy")
    }
  }
  for (key in stages) utils::assignInNamespace(key, original[[key]], ns)
  save_table(do.call(rbind, profiles), "profiles")
  timings <- do.call(rbind, timings)
  groups <- split(timings, timings[c("case", "seed", "mode")], drop = TRUE)
  comparisons <- lapply(groups, function(rows) {
    auto <- rows[rows$candidate == "auto", ]
    do.call(rbind, lapply(split(rows, rows$candidate), function(alt) {
      x <- log(auto$ms[match(alt$block, auto$block)] / alt$ms)
      bounds <- exp(mean(x) + c(-1, 1) * qt(.975, length(x)-1) * sd(x) / sqrt(length(x)))
      data.frame(alt[1, c("case", "seed", "mode", "candidate")], ratio = exp(mean(x)),
                 lower = bounds[1], upper = bounds[2], within_5pct = bounds[2] <= 1.05)
    }))
  })
  save_table(do.call(rbind, comparisons), "comparisons")
  writeLines(c(capture.output(sessionInfo()), paste("deSolve", packageVersion("deSolve")),
               paste("RcppEigen", packageVersion("RcppEigen"))), file.path(out, "environment.txt"))
}
run_study()
