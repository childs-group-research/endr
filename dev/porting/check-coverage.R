# Run from the repository root. Optionally compare a fresh Julia export census.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 1L) {
  stop("Usage: Rscript dev/porting/check-coverage.R [generated-bindings.tsv]", call. = FALSE)
}
fail <- function(...) stop(..., call. = FALSE)
read_table <- function(path, columns) {
  widths <- count.fields(path, sep = "\t", quote = "", comment.char = "")
  if (length(widths) < 2L || any(widths != length(columns))) {
    fail("Wrong field count or empty table in ", path)
  }
  x <- read.delim(path, colClasses = "character", quote = "", comment.char = "",
                  na.strings = NULL, check.names = FALSE, fileEncoding = "UTF-8")
  if (!identical(names(x), columns) || any(!nzchar(trimws(as.matrix(x))))) {
    fail("Unexpected header or empty field in ", path)
  }
  x
}
check_unique <- function(x, label) {
  duplicate <- anyDuplicated(x)
  if (duplicate) fail("Duplicate ", label, ": ", x[duplicate])
}
split_values <- function(x, separator) {
  if (any(startsWith(x, separator) | endsWith(x, separator))) {
    fail("Missing entry in a list separated by '", separator, "'")
  }
  items <- lapply(strsplit(x, separator, fixed = TRUE), trimws)
  if (any(!nzchar(unlist(items)))) fail("Empty entry in a list")
  items
}
check_paths <- function(values, root = ".") {
  paths <- unique(unlist(split_values(setdiff(values, "-"), ";")))
  for (reference in paths) {
    path <- file.path(root, sub("#.*$", "", reference))
    if (!file.exists(path)) fail("Missing evidence or design path: ", path)
    if (!grepl("#", reference, fixed = TRUE)) next
    anchor <- sub("^[^#]*#", "", reference)
    headings <- grep("^#{1,6} +", readLines(path, encoding = "UTF-8"), value = TRUE)
    headings <- tolower(trimws(sub("^#+ +", "", headings)))
    slugs <- gsub("[[:space:]]+", "-", gsub("[^[:alnum:] _-]", "", headings))
    if (!anchor %in% slugs) fail("Missing heading in ", reference)
  }
}
row_keys <- function(x) do.call(paste, c(unname(as.list(x)), sep = "\t"))

porting <- "dev/porting"
queue <- read_table(file.path(porting, "porting-map.tsv"),
                    c("id", "task", "depends_on", "status", "decision", "behaviour",
                      "design", "julia_source", "julia_test", "r_api", "r_test", "fixture"))
check_unique(queue$id, "queue ID")
check_paths(c(queue$design, queue$fixture, queue$r_test[queue$status == "verified"]))

inventory_files <- paste0("coverage-", c("components", "framework", "simulation"), ".tsv")
inventory_columns <- c("julia_api", "upstream_source", "upstream_test", "r_contract",
                       "disposition", "behaviour_ids", "acceptance")
inventories <- lapply(inventory_files, function(file) {
  x <- read_table(file.path(porting, file), inventory_columns)
  check_unique(x$julia_api, paste(file, "record"))
  x$inventory <- file
  x
})
records <- do.call(rbind, inventories)
dispositions <- c("port", "r-idiom", "decision", "upstream-only", "r-extension")
if (any(!records$disposition %in% dispositions)) fail("Unknown inventory disposition")
links <- split_values(records$behaviour_ids, ",")
unknown <- setdiff(unlist(links), queue$id)
if (length(unknown)) fail("Unknown behaviour IDs: ", paste(unknown, collapse = ", "))

# Decision links survive resolution. A resolved row may point to the decision
# document or the decision log may name its behaviour ID in backticks.
log_lines <- readLines(file.path(porting, "decisions.md"), encoding = "UTF-8")
decision_ids <- queue$id[queue$status == "needs-decision" |
                           grepl("(^|/)decisions\\.md($|#)", queue$design)]
for (i in which(records$disposition == "decision")) {
  ids <- links[[i]]
  documented <- vapply(ids, function(id) {
    any(grepl(paste0("`", id, "`"), log_lines, fixed = TRUE))
  }, logical(1))
  if (!any(ids %in% decision_ids | documented)) {
    fail("Missing decision task for ", records$julia_api[i])
  }
}

bindings <- read_table(file.path(porting, "public-bindings.tsv"),
                       c("binding", "kind", "inventory", "julia_api"))
check_unique(bindings$binding, "public binding")
if (any(!bindings$kind %in% c("type", "value", "function", "module"))) {
  fail("Unknown binding kind in public-bindings.tsv")
}
nested <- grepl(".", bindings$binding, fixed = TRUE)
if (sum(nested) != 30L || sum(!nested) != 90L) fail("Incomplete v0.3.2 binding census")
binding_targets <- row_keys(bindings[c("inventory", "julia_api")])
inventory_keys <- row_keys(records[c("inventory", "julia_api")])
unmapped <- bindings$binding[!binding_targets %in% inventory_keys]
if (length(unmapped)) fail("Missing inventory records for ", paste(unmapped, collapse = ", "))
if (length(args)) {
  census <- read_table(args[[1L]], c("binding", "kind"))
  check_unique(census$binding, "generated binding")
  if (!setequal(row_keys(census), row_keys(bindings[c("binding", "kind")]))) {
    fail("The Julia census and public-bindings.tsv differ in binding name or kind")
  }
}

upstream <- "upstream/EcologicalNetworksDynamics.jl"
with_upstream <- file.exists(file.path(upstream, "Project.toml"))
if (with_upstream) {
  check_paths(c(records$upstream_source, records$upstream_test,
                queue$julia_source, queue$julia_test), upstream)
}

# Construct the full input grid from the five construction policies and the
# layer power set, independently of the rows emitted by the Julia generator.
layer_names <- c("competition", "facilitation", "interference", "refuge")
subsets <- unlist(lapply(seq_along(layer_names), function(size) {
  combn(layer_names, size, FUN = paste, collapse = "+")
}))
grid <- expand.grid(construction = c("manual", "default", "infer", "infer-growth", "infer-feeding"),
                    growth_request = c("auto", "logistic", "nutrient"),
                    feeding_request = c("auto", "bioenergetic", "classic", "linear"),
                    nutrient_signal = c("-", "nodes"), temperature_K = c("-", "298.15"),
                    layers = c("none", subsets), stringsAsFactors = FALSE)
infer_growth <- grid$construction %in% c("infer", "infer-growth")
infer_feeding <- grid$construction %in% c("infer", "infer-feeding")
grid <- grid[(grid$growth_request == "auto") == infer_growth &
               (grid$feeding_request == "auto") == infer_feeding &
               (infer_growth | grid$nutrient_signal == "-"), ]
states <- c("snail", "alga", "limpet", "kelp", "nutrient_1", "nutrient_2")
numeric_fields <- c(paste0("d_", states), paste0("end_", states))
cases <- read_table("tests/testthat/fixtures/model-combinations/cases.tsv",
                    c(names(grid), "outcome", "resolved_growth", "resolved_feeding", numeric_fields))
keys <- row_keys(cases[names(grid)])
check_unique(keys, "model configuration")
if (nrow(grid) != 704L || !setequal(keys, row_keys(grid))) {
  fail("Fixture must cover all 704 distinct model configurations")
}
layers <- cases$layers != "none"
warm <- cases$temperature_K != "-"
growth <- ifelse(cases$growth_request == "auto",
                 ifelse(cases$nutrient_signal == "nodes", "nutrient", "logistic"),
                 cases$growth_request)
feeding <- ifelse(cases$feeding_request == "auto",
                  ifelse(warm | layers, "classic", "bioenergetic"), cases$feeding_request)
outcome <- rep("run", nrow(cases))
outcome[layers & (growth != "logistic" | feeding != "classic")] <- "layer-conflict"
thermal_guard <- warm & cases$construction != "manual" &
  cases$feeding_request %in% c("bioenergetic", "linear")
outcome[thermal_guard] <- "temperature-guard"
run <- outcome == "run"
check_cases <- function(ok, field) {
  if (!all(ok)) fail("Unexpected ", field, " for configuration ", keys[which(!ok)[1L]])
}
check_cases(cases$outcome == outcome, "outcome")
check_cases(cases$resolved_growth == ifelse(run, growth, "-"), "resolved_growth")
check_cases(cases$resolved_feeding == ifelse(run, feeding, "-"), "resolved_feeding")
for (field in numeric_fields) {
  required <- run & (!grepl("nutrient", field, fixed = TRUE) | growth == "nutrient")
  values <- cases[[field]]
  check_cases(ifelse(required, is.finite(suppressWarnings(as.numeric(values))), values == "-"), field)
}

cat(sprintf("Checked %d public bindings, %d inventory records, %d queue behaviours and %d configurations (%d runnable).\n",
            nrow(bindings), nrow(records), nrow(queue), nrow(cases), sum(run)))
cat(if (with_upstream) "Upstream evidence paths checked.\n" else
      "Upstream evidence paths skipped (submodule uninitialised).\n")
if (length(args)) cat("Generated Julia binding names and kinds match.\n")
