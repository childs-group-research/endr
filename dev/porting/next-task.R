# Run from the repository root. An optional path selects a different TSV.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 1L) {
  stop("Usage: Rscript dev/porting/next-task.R [porting-map.tsv]", call. = FALSE)
}
path <- if (length(args)) args[[1L]] else "dev/porting/porting-map.tsv"
map <- read.delim(path, colClasses = "character", quote = "", comment.char = "",
                  na.strings = NULL, check.names = FALSE, fill = FALSE,
                  fileEncoding = "UTF-8")
columns <- c("id", "task", "depends_on", "status", "decision", "behaviour",
             "design", "julia_source", "julia_test", "r_api", "r_test", "fixture")
if (!identical(names(map), columns)) {
  stop("Expected TSV columns in this order: ", paste(columns, collapse = ", "),
       call. = FALSE)
}
map[] <- lapply(map, trimws)
if (!nrow(map) || anyNA(map) || any(map == "")) {
  stop("The map needs a behaviour on every row and a value in every field. ",
       "Use '-' for an absent dependency, decision, or fixture.", call. = FALSE)
}
if (anyDuplicated(map$id)) {
  stop("Duplicate behaviour ID: ", map$id[anyDuplicated(map$id)], call. = FALSE)
}
if (!all(map$status %in% c("planned", "verified", "needs-decision"))) {
  stop("Unknown status. Use planned, verified, or needs-decision.", call. = FALSE)
}
if (any((map$status == "needs-decision") != (map$decision != "-"))) {
  stop("Supply a decision for each needs-decision row and '-' for other rows.",
       call. = FALSE)
}

tasks <- unique(map$task)
rows <- split(seq_len(nrow(map)), factor(map$task, levels = tasks))
verified <- vapply(rows, function(i) all(map$status[i] == "verified"), logical(1))
ready <- logical(length(tasks))
for (i in seq_along(tasks)) {
  task <- tasks[[i]]
  group <- rows[[i]]
  declarations <- unique(map$depends_on[group])
  if (length(declarations) != 1L) {
    stop("Rows in task '", task, "' must declare the same prerequisites.",
         call. = FALSE)
  }
  dependencies <- if (declarations == "-") character() else {
    trimws(strsplit(declarations, ",", fixed = TRUE)[[1L]])
  }
  if (any(!dependencies %in% head(tasks, i - 1L)) || endsWith(declarations, ",")) {
    stop("Task '", task, "' must depend only on earlier tasks. Check ",
         "its prerequisite names and order: ", declarations, call. = FALSE)
  }
  if (any(map$status[group] == "verified") && !all(verified[dependencies])) {
    stop("Verified behaviour in '", task, "' has an unfinished prerequisite.",
         call. = FALSE)
  }
  ready[[i]] <- !verified[[i]] && all(verified[dependencies]) &&
    !any(map$status[group] == "needs-decision")
}

if (any(ready)) {
  task <- tasks[which(ready)[1L]]
  cat("Next task: ", task, "\n", sep = "")
  for (row in rows[[task]]) {
    if (map$status[row] == "verified") next
    cat("\n", map$id[row], " — ", map$behaviour[row], "\n",
        "  Design: ", map$design[row], "\n",
        "  R API: ", map$r_api[row], "\n",
        "  Julia source and test: ", map$julia_source[row], " | ", map$julia_test[row], "\n",
        "  R tests: ", map$r_test[row], "\n",
        "  Fixture: ", map$fixture[row], "\n", sep = "")
  }
} else if (all(verified)) {
  cat("All mapped behaviours are verified. Review coverage against the public API ",
      "and pinned Julia tests before declaring the port complete.\n", sep = "")
} else {
  cat("No independent task is ready. Pending decisions:\n")
  for (row in which(map$status == "needs-decision")) {
    cat("  ", map$task[row], " / ", map$id[row], " — ", map$decision[row], "\n",
        sep = "")
  }
}
