#' Declare the species in a model
#'
#' Supply the species in the order you want on both axes of the food web.
#' Include species without feeding links here to retain them in the model.
#'
#' @param ... An ordered character vector `x` of unique, nonempty species
#'   labels. Optionally pass a model specification as the first unnamed argument,
#'   as in `model_spec() |> species(c("alga", "grazer"))`.
#' @return A species blueprint, or an updated specification when called with a
#'   specification.
#' @seealso [food_web()], [model_spec()]
#' @export
species <- function(...) {
  component_call(species_recipe, list(...))
}

species_recipe <- function(x) {
  labels <- species_labels(x, "Species labels", "species")
  duplicate <- anyDuplicated(labels)
  if (duplicate) {
    end_abort(paste0("Duplicate species label: ", labels[[duplicate]], "."),
              id = "species")
  }
  new_blueprint("species", "names", labels)
}

#' Declare directed feeding links
#'
#' The built model's `trophic$matrix` is a sparse logical matrix. A true entry
#' at row `i`, column `j` means species `i` consumes species `j`. When species
#' are inferred from links, labels appear in first-encounter order, visiting the
#' consumer and then the resource of each row. Supply [species()] to set an
#' explicit order, include isolates or build a web with an empty edge table.
#'
#' @param ... A data frame `x` with columns `consumer` and `resource`, each
#'   containing species labels. Factor columns use their displayed labels.
#'   Each ordered pair occurs at most once. Additional columns are ignored.
#'   Optionally pass a model specification as the first unnamed argument.
#' @return A food-web blueprint, or an updated specification when called with a
#'   specification.
#' @examples
#' links <- data.frame(consumer = "grazer", resource = "alga")
#' model <- model_spec() |>
#'   species(c("alga", "grazer")) |>
#'   food_web(links) |>
#'   build_model()
#' as.matrix(model$trophic$matrix)
#' @export
food_web <- function(...) {
  component_call(food_web_recipe, list(...))
}

food_web_recipe <- function(x) {
  if (!is.data.frame(x) ||
      sum(names(x) %in% "consumer") != 1L ||
      sum(names(x) %in% "resource") != 1L) {
    end_abort("Supply a food-web data frame with exactly one consumer and one resource column.",
              id = "food_web")
  }
  endpoints <- function(column) {
    values <- x[[column]]
    if (is.factor(values)) values <- as.character(values)
    species_labels(values, paste("Labels in", column), "food_web")
  }
  edges <- data.frame(consumer = endpoints("consumer"), resource = endpoints("resource"))
  duplicate <- anyDuplicated(edges)
  if (duplicate) {
    end_abort(paste0("Repeated feeding link: ", edges$consumer[[duplicate]], " consumes ",
                     edges$resource[[duplicate]], "."), id = "food_web")
  }
  new_blueprint("food_web", "edges", edges)
}

species_labels <- function(x, what, id) {
  if (!is.character(x) || !is.null(dim(x)) || anyNA(x) || any(!nzchar(x))) {
    end_abort(paste0(what, " must be a character vector of nonempty, nonmissing labels."),
              id = id)
  }
  as.vector(x)
}

infer_web_species <- function(edges, path = NULL) {
  if (nrow(edges) == 0L) {
    end_abort("Declare species explicitly for an empty feeding-link table.",
              "end_missing_component", id = "food_web", path = path, missing = "species")
  }
  unique(as.vector(rbind(edges$consumer, edges$resource)))
}

realise_food_web <- function(edges, labels, path = NULL) {
  i <- match(edges$consumer, labels)
  j <- match(edges$resource, labels)
  if (anyNA(i) || anyNA(j)) {
    unknown <- unique(c(edges$consumer[is.na(i)], edges$resource[is.na(j)]))
    end_abort(paste0("Feeding links refer to undeclared species: ",
                     paste(unknown, collapse = ", "), "."),
              id = "food_web", path = path)
  }
  Matrix::sparseMatrix(i = i, j = j, x = rep(TRUE, nrow(edges)),
                       dims = rep(length(labels), 2L), dimnames = list(labels, labels))
}
