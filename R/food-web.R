#' Declare the species in a model
#'
#' Supply the species in the order you want on both axes of the food web.
#' Include species without feeding links here to retain them in the model.
#'
#' @param ... An ordered character vector `x` of unique, nonempty species
#'   labels, or a nonnegative whole-number count. A count generates the labels
#'   `s1`, `s2` and so on. Optionally pass a model specification as the first unnamed argument,
#'   as in `model_spec() |> species(c("alga", "grazer"))`.
#' @return A species blueprint, or an updated specification when called with a
#'   specification.
#' @seealso [food_web()], [model_spec()]
#' @export
species <- function(...) {
  component_call(species_recipe, list(...))
}

species_recipe <- function(x) {
  if (is.numeric(x)) {
    if (length(x) != 1L || !is.null(dim(x)) || !is.finite(x) ||
        x < 0 || x > .Machine$integer.max || x != trunc(x)) {
      end_abort("The species count must be one nonnegative whole number.", id = "species")
    }
    return(new_blueprint("species", "count", as.integer(x)))
  }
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
#' To share an observed matrix, label both axes with species names so the
#' feeding links keep their identities when another recipe changes the order.
#' To share a positional matrix together with its species declaration, use
#' `model_spec(species(labels), food_web(A))`.
#'
#' For a generated web, supply `"niche"` or `"cascade"` as `x` and a
#' positive whole-number `n_species`. Set a target `connectance` (the number
#' of directed links divided by `n_species^2`). Niche also accepts a target
#' `n_links` in place of connectance. The default absolute tolerance is 10%
#' of the target, rounded to a whole number for a link count. Set
#' `tol_connectance` or `tol_links` to change the tolerance in the target's
#' units. Niche connectance must be below 0.5. Cascade connectance can be at
#' most `(n_species - 1) / (2 * n_species)`.
#'
#' By default the web must be connected when links are treated as undirected.
#' This requires a target of at least `n_species - 1` links or the equivalent
#' connectance. Set `reject_if_disconnected = FALSE` to allow sparser targets.
#' With `connectance = 0`, every species is retained and there are no links.
#' A single species satisfies the connectivity requirement at zero.
#' The niche generator requires a positive count when using `n_links`.
#' The build tries up to `max_iterations` draws (default 100000). Cycles are
#' allowed by default. Set `reject_cycles = TRUE` to exclude directed cycles
#' and self-links. A generator recipe draws
#' its web in [build_model()]. See [niche_model()] and [cascade_model()] for
#' one unconstrained draw.
#'
#' @param ... A square logical or binary numeric matrix (base or sparse), a
#'   data frame with columns `consumer` and `resource`, or a named adjacency
#'   list such as `list(fox = "vole", vole = "grass", moss = character())`.
#'   A labelled matrix must have both axes, with unique labels covering the
#'   same species. Each axis is aligned independently. An unlabelled matrix
#'   uses positional order. Data frame endpoints may be labels or positive
#'   whole-number indices. Use one type throughout a table. Factor columns
#'   use their displayed labels. Each pair occurs once. Additional columns
#'   are ignored. For a generated web, supply a generator name and its target
#'   and constraints as described above. Optionally pass a specification as
#'   the first unnamed argument.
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

food_web_recipe <- function(x, n_species = NULL, connectance = NULL, n_links = NULL,
                            tol_connectance = NULL, tol_links = NULL, reject_cycles = FALSE,
                            reject_if_disconnected = TRUE, max_iterations = 100000L) {
  if (is.character(x) && is.null(dim(x))) {
    if (length(x) != 1L || is.na(x) || !x %in% c("niche", "cascade")) {
      end_abort("Use either niche or cascade as the food-web generator.", id = "food_web")
    }
    return(random_web_recipe(as.vector(x), n_species, connectance, n_links,
                             tol_connectance, tol_links, reject_cycles,
                             reject_if_disconnected, max_iterations))
  }
  if (!missing(n_species) || !missing(connectance) || !missing(n_links) ||
      !missing(tol_connectance) || !missing(tol_links) || !missing(reject_cycles) ||
      !missing(reject_if_disconnected) || !missing(max_iterations)) {
    end_abort("Generator options require a niche or cascade food web.", id = "food_web")
  }
  if (is.matrix(x) || inherits(x, "Matrix")) {
    return(new_blueprint("food_web", "matrix", binary_web_matrix(x)))
  }
  if (is.data.frame(x)) {
    if (sum(names(x) %in% "consumer") != 1L || sum(names(x) %in% "resource") != 1L) {
      end_abort("Supply exactly one consumer and one resource column.", id = "food_web")
    }
    consumer <- web_endpoints(x[["consumer"]])
    resource <- web_endpoints(x[["resource"]])
    if (typeof(consumer) != typeof(resource)) {
      end_abort("Use the same endpoint type for consumers and resources.", id = "food_web")
    }
    edges <- data.frame(consumer = consumer, resource = resource)
  } else if (is.list(x)) {
    actors <- names(x)
    if (is.null(actors) || anyNA(actors) || any(!nzchar(actors)) || anyDuplicated(actors)) {
      end_abort("An adjacency list needs unique, nonempty consumer names.", id = "food_web")
    }
    resources <- lapply(x, species_labels, what = "Adjacency-list resources", id = "food_web")
    edges <- data.frame(consumer = rep(actors, lengths(resources)),
                        resource = as.character(unlist(resources, use.names = FALSE)))
    # Retain a consumer that appears only as an empty list entry.
    visits <- Map(c, actors, resources)
    attr(edges, "listed_species") <- unique(as.character(unlist(visits, use.names = FALSE)))
  } else {
    end_abort("Supply a square feeding matrix, an edge table or a named adjacency list.",
              id = "food_web")
  }
  duplicate <- anyDuplicated(edges)
  if (duplicate) {
    end_abort(paste0("Repeated feeding link: ", edges$consumer[[duplicate]], " consumes ",
                     edges$resource[[duplicate]], "."), id = "food_web")
  }
  new_blueprint("food_web", "edges", edges)
}

web_endpoints <- function(x) {
  if (is.factor(x)) x <- as.character(x)
  if (is.character(x)) return(species_labels(x, "Edge labels", "food_web"))
  if (!is.numeric(x) || !is.null(dim(x)) || any(!is.finite(x)) ||
      any(x < 1 | x > .Machine$integer.max | x != trunc(x))) {
    end_abort("Edge endpoints must be species labels or positive whole-number indices.",
              id = "food_web")
  }
  as.integer(x)
}

species_labels <- function(x, what, id) {
  if (!is.character(x) || !is.null(dim(x)) || anyNA(x) || any(!nzchar(x))) {
    end_abort(paste0(what, " must be a character vector of nonempty, nonmissing labels."),
              id = id)
  }
  as.vector(x)
}

default_species_labels <- function(n) {
  if (n == 0L) character() else paste0("s", seq_len(n))
}

binary_web_matrix <- function(x) {
  if (nrow(x) != ncol(x) ||
      !(is.numeric(x) || is.logical(x) || inherits(x, c("dMatrix", "iMatrix", "lMatrix", "nMatrix")))) {
    end_abort("Supply a square logical or binary numeric matrix.", id = "food_web")
  }
  rows <- rownames(x)
  columns <- colnames(x)
  if (xor(is.null(rows), is.null(columns)) ||
      anyNA(c(rows, columns)) || any(!nzchar(c(rows, columns))) ||
      anyDuplicated(rows) || anyDuplicated(columns) || !setequal(rows, columns)) {
    end_abort("Label both food-web axes uniquely with the same complete species set.",
              id = "food_web")
  }
  if (anyNA(x)) end_abort("A food web cannot contain missing values.", id = "food_web")
  links <- Matrix::which(x != 0, arr.ind = TRUE)
  if (any(x[links] != 1)) end_abort("Food-web entries must be zero or one.", id = "food_web")
  Matrix::sparseMatrix(i = links[, 1L], j = links[, 2L], x = rep(TRUE, nrow(links)),
                       dims = dim(x), dimnames = list(rows, columns))
}

web_species <- function(web, path = NULL) {
  value <- web$value
  if (web$variant == "matrix") {
    labels <- rownames(value)
    if (is.null(labels)) labels <- default_species_labels(nrow(value))
    return(labels)
  }
  listed <- attr(value, "listed_species", exact = TRUE)
  if (length(listed)) return(listed)
  if (nrow(value) == 0L) {
    end_abort("Declare species explicitly for an empty feeding-link table.",
              "end_missing_component", id = "food_web", path = path, missing = "species")
  }
  if (is.integer(value$consumer)) {
    return(default_species_labels(max(value$consumer, value$resource)))
  }
  unique(as.vector(rbind(value$consumer, value$resource)))
}

materialise_web <- function(web, labels, path = NULL) {
  value <- web$value
  if (web$variant == "matrix") {
    if (nrow(value) != length(labels) ||
        (!is.null(rownames(value)) && !setequal(rownames(value), labels))) {
      end_abort("Food-web matrix axes must cover all declared species.", id = "food_web", path = path)
    }
    if (!is.null(rownames(value))) value <- value[labels, labels, drop = FALSE]
    dimnames(value) <- list(labels, labels)
    return(value)
  }
  if (is.integer(value$consumer)) {
    i <- value$consumer
    j <- value$resource
    if (any(i > length(labels) | j > length(labels))) {
      end_abort("Feeding-link indices exceed the declared species count.", id = "food_web", path = path)
    }
  } else {
    unknown <- setdiff(c(value$consumer, value$resource, attr(value, "listed_species")), labels)
    if (length(unknown)) {
      end_abort(paste0("Feeding links refer to undeclared species: ", paste(unknown, collapse = ", "), "."),
                id = "food_web", path = path)
    }
    i <- match(value$consumer, labels)
    j <- match(value$resource, labels)
  }
  Matrix::sparseMatrix(i = i, j = j, x = rep(TRUE, length(i)),
                       dims = rep(length(labels), 2L), dimnames = list(labels, labels))
}
