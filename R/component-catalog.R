#' Inspect supported component recipes and their dependencies
#'
#' The catalogue includes variants that a default model can supply through
#' hooks, such as body mass inferred from trophic levels. Requirements include
#' providers needed to calculate a preset. An implication can supply a missing
#' provider when the input contains enough structural information. An embedded
#' child is a recipe owned by a composite. For example, [nutrient_intake()]
#' can imply one nutrient node per producer or embed a supplied node recipe.
#'
#' In v1, component registration, dependency hooks and model property
#' registration are internal to endr. Package authors can return bundles of
#' built-in recipes, provide custom layer effects and use [model_property()]
#' or [biomass_matrix()] to implement their own analyses.
#'
#' @param id An exact component or family ID, or `NULL` for the full catalogue.
#' @return A data frame with one row per supported component and variant.
#'   `id`, `family`, and `variant` are character columns. `requires`,
#'   `can_imply`, `can_embed`, and `conflicts` are list-columns of component
#'   IDs. An empty character vector means the relationship has no targets.
#'   Conflicts identify incompatible providers among the supported components.
#' @examples
#' component_catalog("growth_rate")
#' component_catalog("functional_response")
#' @export
component_catalog <- function(id = NULL) {
  if (!is.null(id) && (!is.character(id) || length(id) != 1L ||
      !is.null(dim(id)) || is.na(id) || !nzchar(id))) {
    end_abort("Supply an exact component or family ID.", id = id)
  }
  rows <- list()
  add <- function(id, variants, requires = character(), can_imply = character(),
                  can_embed = character(), conflicts = character()) {
    block <- data.frame(id = id, family = component_family(id), variant = variants)
    block$requires <- rep(list(requires), length(variants))
    block$can_imply <- rep(list(can_imply), length(variants))
    block$can_embed <- rep(list(can_embed), length(variants))
    block$conflicts <- rep(list(conflicts), length(variants))
    rows[[length(rows) + 1L]] <<- block
  }

  add("species", c("count", "names"))
  add("food_web", c("matrix", "edges", "niche", "cascade"), "species", can_imply = "species")
  add("body_mass", "scalar", "species")
  add("body_mass", c("vector", "map"), "species", can_imply = "species")
  add("body_mass", "z", c("species", "food_web"))
  add("metabolic_class", c("vector", "map"), "food_web", can_imply = "species")
  add("metabolic_class", c("all_invertebrates", "all_ectotherms"), "food_web")
  add("hill_exponent", "scalar")
  add("temperature", "scalar")
  add("nutrient_nodes", c("count", "names"))
  add("fungal_hosts", c("map", "table"), "food_web")
  add("nutrient_stocks", c("map", "table"), can_imply = "nutrient_nodes")
  add("root_access", c("profile", "profiles", "table", "matrix"), c("food_web", "nutrient_stocks"))
  add("fungal_access", c("profile", "profiles", "table", "matrix"), c("fungal_hosts", "nutrient_stocks"))
  add("required_nutrients", c("scalar", "matrix"), c("food_web", "nutrient_stocks"))
  add("host_selectivity", "benefit", "food_web")
  for (rate in myco_rate_ids) {
    add(rate, c("scalar", "map", "vector"), if (rate == "host_supply") "food_web" else "fungal_hosts")
  }
  add("nutrient_nodes", "per_producer", "food_web")
  for (id_n in nutrient_vector_ids) {
    add(id_n, "scalar", "nutrient_nodes")
    add(id_n, c("vector", "map"), "nutrient_nodes", can_imply = "nutrient_nodes")
  }
  for (id_n in nutrient_matrix_ids) {
    add(id_n, "scalar", c("food_web", "nutrient_nodes"))
    add(id_n, c("matrix", "edges"), c("food_web", "nutrient_nodes"), can_imply = "nutrient_nodes")
  }

  for (rate in c("growth_rate", "metabolism", "mortality", "carrying_capacity", consumer_rate_ids)) {
    all_species <- rate %in% c("metabolism", "mortality")
    structure_id <- if (all_species) "species" else "food_web"
    add(rate, "scalar", structure_id)
    add(rate, "vector", structure_id, can_imply = "species")
    add(rate, "map", structure_id, can_imply = if (all_species) "species" else character())
    if (rate %in% c("growth_rate", "metabolism", "mortality", "maximum_consumption")) {
      add(rate, c("miele2019", "allometry"), c(structure_id, "body_mass", "metabolic_class"))
    }
    if (rate %in% c("growth_rate", "metabolism", "carrying_capacity")) {
      add(rate, c("binzer2016", "temperature_allometry"),
          c(structure_id, "body_mass", "metabolic_class", "temperature"))
    }
  }

  for (weight in c("efficiency", "consumers_preferences", "attack_rate", "handling_time")) {
    add(weight, "scalar", "food_web")
    add(weight, c("matrix", "edges"), "food_web", can_imply = "food_web")
    preset <- if (weight == "consumers_preferences") "homogeneous" else "miele2019"
    requirements <- c("food_web", if (weight %in% c("attack_rate", "handling_time")) "body_mass")
    add(weight, preset, requirements)
    if (weight %in% c("attack_rate", "handling_time")) {
      add(weight, c("binzer2016", "temperature_allometry"),
          c("food_web", "body_mass", "metabolic_class", "temperature"))
    }
  }
  add("producers_competition", c("scalar", "matrix", "edges", "diagonal"), "food_web")
  for (layer in layer_names) {
    add(paste0(layer, "_topology"), c("matrix", "edges", "n_links", "connectance"), "food_web")
    add(paste0(layer, "_intensity"), "scalar")
    if (layer != "interference") add(paste0(layer, "_functional_form"), c("default", "function"))
  }

  for (law in names(component_children)) {
    children <- component_children[[law]]
    alternatives <- setdiff(names(law_families)[law_families == component_slots(law)], law)
    if (law %in% layer_ids) alternatives <- layer_incompatible_laws
    if (law %in% layer_incompatible_laws) alternatives <- c(alternatives, "nontrophic_layer")
    implied <- if (law == "nutrient_intake") "nutrient_nodes" else character()
    add(law, "composite", component_build_requirements(law), can_imply = implied,
        can_embed = children, conflicts = alternatives)
  }

  result <- do.call(rbind, rows)
  if (!is.null(id)) {
    result <- result[result$id == id | result$family == id, , drop = FALSE]
    if (!nrow(result)) end_abort(sprintf("Unknown component or family ID: %s.", id), id = id)
  }
  rownames(result) <- NULL
  result
}
