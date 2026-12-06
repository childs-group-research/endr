## ---- myco-profiles
library(endr)

web <- food_web(list(clover = character(), ryegrass = character()))
hosts <- c(f1 = "clover", f2 = "clover")
stocks <- c(nitrate = "N", labile_P = "P", bound_P = "P")

profile_growth <- mycorrhizal_intake(
  hosts = hosts, stocks = stocks,
  root_access = c(nitrate = 1, labile_P = 1),
  fungal_access = list(f1 = c(bound_P = 0.8),
                       f2 = c(labile_P = 0.2, bound_P = 0.4))
)
profile_spec <- default_model(web, profile_growth)
profile_model <- build_model(profile_spec)

## ---- myco-tables
host_table <- data.frame(fungus = c("f1", "f2"), host = c("clover", "clover"))
stock_table <- data.frame(stock = c("nitrate", "labile_P", "bound_P"),
                          nutrient = c("N", "P", "P"))
root_table <- data.frame(producer = c("ryegrass", "clover", "clover", "ryegrass"),
                         stock = c("labile_P", "nitrate", "labile_P", "nitrate"),
                         value = c(1, 1, 1, 1))
fungal_table <- data.frame(fungus = c("f2", "f1", "f2"),
                           stock = c("bound_P", "bound_P", "labile_P"),
                           value = c(0.4, 0.8, 0.2))
table_growth <- mycorrhizal_intake(hosts = host_table, stocks = stock_table,
                                  root_access = root_table, fungal_access = fungal_table)
table_model <- build_model(default_model(web, table_growth))

## ---- myco-inspect
for (field in c("hosts", "stocks", "root_access", "fungal_access")) {
  path <- paste0("mycorrhiza.", field)
  stopifnot(identical(model_property(profile_model, path), model_property(table_model, path)))
}
as.matrix(profile_model$mycorrhiza$fungal_access)

## ---- myco-solve
run_community <- function(model, times = 0:5) {
  simulate_model(model, initial = c(clover = 1, ryegrass = 1), times = times,
                 nutrients = c(nitrate = 4, labile_P = 1, bound_P = 1),
                 fungi = c(f1 = 0.5, f2 = 0.5), show_degenerated = FALSE)
}
profile_run <- run_community(profile_model)
table_run <- run_community(table_model)
stopifnot(identical(as.data.frame(profile_run), as.data.frame(table_run)))

census <- cbind(time = profile_run$time, biomass_matrix(profile_run),
                nutrient_matrix(profile_run, c("labile_P", "bound_P")), fungal_matrix(profile_run))
round(census[c(1, 2, nrow(census)), , drop = FALSE], 3)

## ---- myco-selectivity
selective_model <- build_model(profile_spec +
  host_selectivity(strength = c(clover = 1, ryegrass = 0), min_benefit = 0.02))
selective_run <- run_community(selective_model, times = c(0, 0.1))
round(fungal_matrix(selective_run), 4)

## ---- myco-backend
backend_info(profile_run)[c("adapter", "access_layout", "feeding_stage")]
