# Index the independent state compartments and the two many-to-one mappings.
prepare_mycorrhiza <- function(m, plan) {
  m$host <- match(m$hosts, plan$labels[plan$producer])
  m$stock_class <- match(m$stocks, m$classes)
  m$partners <- unname(split(seq_along(m$host), factor(m$host, levels = seq_along(plan$producer))))
  m$class_stocks <- unname(split(seq_along(m$stocks), factor(m$stock_class, levels = seq_along(m$classes))))
  m
}

mycorrhizal_fluxes <- function(plan, plant, stock, fungus) {
  m <- plan$myco
  p <- plan$parameters
  roots <- sweep(as.matrix(m$root_access), 2L, stock, "*")
  partners <- as.matrix(m$fungal_access)
  if (length(fungus)) partners <- sweep(partners, 2L, stock, "*") * as.numeric(fungus)
  by_class <- function(routes) {
    result <- matrix(0, nrow(routes), length(m$classes), dimnames = list(rownames(routes), m$classes))
    for (k in seq_along(m$classes)) result[, k] <- rowSums(routes[, m$class_stocks[[k]], drop = FALSE])
    result
  }
  root_class <- by_class(roots)
  fungal_class <- by_class(partners)
  available <- root_class
  for (i in seq_along(plant)) {
    available[i, ] <- root_class[i, ] + colSums(fungal_class[m$partners[[i]], , drop = FALSE])
  }
  saturation <- available / (p$nutrient_half_saturation + available)
  saturation[!m$required] <- 1
  limitation <- apply(saturation, 1L, min)
  gross <- plant * p$growth_rate[plan$producer] * limitation
  scale <- p$nutrient_concentration * as.numeric(gross)
  used <- available > 0
  scale[used] <- scale[used] / available[used]
  scale[!used] <- 0
  root_flux <- roots * scale[, m$stock_class, drop = FALSE]
  fungal_flux <- partners * scale[m$host, m$stock_class, drop = FALSE]
  demand <- m$fungal_growth * fungus / m$fungal_yield
  benefit <- NULL
  if (any(m$selectivity$strength > 0)) {
    selection <- accepted_demand(m, p$nutrient_half_saturation, root_class, fungal_class,
                                 available, limitation, demand)
    benefit <- selection$benefit
    demand <- selection$demand
  }
  payment <- demand * 0
  cost <- plant * 0
  for (i in seq_along(plant)) {
    f <- m$partners[[i]]
    requested <- sum(demand[f])
    if (requested > 0) payment[f] <- demand[f] * min(1, m$host_supply[i] * plant[i] / requested)
    cost[i] <- sum(payment[f])
  }
  list(gross = gross, available = available, limitation = limitation,
       root_flux = root_flux, fungal_flux = fungal_flux, payment = payment, benefit = benefit, cost = cost,
       nutrient_uptake = colSums(root_flux) + colSums(fungal_flux),
       fungal_derivative = m$fungal_yield * payment - m$fungal_loss * fungus)
}
