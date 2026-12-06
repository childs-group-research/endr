test_that("profiles, tables and matrices resolve on independent actor and stock axes", {
  web <- food_web(list(clover = character(), ryegrass = character()))
  stocks <- c(nitrate = "N", labile = "P", bound = "P")
  fungi <- c(f1 = "clover", f2 = "clover")
  spec <- model_spec(web, nutrient_stocks(stocks), fungal_hosts(fungi))
  roots <- matrix(c(1, 1, 1, 1, 0, 0), 2, dimnames = list(c("clover", "ryegrass"), names(stocks)))
  fungal <- matrix(c(0, 0, 0, 0.2, 0.8, 0.4), 2, dimnames = list(names(fungi), names(stocks)))
  access <- function(r, f) build_model(spec + root_access(r) + fungal_access(f))$mycorrhiza
  a <- access(c(labile = 1, nitrate = 1), list(f2 = c(bound = .4, labile = .2), f1 = c(bound = .8)))
  expect_identical(as.matrix(a$root_access), roots)
  expect_identical(as.matrix(a$fungal_access), fungal)
  edges <- function(m, actor) {
    pos <- which(m > 0, arr.ind = TRUE)
    d <- data.frame(stock = colnames(m)[pos[, 2]], actor = rownames(m)[pos[, 1]], value = m[pos])
    names(d)[2L] <- actor
    d[rev(seq_len(nrow(d))), ]
  }
  for (b in list(access(edges(roots, "producer"), edges(fungal, "fungus")),
                 access(roots[2:1, 3:1], Matrix::Matrix(fungal[, 3:1], sparse = TRUE)),
                 access(unname(roots), unname(fungal)))) {
    expect_identical(b$root_access, a$root_access)
    expect_identical(b$fungal_access, a$fungal_access)
  }
  expect_equal(sum(access(list(clover = c(labile = 2)), list())$root_access), 2)
  expect_equal(sum(access(list(), list())$fungal_access), 0)
  for (bad in list(c(unknown = 1), list(grass = c(nitrate = 1)), c(1, 1), c(nitrate = -1),
                   c(nitrate = Inf), c(nitrate = NA_real_), c(a = 1, a = 1), matrix(1, 1, 1),
                   data.frame(producer = "clover", stock = "bound", value = c(0, 1)))) {
    expect_error(access(bad, list()), class = "end_input_error")
  }
})
