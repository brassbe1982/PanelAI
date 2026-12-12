mk <- function() {
  set.seed(1)
  d <- expand.grid(t = 1:4, id = 1:5)
  d$y <- rnorm(nrow(d)) + d$id
  d$x <- rnorm(nrow(d))
  d[sample(nrow(d)), c("id", "t", "y", "x")]
}

test_that("panel_data sorts and records structure", {
  p <- panel_data(mk(), "id", "t")
  pa <- attr(p, "panel")
  expect_s3_class(p, "panel_data")
  expect_equal(c(pa$N, pa$T, pa$n), c(5, 4, 20))
  expect_true(pa$balanced)
  expect_false(is.unsorted(p$id))
  expect_output(print(p), "balanced")
})

test_that("panel_data rejects duplicates, NA and bad columns", {
  d <- mk()
  expect_error(panel_data(rbind(d, d[1, ]), "id", "t"), "Duplicated")
  d2 <- d; d2$id[1] <- NA
  expect_error(panel_data(d2, "id", "t"), "missing")
  expect_error(panel_data(d, "firm", "t"), "not a column")
})

test_that("within and between sum to the data; within has zero entity means", {
  p <- panel_data(mk(), "id", "t")
  w <- panel_transform(p, c("y", "x"), "within")
  b <- panel_transform(p, c("y", "x"), "between")
  expect_equal(w + b, as.matrix(data.frame(y = p$y, x = p$x)), ignore_attr = TRUE, tolerance = 1e-12)
  expect_equal(max(abs(tapply(w[, "y"], p$id, mean))), 0, tolerance = 1e-12)
})

test_that("first differences are NA in the first period of each entity", {
  p <- panel_data(mk(), "id", "t")
  f <- panel_transform(p, "y", "fd")
  expect_true(all(is.na(f[p$t == 1, 1])))
  expect_equal(unname(f[2, 1]), p$y[2] - p$y[1])
})

test_that("two-way demeaning: balanced closed form equals unbalanced algorithm limit", {
  p <- panel_data(mk(), "id", "t")
  tw <- panel_transform(p, "y", "twoway")
  expect_equal(max(abs(tapply(tw[, 1], p$id, mean))), 0, tolerance = 1e-12)
  expect_equal(max(abs(tapply(tw[, 1], p$t, mean))), 0, tolerance = 1e-12)
  pu <- panel_data(unclass_panel(p)[-c(1, 7, 12), ], "id", "t")
  expect_false(attr(pu, "panel")$balanced)
  tu <- panel_transform(pu, "y", "twoway")
  expect_equal(max(abs(tapply(tu[, 1], pu$id, mean))), 0, tolerance = 1e-8)
  expect_equal(max(abs(tapply(tu[, 1], pu$t, mean))), 0, tolerance = 1e-8)
})

test_that("within transform matches plm when available", {
  skip_if_not_installed("plm")
  p <- panel_data(mk(), "id", "t")
  pd <- plm::pdata.frame(unclass_panel(p), index = c("id", "t"))
  expect_equal(as.numeric(panel_transform(p, "y", "within")),
               as.numeric(plm::Within(pd$y)), tolerance = 1e-12)
})
