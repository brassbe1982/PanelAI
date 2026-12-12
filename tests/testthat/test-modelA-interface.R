# Interface, S3 methods, data rules and error paths of the Model A estimators.

test_that("panel_lm and the wrappers agree; registry lists Model A", {
  d <- panel_B()
  pm <- panel_models()
  pm <- pm[pm$family == "A", ]
  expect_setequal(pm$model, c("pooling", "within", "between", "fd", "random",
                              "mundlak", "mg", "ccemg"))
  expect_true(all(pm$family == "A"))
  expect_equal(coef(panel_lm(f0, d, "id", "t", model = "within", effect = "twoways")),
               coef(panel_fe(f0, d, "id", "t", effect = "twoways")))
  expect_equal(coef(panel_lm(f0, d, "id", "t", model = "random")),
               coef(panel_re(f0, d, "id", "t")))
  expect_error(panel_lm(f0, d, "id", "t", model = "nope"), "Unknown model")
  expect_error(panel_lm(f0, d, "id", "t", model = "mg", vcov = "cluster"),
               "not available")
  expect_error(panel_pooled(f0, d, "id", "t", vcov = "hc3"), "must be one of")
})

test_that("a panel_data object can be passed without id and time", {
  d <- panel_U()
  p <- panel_data(d, "id", "t")
  expect_equal(coef(panel_fe(f0, p)), coef(panel_fe(f0, d, "id", "t")))
  expect_error(panel_fe(f0, d), "required")
  expect_error(panel_fe(y ~ x1 + zz, d, "id", "t"), "not found")
})

test_that("fits have class panelai_fit and the documented components", {
  d <- panel_U()
  fits <- list(panel_pooled(f0, d, "id", "t"), panel_fe(f0, d, "id", "t"),
               panel_between(f0, d, "id", "t"), panel_fd(f0, d, "id", "t"),
               panel_re(f0, d, "id", "t"), panel_mundlak(f0, d, "id", "t"),
               panel_mg(f0, panel_L(), "id", "t"), panel_ccemg(f0, panel_L(), "id", "t"))
  for (m in fits) {
    expect_s3_class(m, "panelai_fit")
    expect_true(all(c("coefficients", "vcov", "vcov_type", "residuals",
                      "df.residual", "nobs", "N", "Ti", "balanced", "model",
                      "call", "formula") %in% names(m)))
    expect_equal(nobs(m), m$nobs)
    expect_equal(coef(m), m$coefficients)
    expect_equal(dim(vcov(m)), rep(length(coef(m)), 2))
    expect_output(print(m), "Coefficients")
    s <- summary(m)
    expect_s3_class(s, "summary.panelai_fit")
    expect_output(print(s), "Estimate")
  }
  expect_true(grepl("z value", paste(capture.output(print(summary(fits[[5]]))),
                                     collapse = " ")))
  expect_true(grepl("t value", paste(capture.output(print(summary(fits[[1]]))),
                                     collapse = " ")))
  expect_s3_class(fits[[2]], "panelai_within")
  expect_equal(length(fits[[5]]$theta), nobs(fits[[5]]))
  expect_length(panel_re(f0, panel_B(), "id", "t")$theta, 1)
})

test_that("vcov(type =) recomputes the variance; summary uses it", {
  d <- panel_U()
  m0 <- panel_re(f0, d, "id", "t")
  m1 <- panel_re(f0, d, "id", "t", vcov = "cluster")
  expect_equal(vcov(m0, type = "cluster"), vcov(m1))
  expect_equal(vcov(m1, type = "conventional"), vcov(m0))
  s <- summary(m0, type = "cluster_ss")
  expect_equal(s$vcov_type, "cluster_ss")
  expect_equal(unname(s$coefficients[, 2]), unname(sqrt(diag(vcov(m0, type = "cluster_ss")))))
  expect_error(vcov(panel_mg(f0, panel_L(), "id", "t"), type = "cluster"), "not available")
})

test_that("fitted values: within includes the effects, RE is the linear predictor", {
  d <- srt(panel_U())
  fe <- panel_fe(f0, d, "id", "t")
  l <- stats::lm(y ~ x1 + x2 + factor(id), d)
  expect_lt(md(fitted(fe), fitted(l)), 1e-10)
  re <- panel_re(f0, d, "id", "t")
  expect_lt(md(fitted(re), cbind(1, d$x1, d$x2) %*% coef(re)), 1e-12)
})

test_that("predict with newdata", {
  d <- panel_U()
  nd <- data.frame(id = c(1, 2, 99), x1 = c(0, 1, 2), x2 = c(1, 0, 0))
  po <- panel_pooled(f0, d, "id", "t")
  expect_equal(predict(po, nd), unname(drop(cbind(1, nd$x1, nd$x2) %*% coef(po))))
  fe <- panel_fe(f0, d, "id", "t")
  p <- predict(fe, nd)
  expect_equal(p[1:2], unname(drop(cbind(nd$x1, nd$x2)[1:2, ] %*% coef(fe)) +
                                fe$fixef[c("1", "2")]))
  expect_true(is.na(p[3]))
  expect_error(predict(fe, nd[, -1]), "entity column")
  expect_error(predict(panel_fd(f0, d, "id", "t"), nd), "not available")
  re <- panel_re(f0, d, "id", "t")
  expect_length(predict(re, nd), 3)
})

test_that("estimation sample: rows with NA are dropped and N, Ti recomputed", {
  d <- srt(panel_B())
  d$x2[d$id == 3] <- NA
  d$y[1:2] <- NA
  fe <- panel_fe(f0, d, "id", "t")
  expect_equal(fe$N, 29)
  expect_equal(nobs(fe), 360 - 12 - 2)
  expect_false(fe$balanced)
  expect_equal(unname(fe$Ti["1"]), 10)
  dd <- d[stats::complete.cases(d[, c("y", "x1", "x2")]), ]
  expect_equal(coef(fe), coef(panel_fe(f0, dd, "id", "t")))
})

test_that("intercept rules and dropped time-invariant regressors", {
  d <- panel_B()
  for (fn in list(panel_re, panel_between, panel_mundlak))
    expect_error(fn(y ~ x1 + x2 - 1, d, "id", "t"), "requires an intercept")
  expect_message(panel_fd(y ~ x1 + x2 + w, d, "id", "t"), "Time-invariant")
  fd <- suppressMessages(panel_fd(y ~ x1 + x2 + w, d, "id", "t"))
  expect_equal(names(coef(fd)), c("(Intercept)", "x1", "x2"))
  expect_error(suppressMessages(panel_fe(y ~ w, d, "id", "t")), "time-varying")
  re <- panel_re(y ~ x1 + x2 + w, d, "id", "t")
  expect_true("w" %in% names(coef(re)))
  # factor regressors are expanded by model.matrix
  d$g3 <- factor(d$t %% 3)
  m <- panel_pooled(y ~ x1 + g3, d, "id", "t")
  expect_equal(names(coef(m)), c("(Intercept)", "x1", "g31", "g32"))
})

test_that("aliased columns are dropped and reported", {
  d <- panel_B()
  d$x3 <- 2 * d$x1
  m <- panel_pooled(y ~ x1 + x2 + x3, d, "id", "t")
  expect_equal(m$aliased, "x3")
  expect_output(print(m), "Aliased")
  fe2 <- panel_fe(y ~ x1 + x2 + factor(t), d, "id", "t", effect = "twoways")
  expect_true(all(grepl("factor", fe2$aliased)))
  expect_equal(coef(fe2), coef(panel_fe(f0, d, "id", "t", effect = "twoways")))
})

test_that("two-way within on a disconnected panel uses N + T - c and warns", {
  set.seed(15)
  d <- data.frame(id = rep(1:6, each = 3), t = c(rep(1:3, 3), rep(4:6, 3)))
  d$x <- rnorm(18)
  d$y <- d$x + rnorm(18)
  expect_warning(m <- panel_fe(y ~ x, d, "id", "t", effect = "twoways"),
                 "connected components")
  expect_equal(m$components, 2L)
  expect_equal(df.residual(m), 18 - (6 + 6 - 2) - 1)
  l <- stats::lm(y ~ x + factor(id) + factor(t), d)
  expect_lt(md(coef(m), coef(l)["x"]), 1e-8)
  expect_equal(df.residual(m), df.residual(l))
})

test_that("mean group minimum Ti rules", {
  d <- srt(panel_L())
  short <- d[!(d$id == 1 & d$t > 3), ]
  expect_error(panel_mg(f0, short, "id", "t"), "k \\+ 1 = 4.*Ti >= p \\+ 2.*min Ti is 3")
  cce6 <- d[!(d$id == 1 & d$t > 6), ]
  expect_warning(panel_ccemg(f0, cce6, "id", "t"), "Ti = k = 6")
  cce5 <- d[!(d$id == 1 & d$t > 5), ]
  expect_error(panel_ccemg(f0, cce5, "id", "t"), "Ti >= 2p \\+ 2")
  expect_error(panel_mg(y ~ x1 + x2 + w, d, "id", "t"), "rank deficient")
})

test_that("Hausman interface: warnings, errors and the pd flag", {
  B <- panel_B()
  fe <- panel_fe(f0, B, "id", "t")
  re <- panel_re(f0, B, "id", "t")
  expect_warning(h <- panel_hausman(fe, re), "not positive definite")
  expect_false(h$pd)
  expect_s3_class(h, "htest")
  hs <- panel_hausman(panel_fe(f0, panel_S(), "id", "t"), panel_re(f0, panel_S(), "id", "t"))
  expect_true(hs$pd)
  expect_error(panel_hausman(fe, 1), "panelai_fit")
  expect_error(panel_hausman(f0, B, "id", "t", vcov = "cluster"), "contrast form")
  r <- panel_hausman(f0, B, "id", "t", method = "regression", vcov = "cluster_ss")
  expect_equal(r$vcov_type, "cluster_ss")
  expect_equal(names(r$estimate), c("x1.mean", "x2.mean"))
  expect_output(print(r), "Mundlak form")
})

test_that("CD test interface", {
  expect_error(panel_cd(panel_between(f0, panel_B(), "id", "t")), "period index")
  S <- panel_S()
  expect_warning(cd <- panel_cd(f0, S, "id", "t"), "within residuals")
  expect_s3_class(cd, "htest")
  fd <- panel_fd(f0, panel_L(), "id", "t")
  expect_true(is.finite(panel_cd(fd)$statistic))
})

test_that("two-way transform rescales columns: large units still converge", {
  d <- panel_U()
  d$x1 <- d$x1 * 1e6
  m <- panel_fe(f0, d, "id", "t", effect = "twoways")
  m0 <- panel_fe(f0, panel_U(), "id", "t", effect = "twoways")
  expect_lt(abs(coef(m)[["x1"]] * 1e6 - coef(m0)[["x1"]]), 1e-8)
})
