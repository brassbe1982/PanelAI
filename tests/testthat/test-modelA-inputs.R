# Regression tests of Model A: scaling of regressors, input validation, Hausman
# test inputs and prediction.

test_that("a regressor in small units (x * 1e-9) stays time-varying", {
  B <- panel_B()
  B$x1s <- B$x1 * 1e-9
  fs <- frame_of(B, y ~ x1s + x2 + w)
  expect_equal(colnames(fs$Z)[fs$tv_cols], c("x1s", "x2"))
  expect_equal(colnames(fs$Z)[fs$ti_cols], "w")
  for (fn in list(panel_fe, panel_re, panel_mundlak, panel_pooled, panel_fd)) {
    a <- suppressMessages(fn(y ~ x1 + x2, B, "id", "t"))
    b <- suppressMessages(fn(y ~ x1s + x2, B, "id", "t"))
    expect_lt(abs(coef(b)[["x1s"]] * 1e-9 - coef(a)[["x1"]]), 1e-8)
    expect_lt(abs(coef(b)[["x2"]] - coef(a)[["x2"]]), 1e-8)
    expect_equal(df.residual(b), df.residual(a))
  }
  re <- panel_re(y ~ x1s + x2, B, "id", "t")
  expect_lt(md(re$sigma2, panel_re(f0, B, "id", "t")$sigma2), 1e-8)
  mu <- panel_mundlak(y ~ x1s + x2, B, "id", "t")
  fe <- panel_fe(y ~ x1s + x2, B, "id", "t")
  expect_lt(abs(coef(mu)[["x1s"]] - coef(fe)[["x1s"]]) * 1e-9, 1e-10)
  h <- panel_hausman(y ~ x1s + x2, B, "id", "t", method = "regression")
  h0 <- panel_hausman(f0, B, "id", "t", method = "regression")
  expect_lt(abs(h$statistic - h0$statistic), 1e-6)
})

test_that("a time-invariant regressor with a large level (5e9) is dropped", {
  for (d in list(panel_B(), panel_U())) {
    d$pop <- d$w * 1e9 + 5e9
    fs <- frame_of(d, y ~ x1 + x2 + pop)
    expect_equal(colnames(fs$Z)[fs$ti_cols], "pop")
    expect_message(fe <- panel_fe(y ~ x1 + x2 + pop, d, "id", "t"), "pop")
    few <- suppressMessages(panel_fe(y ~ x1 + x2 + w, d, "id", "t"))
    expect_equal(names(coef(fe)), c("x1", "x2"))
    expect_equal(df.residual(fe), df.residual(few))
    h <- muffle_pd(panel_hausman(y ~ x1 + x2 + pop, d, "id", "t"))
    expect_equal(unname(h$parameter), 2)
    rp <- panel_re(y ~ x1 + x2 + pop, d, "id", "t")
    rw <- panel_re(y ~ x1 + x2 + w, d, "id", "t")
    expect_lt(md(rp$sigma2, rw$sigma2), 1e-8)
    expect_lt(md(coef(rp)[c("x1", "x2")], coef(rw)[c("x1", "x2")]), 1e-6)
  }
})

test_that("an additive offset does not make a two-way regressor look null", {
  U <- panel_U()
  m0 <- panel_fe(f0, U, "id", "t", effect = "twoways")
  for (off in c(1e6, 1e9)) {
    Uo <- U
    Uo$x1 <- Uo$x1 + off
    m <- panel_fe(f0, Uo, "id", "t", effect = "twoways")
    expect_equal(names(coef(m)), c("x1", "x2"))
    expect_length(m$aliased, 0)
    expect_lt(md(coef(m), coef(m0)), if (off < 1e7) 1e-8 else 1e-5)
  }
})

test_that("a registered multivariate model with its own variance types", {
  fit_mvtoy <- function(fs, vcov, scale = 1, ...) {
    Y <- fs$Y
    f <- ls_fit(Y[, 1L], fs$Z, fs$g)
    V <- if (vcov == "opg") ls_vcov(f, "cluster", 1) * scale else
      ls_vcov(f, "conventional", fs$n - ncol(fs$Z))
    finish_fit(fs, "mvtoy", f, fs$n - ncol(fs$Z), vcov, "z", fitted = Y[, 1L] - f$e,
               V = V, extra = list(K = fs$K, outcomes = colnames(Y)))
  }
  vfun <- function(object, type) {
    if (type == "opg") ls_vcov(object$ls, "cluster", 1) else
      ls_vcov(object$ls, "conventional", object$df.residual)
  }
  register_panel_model("mvtoy", fit_mvtoy, "MV toy", "z",
                       vcov = c("opg", "hessian"), vcov_fun = vfun,
                       multivariate = TRUE, family = "B")
  on.exit(rm(list = "mvtoy", envir = .panel_registry), add = TRUE)
  d <- srt(panel_U())
  set.seed(16)
  d$y2 <- d$y + rnorm(nrow(d))
  d$y2[c(3, 50)] <- NA
  d$y[7] <- NA
  m <- panel_lm(cbind(y, y2) ~ x1 + x2, d, "id", "t", model = "mvtoy")
  expect_s3_class(m, "panelai_mvtoy")
  expect_equal(m$vcov_type, "opg")                 # first declared type
  expect_equal(m$K, 2L)
  expect_equal(m$outcomes, c("y", "y2"))
  expect_equal(nobs(m), nrow(d) - 3)               # listwise over outcomes
  m2 <- panel_lm(cbind(y, y2) ~ x1 + x2, d, "id", "t", model = "mvtoy",
                 vcov = "hessian", scale = 2)
  expect_equal(vcov(m, type = "hessian"), vcov(m2))
  expect_error(panel_lm(cbind(y, y2) ~ x1, d, "id", "t", model = "mvtoy",
                        vcov = "conventional"), "not available")
  expect_error(vcov(m, type = "cluster"), "not available")
  expect_error(panel_lm(cbind(y, y2) ~ x1, d, "id", "t", model = "mvtoy", scl = 2),
               "Unknown option")
  expect_true("mvtoy" %in% panel_models()$model)
  expect_true(panel_models()$multivariate[panel_models()$model == "mvtoy"])
  # univariate models still reject a cbind() response
  expect_error(panel_fe(cbind(y, y2) ~ x1, d, "id", "t"), "multivariate")
})

test_that("Model A input validation", {
  U <- panel_U()
  expect_error(panel_pooled(y ~ x1 + offset(x2), U, "id", "t"), "offset")
  expect_error(panel_lm(f0, U, "id", "t", model = "mundlak", thta = "pooled"),
               "Unknown option.*thta")
  expect_error(panel_lm(f0, U, "id", "t", model = "within", efect = "twoways"),
               "Unknown option.*efect")
  expect_error(panel_lm(f0, U, "id", "t", model = "pooling", effect = "twoways"),
               "Available: none")
  expect_equal(panel_lm(f0, U, "id", "t", model = "mundlak", theta = "pooled")$theta_method,
               "pooled")
  Ui <- U
  Ui$x1[3] <- Inf
  expect_error(panel_fe(f0, Ui, "id", "t"), "Infinite values in regressor\\(s\\): x1")
  expect_error(panel_pooled(y ~ ., U, "id", "t"), "not supported")
  Uf <- U
  Uf$yf <- factor(Uf$y > 0)
  expect_error(panel_pooled(yf ~ x1, Uf, "id", "t"), "must be numeric")
})

test_that("the contrast Hausman test needs a within and a random effects fit", {
  U <- panel_U()
  fe <- panel_fe(f0, U, "id", "t")
  re <- panel_re(f0, U, "id", "t")
  expect_error(panel_hausman(panel_pooled(f0, U, "id", "t"),
                             panel_between(f0, U, "id", "t")), "one-way within")
  expect_error(panel_hausman(panel_fe(f0, U, "id", "t", effect = "twoways"), re),
               "one-way within")
  h <- muffle_pd(panel_hausman(fe, re))
  expect_message(hs <- muffle_pd(panel_hausman(re, fe)), "swapped")
  expect_equal(hs$statistic, h$statistic)
})

test_that("numeric-looking character periods warn", {
  dc <- mk_panel(8, 12, seed = 31)
  dc$t <- as.character(dc$t)
  expect_warning(panel_data(dc, "id", "t"), "lexically")
  expect_warning(panel_fd(f0, dc, "id", "t"), "lexically")
  df <- mk_panel(8, 3, seed = 31)
  df$t <- as.character(df$t)                # "1" < "2" < "3": no warning
  expect_silent(panel_data(df, "id", "t"))
  dl <- mk_panel(8, 3, seed = 31)
  dl$t <- c("a", "b", "c")[dl$t]
  expect_silent(panel_data(dl, "id", "t"))
})

test_that("mean group messages state k correctly without an intercept", {
  d <- srt(panel_L())
  s <- d[!(d$id == 1 & d$t > 2), ]
  expect_error(panel_mg(y ~ x1 + x2 - 1, s, "id", "t"),
               "Ti >= k \\+ 1 = 3 .*k = 2 coefficients")
  s5 <- d[!(d$id == 1 & d$t > 5), ]
  expect_warning(panel_ccemg(y ~ x1 + x2 - 1, s5, "id", "t"), "Ti = k = 5")
})

test_that("predict matches numeric entity ids of either storage type", {
  U <- panel_U()
  U$id <- U$id * 1e5
  fe <- panel_fe(f0, U, "id", "t")
  p1 <- predict(fe, data.frame(id = 1e5, x1 = 0, x2 = 0))
  p2 <- predict(fe, data.frame(id = 100000L, x1 = 0, x2 = 0))
  expect_false(is.na(p1))
  expect_equal(p1, p2)
  expect_equal(p1, unname(fe$fixef[1]))
  Uc <- panel_U()
  Uc$id <- paste0("firm", Uc$id)
  fc <- panel_fe(f0, Uc, "id", "t")
  expect_equal(predict(fc, data.frame(id = "firm2", x1 = 0, x2 = 0)),
               unname(fc$fixef["firm2"]))
})
