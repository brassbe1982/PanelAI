# Estimators of Model A against plm (tolerance 1e-8).
tol <- 1e-8

pdf <- function(d) plm::pdata.frame(d, index = c("id", "t"))

BUS <- function() list(B = panel_B(), U = panel_U(), S = panel_S())

test_that("pooled OLS matches plm (B, U, S)", {
  skip_if_not_installed("plm")
  for (d in BUS()) {
    m <- plm::plm(f0, pdf(d), model = "pooling")
    a <- panel_pooled(f0, d, "id", "t")
    expect_lt(md(coef(a), coef(m)), tol)
    expect_lt(md(vcov(a), vcov(m)), tol)
    expect_lt(md(residuals(a), residuals(m)), tol)
    expect_equal(df.residual(a), df.residual(m))
  }
})

test_that("one-way within matches plm (B, U, S)", {
  skip_if_not_installed("plm")
  for (d in BUS()) {
    m <- plm::plm(f0, pdf(d), model = "within")
    a <- panel_fe(f0, d, "id", "t")
    expect_lt(md(coef(a), coef(m)), tol)
    expect_lt(md(vcov(a), vcov(m)), tol)
    expect_lt(md(residuals(a), residuals(m)), tol)
    expect_equal(df.residual(a), df.residual(m))
    expect_lt(md(a$fixef, plm::fixef(m)), tol)
  }
})

test_that("two-way within matches plm (B, U, S)", {
  skip_if_not_installed("plm")
  for (d in BUS()) {
    m <- plm::plm(f0, pdf(d), model = "within", effect = "twoways")
    a <- panel_fe(f0, d, "id", "t", effect = "twoways")
    expect_lt(md(coef(a), coef(m)), tol)
    expect_lt(md(vcov(a), vcov(m)), tol)
    expect_equal(df.residual(a), df.residual(m))
    # second check: slope coefficients of the dummy-variable regression
    l <- stats::lm(y ~ x1 + x2 + factor(id) + factor(t), data = d)
    expect_lt(md(coef(a), coef(l)[c("x1", "x2")]), tol)
  }
})

test_that("between matches plm (B, U, S)", {
  skip_if_not_installed("plm")
  for (d in BUS()) {
    m <- plm::plm(f0, pdf(d), model = "between")
    a <- panel_between(f0, d, "id", "t")
    expect_lt(md(coef(a), coef(m)), tol)
    expect_lt(md(vcov(a), vcov(m)), tol)
    expect_equal(df.residual(a), df.residual(m))
  }
})

test_that("first difference matches plm, with and without intercept (B, U, S)", {
  skip_if_not_installed("plm")
  for (d in BUS()) {
    for (f in list(f0, y ~ x1 + x2 - 1)) {
      m <- plm::plm(f, pdf(d), model = "fd")
      a <- panel_fd(f, d, "id", "t")
      expect_lt(md(coef(a), coef(m)), tol)
      expect_lt(md(vcov(a), vcov(m)), tol)
      expect_lt(md(residuals(a), residuals(m)), tol)
      expect_equal(df.residual(a), df.residual(m))
    }
  }
})

test_that("random effects (Swamy-Arora) matches plm (B, U, S)", {
  skip_if_not_installed("plm")
  for (d in BUS()) {
    m <- plm::plm(f0, pdf(d), model = "random", random.method = "swar")
    a <- panel_re(f0, d, "id", "t")
    expect_lt(md(coef(a), coef(m)), tol)
    expect_lt(md(vcov(a), vcov(m)), tol)
    expect_lt(md(residuals(a), residuals(m)), tol)
    expect_equal(df.residual(a), df.residual(m))
    expect_lt(md(a$sigma2, m$ercomp$sigma2), tol)
    expect_equal(names(a$sigma2), names(m$ercomp$sigma2))
    expect_equal(length(a$theta), length(m$ercomp$theta))
    expect_lt(md(a$theta, m$ercomp$theta), tol)
  }
})

test_that("cluster-robust variances match plm::vcovHC (B, U, S, H)", {
  skip_if_not_installed("plm")
  specs <- list(list("pooling", NULL), list("within", "individual"),
                list("within", "twoways"), list("fd", NULL), list("random", NULL))
  H <- panel_H()
  expect_equal(min(table(H$id)), 1L)        # singleton: G(fd) < N, G(within) = N
  expect_gt(sum(table(H$id) == 2L), 0)
  for (d in c(BUS(), list(H = H))) {
    pd <- pdf(d)
    for (s in specs) {
      m <- if (is.null(s[[2]])) plm::plm(f0, pd, model = s[[1]]) else
        plm::plm(f0, pd, model = s[[1]], effect = s[[2]])
      args <- list(f0, d, "id", "t", model = s[[1]])
      if (!is.null(s[[2]])) args$effect <- s[[2]]
      a1 <- do.call(panel_lm, c(args, vcov = "cluster"))
      a2 <- do.call(panel_lm, c(args, vcov = "cluster_ss"))
      expect_lt(md(vcov(a1), plm::vcovHC(m)), tol)
      expect_lt(md(vcov(a2), plm::vcovHC(m, type = "sss")), tol)
      a0 <- do.call(panel_lm, args)
      expect_lt(md(vcov(a0, type = "cluster"), plm::vcovHC(m)), tol)
    }
  }
})

test_that("classical Hausman test matches plm::phtest (B, U, S)", {
  skip_if_not_installed("plm")
  for (d in BUS()) {
    pd <- pdf(d)
    ph <- plm::phtest(plm::plm(f0, pd, model = "within"),
                      plm::plm(f0, pd, model = "random"))
    h <- muffle_pd(panel_hausman(panel_fe(f0, d, "id", "t"), panel_re(f0, d, "id", "t")))
    expect_lt(abs(h$statistic - ph$statistic), tol)
    expect_equal(unname(h$parameter), unname(ph$parameter))
    expect_lt(abs(h$p.value - ph$p.value), tol)
    h2 <- muffle_pd(panel_hausman(f0, d, "id", "t"))
    expect_lt(abs(h2$statistic - ph$statistic), tol)
  }
})

test_that("regression Hausman test matches phtest(method = 'aux')", {
  skip_if_not_installed("plm")
  vfun <- list(conventional = NULL, cluster = plm::vcovHC,
               cluster_ss = function(x) plm::vcovHC(x, type = "sss"))
  pan <- BUS()
  for (nm in names(pan)) {
    d <- pan[[nm]]
    pd <- pdf(d)
    ai <- if (nm == "U") "constant" else c("quasi", "constant")
    for (vt in names(vfun)) {
      ph <- plm::phtest(f0, data = pd, method = "aux", vcov = vfun[[vt]])
      for (a in ai) {
        h <- panel_hausman(f0, d, "id", "t", method = "regression", vcov = vt,
                           aux_intercept = a)
        expect_lt(abs(h$statistic - ph$statistic), tol)
        expect_equal(unname(h$parameter), unname(ph$parameter))
        expect_lt(abs(h$p.value - ph$p.value), tol)
      }
    }
  }
})

test_that("Mundlak matches plm random effects with mean columns (B, S)", {
  skip_if_not_installed("plm")
  for (d in list(panel_B(), panel_S())) {
    d$x1b <- stats::ave(d$x1, d$id)
    d$x2b <- stats::ave(d$x2, d$id)
    m <- plm::plm(y ~ x1 + x2 + x1b + x2b, pdf(d), model = "random",
                  random.method = "swar")
    a <- panel_mundlak(f0, d, "id", "t")
    expect_lt(md(coef(a), coef(m)), tol)
    expect_lt(md(vcov(a), vcov(m)), tol)
    expect_lt(md(a$sigma2, m$ercomp$sigma2), tol)
    expect_lt(md(a$theta, m$ercomp$theta), tol)
    expect_lt(md(vcov(a, type = "cluster"), plm::vcovHC(m)), tol)
    expect_lt(md(vcov(a, type = "cluster_ss"), plm::vcovHC(m, type = "sss")), tol)
  }
})

test_that("mean group and CCE mean group match plm::pmg (L, LU)", {
  skip_if_not_installed("plm")
  plm <- plm::plm  # pmg() and pcdtest() evaluate a call to plm() in the caller
  for (d in list(panel_L(), panel_LU())) {
    pd <- pdf(d)
    m <- plm::pmg(f0, pd, model = "mg")
    a <- panel_mg(f0, d, "id", "t")
    expect_lt(md(coef(a), coef(m)), tol)
    expect_equal(names(coef(a)), names(coef(m)))
    expect_lt(md(vcov(a), vcov(m)), tol)
    expect_lt(md(a$indcoef, m$indcoef), tol)
    m <- plm::pmg(f0, pd, model = "cmg")
    a <- panel_ccemg(f0, d, "id", "t")
    expect_lt(md(coef(a), coef(m)), tol)
    expect_equal(names(coef(a)), names(coef(m)))
    expect_lt(md(vcov(a), vcov(m)), tol)
    expect_lt(md(a$indcoef, m$indcoef), tol)
  }
})

test_that("CD test matches plm::pcdtest (L, LU)", {
  skip_if_not_installed("plm")
  plm <- plm::plm  # pmg() and pcdtest() evaluate a call to plm() in the caller
  for (d in list(panel_L(), panel_LU())) {
    pd <- pdf(d)
    p1 <- plm::pcdtest(f0, data = pd, test = "cd")
    a1 <- panel_cd(f0, d, "id", "t")
    expect_lt(abs(a1$statistic - p1$statistic), tol)
    expect_lt(abs(a1$p.value - p1$p.value), tol)
    p2 <- plm::pcdtest(plm::plm(f0, pd, model = "within"), test = "cd")
    a2 <- panel_cd(panel_fe(f0, d, "id", "t"))
    expect_lt(abs(a2$statistic - p2$statistic), tol)
    expect_lt(abs(a2$p.value - p2$p.value), tol)
  }
})

test_that("time-invariant regressor: within, between, random, Hausman (B, U)", {
  skip_if_not_installed("plm")
  fw <- y ~ x1 + x2 + w
  for (d in list(panel_B(), panel_U())) {
    pd <- pdf(d)
    for (mod in c("within", "between", "random")) {
      m <- plm::plm(fw, pd, model = mod)
      a <- suppressMessages(panel_lm(fw, d, "id", "t", model = mod))
      expect_lt(md(coef(a), coef(m)), tol)
      expect_lt(md(vcov(a), vcov(m)), tol)
      expect_equal(df.residual(a), df.residual(m))
    }
    expect_message(panel_fe(fw, d, "id", "t"), "Time-invariant regressors dropped")
    ph <- plm::phtest(plm::plm(fw, pd, model = "within"), plm::plm(fw, pd, model = "random"))
    h <- muffle_pd(panel_hausman(suppressMessages(panel_fe(fw, d, "id", "t")),
                                 panel_re(fw, d, "id", "t")))
    expect_lt(abs(h$statistic - ph$statistic), tol)
    expect_equal(unname(h$parameter), 2)
    expect_equal(unname(ph$parameter), 2)
  }
})

test_that("plm match with NA, a factor regressor and a log() term (H)", {
  skip_if_not_installed("plm")
  d <- panel_H()
  set.seed(17)
  d$z <- exp(d$x1)
  d$f3 <- factor(sample(c("a", "b", "c"), nrow(d), replace = TRUE))
  d$x2[sample(nrow(d), 15)] <- NA
  d$y[sample(nrow(d), 5)] <- NA
  f <- y ~ log(z) + x2 + f3
  pd <- pdf(d)
  for (mod in c("pooling", "within", "between", "fd", "random")) {
    m <- plm::plm(f, pd, model = mod)
    a <- panel_lm(f, d, "id", "t", model = mod)
    expect_lt(md(coef(a), coef(m)), tol)
    expect_equal(names(coef(a)), names(coef(m)))
    expect_lt(md(vcov(a), vcov(m)), tol)
    expect_equal(df.residual(a), df.residual(m))
  }
})
