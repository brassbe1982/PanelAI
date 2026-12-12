# Test panels of Model A (one generator, fixed seeds).
mk_panel <- function(N, TT, unbal = FALSE, seed = 1, drop = 0.25, sd_alpha = 1) {
  set.seed(seed)
  d <- expand.grid(t = 1:TT, id = 1:N)
  a <- sd_alpha * rnorm(N)[d$id]; f <- rnorm(TT)[d$t]  # sd_alpha = 0: no entity effect
  d$w  <- rnorm(N)[d$id]                               # time-invariant regressor
  d$x1 <- 0.6 * a + rnorm(nrow(d)) + 0.5 * f           # correlated with the entity effect
  d$x2 <- rnorm(nrow(d)) - 0.3 * a
  d$y  <- 1 + 0.5 * d$x1 - 0.8 * d$x2 + a + 0.7 * f + rnorm(nrow(d))
  if (unbal) {
    d <- d[-sample(nrow(d), round(drop * nrow(d))), ]
    d <- d[ave(d$t, d$id, FUN = length) >= 2, ]
  }
  d[sample(nrow(d)), ]                                 # shuffled: estimators must sort
}

panel_B  <- function() mk_panel(30, 12)
panel_U  <- function() mk_panel(30, 12, unbal = TRUE, seed = 2)
panel_S  <- function() mk_panel(40, 2, seed = 3)
panel_L  <- function() mk_panel(25, 20, seed = 7)
panel_LU <- function() { L <- panel_L(); set.seed(8); L[-sample(nrow(L), 60), ] }
panel_D  <- function() mk_panel(30, 12, seed = 5, sd_alpha = 0)
panel_DU <- function() mk_panel(30, 12, unbal = TRUE, seed = 5, sd_alpha = 0)
# Heavy unbalance: 55% of rows dropped, Ti from 1 to 6, with
# one singleton entity and entities with Ti = 2 (fd clusters G < N).
panel_H <- function() {
  d <- mk_panel(60, 9, unbal = TRUE, seed = 41, drop = 0.55)
  rbind(d, data.frame(t = 4, id = 61, w = 0.2, x1 = -0.4, x2 = 0.9, y = 0.6))
}

f0 <- y ~ x1 + x2
srt <- function(d) { d <- d[order(d$id, d$t), ]; rownames(d) <- NULL; d }

# Maximum absolute difference, ignoring names and pseries classes.
md <- function(a, b) {
  a <- unclass(a); b <- unclass(b)
  if (is.null(dim(a)) || is.null(dim(b)))
    return(max(abs(as.numeric(a) - as.numeric(b))))
  max(abs(unname(as.matrix(a)) - unname(as.matrix(b))))
}

# The contrast Hausman test warns when V_W - V_RE is not positive definite,
# which happens on panels B and U; tests that only compare numbers muffle it.
muffle_pd <- function(expr) {
  withCallingHandlers(expr, warning = function(w) {
    if (grepl("not positive definite", conditionMessage(w)))
      invokeRestart("muffleWarning")
  })
}

frame_of <- function(d, f = f0) panel_frame(f, d, "id", "t")
