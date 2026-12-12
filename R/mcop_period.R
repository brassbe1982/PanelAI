# ---------------------------------------------------------------------------
# Model B reference: period contributions l_it(b).
#   K = 2: rectangle probabilities of the pair copula, with the reflection
#          of upper-tail cells
#   K = 3: D-vine on the latent scale with a pivot, pivot integral by
#          the composite Gauss-Legendre rules S and D
# All period contributions are returned as log l_it, floored at log(1e-300)
# (boundary rules); NaN is never floored, so that a bug cannot hide.
# ---------------------------------------------------------------------------

.mcop_floor <- log(1e-300)

.mcop_apply_floor <- function(ll) {
  i <- which(!is.nan(ll) & ll < .mcop_floor)
  ll[i] <- .mcop_floor
  attr(ll, "n_floor") <- length(i)
  ll
}

# log(h(upper) - h(lower)) of two h-values, on the smaller tail:
# if both log h exceed log 0.5, (1 - h(lower)) - (1 - h(upper)).
.mcop_loghdiff <- function(hu, hl) {
  n <- length(hu$lu)
  out <- numeric(n)
  both <- hu$lu > log(0.5) & hl$lu > log(0.5)
  out[both] <- hl$ls[both] + .mcop_log1mexp(pmin(hu$ls[both] - hl$ls[both], 0))
  nb <- !both
  out[nb] <- hu$lu[nb] + .mcop_log1mexp(pmin(hl$lu[nb] - hu$lu[nb], 0))
  out
}

# ---- composite Gauss-Legendre rule of the pivot device ---------------------
#
# Nodes for the integrals int_{zlo[r]}^{zhi[r]} f(z) dnorm(z) dz, r = 1..R.
# `bp` is an R x m matrix of break points (NA = none); points outside
# (zlo, zhi) are ignored. Between consecutive points: panels of equal width
# no wider than `maxw`; a piece wholly beyond abs(z) >= 4 is one panel when
# `tail_one`. Each panel carries the 16-point Gauss-Legendre rule. `split`
# divides every panel into that many equal panels (the accuracy check,
# rule "check").
# The number of panels of a piece of width w is
# max(1, ceiling(w / maxw - 1e-9)), so that a width of exactly 1 that carries
# rounding error is not split in two. The C++ code must use the same rule.
# Returns the row of each node, the node z and the log weight
# log(GL weight * half width) + log dnorm(z).
.mcop_pi_nodes <- function(zlo, zhi, bp = NULL, maxw = 1, tail_one = TRUE, split = 1L) {
  R <- length(zlo)
  m <- if (is.null(bp)) 0L else ncol(bp)
  pts <- c(zlo, zhi, if (m) as.vector(bp))
  rid <- c(seq_len(R), seq_len(R), rep(seq_len(R), m))
  ends <- seq_along(pts) <= 2L * R
  inside <- !is.na(pts) & pts > zlo[rid] & pts < zhi[rid]
  keep <- (ends | inside) & (zhi > zlo)[rid]
  pts <- pts[keep]
  rid <- rid[keep]
  o <- order(rid, pts)
  pts <- pts[o]
  rid <- rid[o]
  L <- length(pts)
  if (L < 2L) return(list(row = integer(0), z = numeric(0), lw = numeric(0)))
  same <- rid[-1L] == rid[-L]
  a <- pts[-L][same]
  b <- pts[-1L][same]
  srow <- rid[-L][same]
  w <- b - a
  ok <- w > 0
  a <- a[ok]
  b <- b[ok]
  w <- w[ok]
  srow <- srow[ok]
  np <- pmax(1, ceiling(w / maxw - 1e-9))
  if (tail_one) np[a >= 4 | b <= -4] <- 1
  np <- np * split
  pid <- rep(seq_along(a), np)
  k <- sequence(np) - 1L
  hw <- (w / np)[pid]
  pa <- a[pid] + k * hw
  gl <- .mcop_gauss_legendre(16L)
  ng <- length(gl$x)
  half <- rep(hw / 2, each = ng)
  z <- rep(pa + hw / 2, each = ng) + half * gl$x
  lw <- log(half * gl$w) + stats::dnorm(z, log = TRUE)
  list(row = rep(srow[pid], each = ng), z = z, lw = lw)
}

# Settings of the pivot rules. "standard" = rules S and D by row type,
# "dense" = rule D on every row. Test-only rules:
# "fine" = all break points and panels no wider than 0.02 everywhere (a
# composite reference); "nocross" = rule S without the crossing
# break points.
# Default rule: against the "fine" rule, rule S has
# errors of 2e-8 to 3e-7 on (d, d) rows of several three-outcome vines
# (cut points 0.25/0.5/0.75 or 0.1/0.5/0.9 for outcomes 1 and 3, pivot split
# at 0.4), while rule D stays below 1e-12. Rule D on every row ("dense") is
# therefore the default of the reference and of the C++ code; rule S
# ("standard") stays selectable for the comparison of the C++ code with the
# reference on the fixtures, which were exported with it.
#
# Accuracy check of the pivot integrals. A check with "rule D and panels no
# wider than 0.5" would be void: the default rule is
# already rule D, whose break points leave no piece wider than 0.5 in the
# cases measured, so that check would evaluate the same nodes, return exactly
# 0 and never warn. Rule "check" is therefore rule D with every panel halved
# (split = 2: each panel of rule D, the tail panels beyond |z| = 4
# included, carries two 16-point Gauss-Legendre panels), which is a
# different node set under either pivot_rule; delta_pivot then measures the
# panel error of the rule in use and changes when a ridge (e.g. a missed
# second crossing) lies inside a panel.
.mcop_rule_set <- function(pivot_rule) {
  switch(pivot_rule,
         standard = list(maxw = 1, tail_one = TRUE, cross = TRUE, dense = NA, split = 1L),
         dense = list(maxw = 1, tail_one = TRUE, cross = TRUE, dense = TRUE, split = 1L),
         check = list(maxw = 1, tail_one = TRUE, cross = TRUE, dense = TRUE, split = 2L),
         fine = list(maxw = 0.02, tail_one = FALSE, cross = TRUE, dense = TRUE, split = 1L),
         nocross = list(maxw = 1, tail_one = TRUE, cross = FALSE, dense = FALSE, split = 1L),
         stop("Unknown pivot rule `", pivot_rule, "`.", call. = FALSE))
}

# ---- rectangle probabilities ------------------------------------------------
# log P(U1 in (lo1, up1], U2 in (lo2, up2]) under the pair copula `cop`.
# Closed-form C: the four-term combination. Student-t: the pivot device
# PI(lo2, up2; v -> h12(up1, v) - h12(lo1, v)) with rule S, break points at
# +-qnorm of the interior limits of coordinate 1 and at +-4.
#
# Small rectangles: the four-term combination loses relative
# accuracy when the rectangle is small and away from the origin, where it is
# the difference of four C values of order one (absolute error about 1e-16,
# so a cell of 1e-12 has a relative error of 1e-4; the reflection removes this only
# for the reflected tails of the radially symmetric families). A rectangle
# below .mcop_rect_guard times its largest C term is recomputed as the
# one-dimensional integral of the h-difference (the device used for the t
# rectangle), over the coordinate with the narrower cell, so that the
# integrand is a difference of h-values at the limits of the wider cell. This
# applies to K = 2 (d, d) rows and to tree 2 of K = 3 (d, d) rows, and the C++
# code (src/period.h) applies the same rule. The integral is taken on the
# normal-score scale, so for a very narrow cell its relative error
# is about 1e-16 |z| / dz: at u = 0.97 it is 1e-11, 3e-10, 8e-9 and 3e-8 for
# cells of 1e-6, 1e-8, 1e-9 and 1e-10 (four-term combination: 4e-9, 8e-8,
# 3e-6 and 6e-6; Clayton 2). The guard integral always takes the panels of
# rule D (width at most 1, one panel beyond |z| = 4), whatever `pivot_rule`:
# with the test-only rules ("fine") a nested fine integral inside every
# guarded tree-2 rectangle of a pivot integral would be prohibitively slow,
# and rule D is already accurate to about 1e-12 there.
.mcop_rect_guard <- 1e-5

.mcop_logrect <- function(cop, lo1, up1, lo2, up2, pivot_rule = "dense") {
  if (cop$family != "t") {
    C11 <- .mcop_C(cop, up1, up2)
    C01 <- .mcop_C(cop, lo1, up2)
    C10 <- .mcop_C(cop, up1, lo2)
    C00 <- .mcop_C(cop, lo1, lo2)
    r <- C11 - C01 - C10 + C00
    out <- log(pmax(r, 0))
    g <- which(r < .mcop_rect_guard * pmax(C11, C01, C10, C00))
    if (length(g)) {
      S <- function(a) .mcop_ua_sub(a, g)
      cg <- .mcop_cop_sub(cop, g)
      # integrate over coordinate 1 (transposed copula) where its cell is narrower
      tr <- .mcop_logcell(S(lo1), S(up1)) < .mcop_logcell(S(lo2), S(up2))
      v <- numeric(length(g))
      j <- which(!tr)
      if (length(j))
        v[j] <- .mcop_logrect_pi(.mcop_cop_sub(cg, j), .mcop_ua_sub(S(lo1), j),
                                 .mcop_ua_sub(S(up1), j), .mcop_ua_sub(S(lo2), j),
                                 .mcop_ua_sub(S(up2), j), "dense")
      j <- which(tr)
      if (length(j))
        v[j] <- .mcop_logrect_pi(.mcop_cop_t(.mcop_cop_sub(cg, j)),
                                 .mcop_ua_sub(S(lo2), j), .mcop_ua_sub(S(up2), j),
                                 .mcop_ua_sub(S(lo1), j), .mcop_ua_sub(S(up1), j),
                                 "dense")
      out[g] <- v
    }
    return(out)
  }
  .mcop_logrect_pi(cop, lo1, up1, lo2, up2, pivot_rule)
}

# The rectangle as PI(lo2, up2; v -> h12(up1, v) - h12(lo1, v)).
.mcop_logrect_pi <- function(cop, lo1, up1, lo2, up2, pivot_rule = "dense") {
  rs <- .mcop_rule_set(pivot_rule)
  R <- length(up1$lu)
  zlo <- pmax(.mcop_zs(lo2), -8.3)
  zhi <- pmin(.mcop_zs(up2), 8.3)
  z1 <- .mcop_zs(lo1)
  z1[lo1$flag != 0L] <- NA
  z2 <- .mcop_zs(up1)
  z2[up1$flag != 0L] <- NA
  bp <- cbind(z1, -z1, z2, -z2, -4, 4)
  nd <- .mcop_pi_nodes(zlo, zhi, bp, rs$maxw, rs$tail_one, rs$split)
  if (!length(nd$row)) return(rep(-Inf, R))
  v <- .mcop_ua_z(nd$z)
  cr <- .mcop_cop_sub(cop, nd$row)
  lg <- .mcop_loghdiff(.mcop_h12(cr, .mcop_ua_sub(up1, nd$row), v),
                       .mcop_h12(cr, .mcop_ua_sub(lo1, nd$row), v))
  .mcop_lse_group(lg + nd$lw, nd$row, R)
}

# ---- K = 2 -------------------------------------------------------------------
# cop: pair copula of (outcome 1, outcome 2); m1, m2: margins of the rows.
.mcop_logl2 <- function(cop, m1, m2, pivot_rule = "dense") {
  n <- length(m1$cont)
  if (cop$family == "independence")
    return(.mcop_apply_floor(.mcop_margin_logdens(m1) + .mcop_margin_logdens(m2)))
  # Reflection of upper-tail cells (radially symmetric families).
  sgn <- rep(1, n)
  if (cop$family %in% c("gaussian", "t", "frank")) {
    r1 <- which(!m1$cont & m1$lo$lu >= log(0.5))
    r2 <- which(!m2$cont & m2$lo$lu >= log(0.5))
    m1 <- .mcop_margin_reflect(m1, r1)
    m2 <- .mcop_margin_reflect(m2, r2)
    sgn[r1] <- -sgn[r1]
    sgn[r2] <- -sgn[r2]
  }
  cop$par <- cop$par * sgn
  out <- numeric(n)
  c1 <- m1$cont
  c2 <- m2$cont
  sub <- function(i) list(cop = .mcop_cop_sub(cop, i), m1 = .mcop_margin_sub(m1, i),
                          m2 = .mcop_margin_sub(m2, i))
  i <- which(c1 & c2)
  if (length(i)) {
    s <- sub(i)
    out[i] <- s$m1$logf + s$m2$logf + .mcop_logc(s$cop, s$m1$up, s$m2$up)
  }
  i <- which(c1 & !c2)
  if (length(i)) {
    s <- sub(i)
    out[i] <- s$m1$logf + .mcop_loghdiff(.mcop_h21(s$cop, s$m1$up, s$m2$up),
                                         .mcop_h21(s$cop, s$m1$up, s$m2$lo))
  }
  i <- which(!c1 & c2)
  if (length(i)) {
    s <- sub(i)
    out[i] <- s$m2$logf + .mcop_loghdiff(.mcop_h12(s$cop, s$m1$up, s$m2$up),
                                         .mcop_h12(s$cop, s$m1$lo, s$m2$up))
  }
  i <- which(!c1 & !c2)
  if (length(i)) {
    s <- sub(i)
    out[i] <- .mcop_logrect(s$cop, s$m1$lo, s$m1$up, s$m2$lo, s$m2$up, pivot_rule)
  }
  .mcop_apply_floor(out)
}

# ---- K = 3: the function G of the pivot integral ------------------------------
# vine = list(c12, c23, c13): C12 on (A, P), C23 on (P, B), C13_2 on
# (a1, a3); labels 1 = A, 2 = P, 3 = B. v: pivot uniforms; mA, mB:
# margins of A and B at the same points. Returns log G(v).
.mcop_logG <- function(vine, v, mA, mB, pivot_rule = "dense") {
  L <- length(v$lu)
  out <- numeric(L)
  cA <- mA$cont
  cB <- mB$cont
  a1 <- .mcop_h12(vine$c12, mA$up, v)
  a3 <- .mcop_h21(vine$c23, v, mB$up)
  S <- function(x, i) .mcop_ua_sub(x, i)
  i <- which(cA & cB)
  if (length(i)) {
    out[i] <- mA$logf[i] + mB$logf[i] +
      .mcop_logc(vine$c12, S(mA$up, i), S(v, i)) +
      .mcop_logc(vine$c23, S(v, i), S(mB$up, i)) +
      .mcop_logc(vine$c13, S(a1, i), S(a3, i))
  }
  i <- which(cA & !cB)
  if (length(i)) {
    a3m <- .mcop_h21(vine$c23, S(v, i), S(mB$lo, i))
    out[i] <- mA$logf[i] + .mcop_logc(vine$c12, S(mA$up, i), S(v, i)) +
      .mcop_loghdiff(.mcop_h21(vine$c13, S(a1, i), S(a3, i)),
                     .mcop_h21(vine$c13, S(a1, i), a3m))
  }
  i <- which(!cA & cB)
  if (length(i)) {
    a1m <- .mcop_h12(vine$c12, S(mA$lo, i), S(v, i))
    out[i] <- mB$logf[i] + .mcop_logc(vine$c23, S(v, i), S(mB$up, i)) +
      .mcop_loghdiff(.mcop_h12(vine$c13, S(a1, i), S(a3, i)),
                     .mcop_h12(vine$c13, a1m, S(a3, i)))
  }
  i <- which(!cA & !cB)
  if (length(i)) {
    a1m <- .mcop_h12(vine$c12, S(mA$lo, i), S(v, i))
    a3m <- .mcop_h21(vine$c23, S(v, i), S(mB$lo, i))
    out[i] <- .mcop_logrect(vine$c13, a1m, S(a1, i), a3m, S(a3, i), pivot_rule)
  }
  out
}

# ---- crossing break points ---------------------------------------------------
# Vectorised Illinois (modified regula falsi) on bracketed problems.
# Root finder: a tolerance of 1e-6 in z (Brent's method) would place the break
# points to that accuracy; the reference solves to an interval width of 1e-10
# instead, so that the break points are the exact roots (to 1e-10) whatever
# the root finder; the rule is then a deterministic function of the row and
# the C++ code can reproduce it to 1e-10 with any bracketing method run to the
# same tolerance.
.mcop_illinois <- function(f, a, b, tol = 1e-10, maxit = 200L) {
  P <- length(a)
  root <- rep(NA_real_, P)
  if (!P) return(root)
  fa <- f(seq_len(P), a)
  fb <- f(seq_len(P), b)
  act <- which(is.finite(fa) & is.finite(fb) & fa * fb < 0)
  A <- a
  B <- b
  FA <- fa
  FB <- fb
  for (it in seq_len(maxit)) {
    if (!length(act)) break
    lo <- pmin(A[act], B[act])
    hi <- pmax(A[act], B[act])
    cc <- B[act] - FB[act] * (B[act] - A[act]) / (FB[act] - FA[act])
    bad <- !is.finite(cc) | cc <= lo | cc >= hi
    cc[bad] <- (lo[bad] + hi[bad]) / 2
    fc <- f(act, cc)
    fc[!is.finite(fc)] <- 0
    s <- fc * FB[act] < 0
    A[act][s] <- B[act][s]
    FA[act][s] <- FB[act][s]
    FA[act][!s] <- FA[act][!s] / 2
    B[act] <- cc
    FB[act] <- fc
    done <- abs(B[act] - A[act]) < tol | fc == 0
    root[act[done]] <- B[act[done]]
    act <- act[!done]
  }
  root[act] <- B[act]
  root
}

# Interior cell limits of an outcome: the upper limit, and for discrete rows
# the lower limit; returns list(ua, ok) for each.
.mcop_limits <- function(m) {
  list(list(ua = m$lo, ok = !m$cont & m$lo$flag == 0L),
       list(ua = m$up, ok = m$up$flag == 0L))
}

# Break points of the pivot rows: returns an R x m matrix.
.mcop_pivot_breaks <- function(vine, mA, mB, zlo, zhi, dense_row, rs) {
  R <- length(zlo)
  limA <- .mcop_limits(mA)
  limB <- .mcop_limits(mB)
  cols <- list(rep(-4, R), rep(4, R))
  # 1. cell-limit break points, and rule D points around those of
  #    continuous-type outcomes
  for (lim in list(list(limA, mA$cont), list(limB, mB$cont))) {
    for (l in lim[[1L]]) {
      z <- .mcop_zs(l$ua)
      z[!l$ok] <- NA
      cols <- c(cols, list(z, -z))
      dz <- z
      dz[!(dense_row & lim[[2L]])] <- NA
      for (d in c(-0.5, -0.125, 0.125, 0.5)) cols <- c(cols, list(dz + d, -dz + d))
    }
  }
  # 2. crossing break points: roots of logit a1(u1'|z) - s logit a3(u3'|z)
  if (rs$cross) {
    for (la in limA) for (lb in limB) for (s in c(1, -1)) {
      idx <- which(la$ok & lb$ok & zhi > zlo)
      cz <- rep(NA_real_, R)
      if (length(idx)) {
        uA <- .mcop_ua_sub(la$ua, idx)
        uB <- .mcop_ua_sub(lb$ua, idx)
        f <- function(j, z) {
          v <- .mcop_ua_z(z)
          a1 <- .mcop_h12(vine$c12, .mcop_ua_sub(uA, j), v)
          a3 <- .mcop_h21(vine$c23, v, .mcop_ua_sub(uB, j))
          (a1$lu - a1$ls) - s * (a3$lu - a3$ls)
        }
        cz[idx] <- .mcop_illinois(f, zlo[idx], zhi[idx])
      }
      cols <- c(cols, list(cz))
      dz <- cz
      dz[!dense_row] <- NA
      for (d in c(-0.3, -0.05, 0.05, 0.3)) cols <- c(cols, list(dz + d))
    }
  }
  do.call(cbind, cols)
}

# K = 3 rows with a discrete-type pivot: log PI(um_P, u_P; G), rule S or D.
.mcop_logl3_dpivot <- function(vine, mA, mB, mP, pivot_rule = "dense",
                               chunk = 2000L) {
  R <- length(mP$cont)
  out <- numeric(R)
  rs <- .mcop_rule_set(pivot_rule)
  starts <- seq(1L, R, by = chunk)
  for (s0 in starts) {
    ix <- s0:min(R, s0 + chunk - 1L)
    a <- .mcop_margin_sub(mA, ix)
    b <- .mcop_margin_sub(mB, ix)
    p <- .mcop_margin_sub(mP, ix)
    zlo <- pmax(.mcop_zs(p$lo), -8.3)
    zhi <- pmin(.mcop_zs(p$up), 8.3)
    dense_row <- if (is.na(rs$dense)) (a$cont | b$cont) else rep(rs$dense, length(ix))
    bp <- .mcop_pivot_breaks(vine, a, b, zlo, zhi, dense_row, rs)
    nd <- .mcop_pi_nodes(zlo, zhi, bp, rs$maxw, rs$tail_one, rs$split)
    if (!length(nd$row)) {
      out[ix] <- -Inf
      next
    }
    v <- .mcop_ua_z(nd$z)
    lg <- .mcop_logG(vine, v, .mcop_margin_sub(a, nd$row),
                     .mcop_margin_sub(b, nd$row), pivot_rule)
    out[ix] <- .mcop_lse_group(lg + nd$lw, nd$row, length(ix))
  }
  out
}

# K = 3 period contribution (D-vine with a pivot). mA, mB, mP: margins of the
# outcomes A, B and the pivot P.
.mcop_logl3 <- function(vine, mA, mB, mP, pivot_rule = "dense", reflect3 = FALSE) {
  n <- length(mP$cont)
  if (all(vapply(vine, function(cp) cp$family == "independence", NA))) {
    # the product of the margins, as for K = 2; the
    # vine formula gives the same value up to the pivot-rule error.
    return(.mcop_apply_floor(.mcop_margin_logdens(mA) + .mcop_margin_logdens(mB) +
                               .mcop_margin_logdens(mP)))
  }
  out <- numeric(n)
  i <- which(mP$cont)
  if (length(i)) {
    out[i] <- mP$logf[i] + .mcop_logG(vine, .mcop_ua_sub(mP$up, i),
                                      .mcop_margin_sub(mA, i),
                                      .mcop_margin_sub(mB, i), pivot_rule)
  }
  i <- which(!mP$cont)
  if (length(i)) {
    out[i] <- .mcop_logl3_dpivot(vine, .mcop_margin_sub(mA, i),
                                 .mcop_margin_sub(mB, i),
                                 .mcop_margin_sub(mP, i), pivot_rule)
    if (reflect3) out <- .mcop_logl3_reflect(vine, mA, mB, mP, out, i, pivot_rule)
  }
  .mcop_apply_floor(out)
}

# Upper-tail reflection of K = 3 rows with a discrete pivot (Model C):
# the R reference of logl3_reflected() in src/period.h. Rows
# `i` whose value is below exp(-46) and whose vine is radially symmetric are
# recomputed with the discrete margins in the upper half reflected and the
# pair parameters' signs flipped accordingly.
.mcop_logl3_reflect <- function(vine, mA, mB, mP, out, i, pivot_rule) {
  sym <- c("gaussian", "t", "frank", "independence")
  if (!all(vapply(vine, function(cp) cp$family %in% sym, NA))) return(out)
  i <- i[!(out[i] >= -46)]
  if (!length(i)) return(out)
  up <- function(m) !m$cont[i] & m$lo$lu[i] >= log(0.5)
  ra <- up(mA)
  rb <- up(mB)
  rp <- up(mP)
  k <- ra | rb | rp
  if (!any(k)) return(out)
  # .mcop_logl3_dpivot() takes one copula parameter per
  # call (it recycles it over its pivot nodes), so the rows are reflected in
  # groups of one pattern (ra, rb, rp), at most 7, with a scalar sign each.
  # Rows whose copula parameters differ are reflected one at a time.
  pat <- (ra * 4L + rb * 2L + rp)[k]
  jall <- i[k]
  pv <- function(cp) if (length(cp$par) > 1L) cp$par[jall] else rep(cp$par, length(jall))
  key <- paste(pat, pv(vine$c12), pv(vine$c23), pv(vine$c13))
  for (kk in unique(key)) {
    j <- jall[key == kk]
    g <- pat[key == kk][1L]
    sa <- bitwAnd(g, 4L) > 0L
    sb <- bitwAnd(g, 2L) > 0L
    sp <- bitwAnd(g, 1L) > 0L
    nj <- length(j)
    a <- .mcop_margin_sub(mA, j)
    b <- .mcop_margin_sub(mB, j)
    p <- .mcop_margin_sub(mP, j)
    if (sa) a <- .mcop_margin_reflect(a, seq_len(nj))
    if (sb) b <- .mcop_margin_reflect(b, seq_len(nj))
    if (sp) p <- .mcop_margin_reflect(p, seq_len(nj))
    flip <- function(cp, s) {
      if (length(cp$par) > 1L) cp$par <- cp$par[j[1L]]
      if (s && cp$family != "independence") cp$par <- -cp$par
      cp
    }
    v <- vine
    v$c12 <- flip(vine$c12, sa != sp)
    v$c23 <- flip(vine$c23, sp != sb)
    v$c13 <- flip(vine$c13, sa != sb)
    r <- .mcop_logl3_dpivot(v, a, b, p, pivot_rule)
    ok <- is.finite(r) | !is.finite(out[j])
    out[j[ok]] <- r[ok]
  }
  out
}
