# ---------------------------------------------------------------------------
# panel_core: panel indexing and transformations (infrastructure, no estimator)
# ---------------------------------------------------------------------------

#' Declare a panel data set
#'
#' Sorts a data frame by entity and period, checks that each (entity, period)
#' pair occurs once, and records the panel structure. All PanelAI estimators
#' take a `panel_data` object (or build one from `id` and `time`).
#'
#' @param data A data frame.
#' @param id Name of the entity identifier column.
#' @param time Name of the period column (numeric, integer or sortable).
#'   Periods are ordered by `order()`: a character column is sorted
#'   lexically (`"10"` before `"2"`) and a factor by its levels. A warning is
#'   given when a character or factor period column holds numbers whose
#'   numeric order differs from that order; convert it with `as.numeric()`.
#' @return A data frame of class `panel_data` sorted by `id` then `time`, with
#'   attribute `"panel"`: a list with `id`, `time`, `N` (entities), `T`
#'   (distinct periods), `n` (rows), `Ti` (periods per entity) and `balanced`.
#' @examples
#' d <- data.frame(firm = rep(1:3, each = 2), year = rep(2019:2020, 3), y = 1:6)
#' p <- panel_data(d, id = "firm", time = "year")
#' p
#' @export
panel_data <- function(data, id, time) {
  if (!is.data.frame(data)) stop("`data` must be a data frame.", call. = FALSE)
  for (v in c(id, time)) {
    if (!is.character(v) || length(v) != 1L || !v %in% names(data))
      stop("`", v, "` is not a column of `data`.", call. = FALSE)
  }
  if (anyNA(data[[id]]) || anyNA(data[[time]]))
    stop("`id` and `time` must not contain missing values.", call. = FALSE)
  data <- as.data.frame(data)
  check_time_order(data[[time]], time)
  data <- data[order(data[[id]], data[[time]]), , drop = FALSE]
  rownames(data) <- NULL
  key <- paste(data[[id]], data[[time]], sep = "\r")
  if (anyDuplicated(key))
    stop("Duplicated (id, time) pairs: each entity-period must occur once.",
         call. = FALSE)
  Ti <- table(factor(data[[id]], levels = unique(data[[id]])))
  nT <- length(unique(data[[time]]))
  attr(data, "panel") <- list(id = id, time = time, N = length(Ti), T = nT,
                              n = nrow(data), Ti = as.vector(Ti),
                              balanced = all(Ti == nT))
  class(data) <- c("panel_data", "data.frame")
  data
}

#' @rdname panel_data
#' @param x A `panel_data` object.
#' @param ... Ignored.
#' @export
print.panel_data <- function(x, ...) {
  p <- attr(x, "panel")
  cat("<panel_data> id = ", p$id, ", time = ", p$time, "\n", sep = "")
  cat("  N = ", p$N, " entities, T = ", p$T, " periods, n = ", p$n, " rows (",
      if (p$balanced) "balanced" else
        paste0("unbalanced, Ti from ", min(p$Ti), " to ", max(p$Ti)),
      ")\n", sep = "")
  print(utils::head(as.data.frame(unclass_panel(x))), ...)
  invisible(x)
}

# Warn when a character or factor period column is numeric-looking but its
# sort order is not the numeric order.
check_time_order <- function(tv, name) {
  if (!(is.character(tv) || is.factor(tv))) return(invisible(NULL))
  lev <- if (is.factor(tv)) levels(droplevels(tv)) else sort(unique(tv))
  num <- suppressWarnings(as.numeric(as.character(lev)))
  if (length(lev) > 1L && !anyNA(num) && is.unsorted(num))
    warning("The period column `", name, "` is ", class(tv)[1L],
            " with numeric values; periods are ordered ",
            if (is.factor(tv)) "by factor levels" else "lexically",
            ", not numerically. Convert it with as.numeric().", call. = FALSE)
  invisible(NULL)
}

unclass_panel <- function(x) {
  attr(x, "panel") <- NULL
  class(x) <- "data.frame"
  x
}

#' Is an object a panel data set?
#'
#' @param x Any object.
#' @return `TRUE` if `x` inherits from `panel_data`, otherwise `FALSE`.
#' @examples
#' is_panel_data(data.frame(a = 1))
#' @export
is_panel_data <- function(x) inherits(x, "panel_data")

#' Panel transformations
#'
#' Within (entity-demeaned), between (entity means), first-difference,
#' time-demeaned and two-way demeaned versions of numeric columns. The two-way
#' transformation is exact for balanced panels; for unbalanced panels it is
#' computed by alternating projections to tolerance `tol`.
#'
#' @param x A `panel_data` object.
#' @param vars Character vector of numeric columns to transform.
#' @param type One of `"within"`, `"between"`, `"fd"`, `"time_demean"`,
#'   `"twoway"`.
#' @param tol Convergence tolerance for the unbalanced two-way case.
#' @return A numeric matrix with one row per row of `x` and one column per
#'   element of `vars`. For `"fd"` the first period of each entity is `NA`.
#' @examples
#' d <- data.frame(id = rep(1:2, each = 3), t = rep(1:3, 2), y = c(1, 2, 4, 3, 3, 6))
#' p <- panel_data(d, "id", "t")
#' panel_transform(p, "y", "within")
#' panel_transform(p, "y", "fd")
#' @export
panel_transform <- function(x, vars,
                            type = c("within", "between", "fd", "time_demean", "twoway"),
                            tol = 1e-10) {
  if (!is_panel_data(x)) stop("`x` must be a panel_data object.", call. = FALSE)
  type <- match.arg(type)
  p <- attr(x, "panel")
  X <- as.matrix(unclass_panel(x)[, vars, drop = FALSE])
  if (!is.numeric(X)) stop("All `vars` must be numeric.", call. = FALSE)
  g <- x[[p$id]]
  tt <- x[[p$time]]
  # group means of every column, returned at the row level
  emean <- function(M, f) {
    matrix(apply(M, 2L, function(col) stats::ave(col, f)), nrow = nrow(M))
  }
  out <- switch(type,
    within = X - emean(X, g),
    between = emean(X, g),
    time_demean = X - emean(X, tt),
    fd = {
      lagX <- apply(X, 2L, function(col) stats::ave(col, g, FUN = function(z) c(NA, z[-length(z)])))
      lagX <- matrix(lagX, nrow = nrow(X))
      X - lagX
    },
    twoway = .twoway_core(X, g, tt, p$balanced, tol))
  out <- matrix(out, nrow = nrow(X), dimnames = list(NULL, vars))
  out
}
