# Preserve ordinal coding and reject nominal factors rather than using their codes.
ordinal_values <- function(x) {
  if (!is.null(dim(x))) stop("Expected a vector.")
  if (is.ordered(x) || is.logical(x)) x <- as.integer(x)
  if (!is.numeric(x) || !all(is.finite(x))) {
    stop("Supply finite numeric, logical or ordered factor observations.")
  }
  x
}

mono_ci <- function(x, y, max_levels, level = 0.95,
                    method = c(
                      "auto", "bounded", "binary", "score", "wilson",
                      "rao", "table", "wald"
                    )) {
  if (missing(method) && !missing(max_levels)) method <- "bounded"
  method <- match.arg(method)
  if (method == "auto") chosen <- choose_method(x, y, !missing(max_levels))
  x <- ordinal_values(x)
  y <- ordinal_values(y)
  n <- length(x)
  stopifnot(n == length(y), n >= 2L, is.numeric(level), length(level) == 1L, level > 0, level < 1)
  nx <- length(unique(x))
  ny <- length(unique(y))
  if (!missing(max_levels)) {
    stopifnot(
      length(max_levels) == 1L, is.numeric(max_levels), is.finite(max_levels),
      max_levels == floor(max_levels), max_levels >= nx
    )
  }
  if (method == "auto") {
    ci <- mono_ci(x, y, max_levels, level, method = chosen)
    return(structure(ci, method = chosen, level = level))
  }
  full <- c(lower = 0, upper = 1)
  if (method == "bounded" && missing(max_levels)) {
    stop("Supply a known population upper bound max_levels for method='bounded'.")
  }
  if (method %in% c("binary", "score", "wilson", "rao") &&
    (nx > 2 || (!missing(max_levels) && max_levels != 2))) {
    stop("This method requires a binary predictor.")
  }
  if (method == "wilson") {
    stopifnot(all(x %in% 0:1), all(y %in% 0:1))
    return(wilson_bounds(sum(x == y), n, stats::qnorm((1 + level) / 2))[1, ])
  }
  if (method == "rao" && ny > 2) stop("Rao requires two binary variables.")
  if (ny == 1 || (nx == 1 && method != "bounded")) {
    return(full)
  }
  if (method == "rao") {
    counts <- matrix(tabulate(1L + 2L * (x == max(x)) + (y == max(y)), nbins = 4), nrow = 1)
    ans <- rao_tables(counts, stats::qchisq(level, 1))
    return(c(lower = ans[1, 1], upper = ans[1, 2]))
  }
  if (method == "table") {
    ix <- match(x, sort(unique(x)))
    iy <- match(y, sort(unique(y)))
    counts <- matrix(tabulate(ix + nx * (iy - 1), nbins = nx * ny), nrow = nx)
    return(mono_table_ci(counts, level = level)$interval)
  }
  if (method == "wald") {
    fit <- fit_tau(x, y, regular = TRUE, level = level)
    if (is.null(fit$interval)) {
      return(full)
    }
    return(c(lower = fit$interval[1], upper = fit$interval[2]))
  }
  alpha <- 1 - level
  if (method == "bounded" && max_levels == 1) {
    return(c(lower = 0, upper = 0))
  }
  if (method == "bounded") {
    fit <- fit_tau(x, y)
    # Fixed population partitions, including one deterministic constant.
    logK <- (max_levels - 1) * log(2)
    logK <- logK + log1p(-exp(-logK))
    radius <- sqrt(2 * (log(2 / alpha) + c(logK, 0)) / floor(n / 2))
    q <- fit$pairs / choose(n, 2)
    return(c(
      lower = max(0, fit$estimate - radius[1] / q),
      upper = min(1, fit$estimate + radius[2] / q)
    ))
  }
  if (length(unique(x)) < 2) {
    return(c(lower = 0, upper = 1))
  }
  # Evaluate the separating rule even when pooling won.
  o <- order(x)
  rows <- fit_blocks(as.double(x[o]), as.double(y[o]), TRUE)
  s <- sum(rows$gain) / sum(rows$denom)
  phi <- 2 * (rows$gain - s * rows$denom) / mean(rows$denom)
  se <- stats::sd(phi) / sqrt(n)
  if (se == 0) {
    return(c(lower = 0, upper = 1))
  }
  if (method == "score") {
    V <- stats::cov(cbind(rows$gain, rows$denom)) * (2 / mean(rows$denom))^2 / n
    return(score_bounds(s, V[1, 1], V[1, 2], V[2, 2], stats::qnorm(1 - alpha / 2))[1, ])
  }
  w <- stats::qnorm(1 - alpha / 2) * se
  c(lower = max(0, s - w), upper = max(0, min(1, s + w)))
}
choose_method <- function(x, y, bounded = FALSE) {
  ox <- is.ordered(x)
  oy <- is.ordered(y)
  dx <- if (ox) nlevels(x) else 0L
  dy <- if (oy) nlevels(y) else 0L
  nx <- length(unique(ordinal_values(x)))
  ny <- length(unique(ordinal_values(y)))
  binary_y <- max(ny, dy) <= 2L
  chosen <- if (bounded) {
    "bounded"
  } else if (max(nx, dx) <= 2L) {
    if (binary_y) "rao" else "binary"
  } else if (ox && (oy || binary_y)) {
    "table"
  } else {
    "wald"
  }
  if (chosen == "table" && (dx > nx || dy > ny)) {
    warning("Unused ordered levels omitted. Sparse-table inference may be unreliable.")
  }
  chosen
}
