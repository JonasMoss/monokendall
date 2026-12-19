mono_tau <- function(x, y, conf_int = TRUE, conf_level = 0.95,
                     method = "auto", ...) {
  data_name <- paste(deparse1(substitute(y)), "given", deparse1(substitute(x)))
  dots <- list(...)
  if (length(dots) && (is.null(names(dots)) ||
    any(!names(dots) %in% c("level", "regular", "max_levels")) ||
    anyDuplicated(names(dots)))) {
    stop("Use named arguments: conf_int, conf_level, method or max_levels.")
  }
  if (!is.null(dots$level)) {
    if (!missing(conf_level)) stop("Supply only one confidence level.")
    conf_level <- dots$level
  }
  if (!is.null(dots$regular)) {
    if (!missing(conf_int) || !missing(method)) {
      stop("Use conf_int and method instead of combining them with regular.")
    }
    conf_int <- dots$regular
    method <- "wald"
  }
  if (!is.logical(conf_int) || length(conf_int) != 1L || is.na(conf_int)) {
    stop("conf_int must be TRUE or FALSE.")
  }
  if (!is.numeric(conf_level) || length(conf_level) != 1L ||
    !is.finite(conf_level) || conf_level <= 0 || conf_level >= 1) {
    stop("conf_level must be a number between 0 and 1.")
  }

  labels <- c(
    rao = "constrained Rao", binary = "projected Wald",
    wald = "Wald", table = "ordered table score",
    bounded = "Hoeffding", score = "score", wilson = "Wilson"
  )
  method <- match.arg(method, c("auto", names(labels)))
  if (conf_int && method == "auto") {
    method <- choose_method(x, y, !is.null(dots$max_levels))
  }
  fit <- fit_tau(x, y, regular = conf_int && method == "wald", level = conf_level)
  fit$data.name <- data_name
  fit$method <- "Monotone Kendall score"
  if (conf_int) {
    ci <- if (method == "wald") {
      fit$interval
    } else if (!is.null(dots$max_levels)) {
      mono_ci(x, y, dots$max_levels, conf_level, method)
    } else {
      mono_ci(x, y, level = conf_level, method = method)
    }
    if (!is.null(ci)) {
      fit$conf.int <- structure(as.numeric(ci), conf.level = conf_level)
      fit$method <- sprintf("%s (%s interval)", fit$method, labels[[method]])
      fit$ci_method <- method
    }
  }
  names(fit$estimate) <- "xi"
  class(fit) <- "htest"
  fit
}

fit_tau <- function(x, y, regular = FALSE, level = 0.95) {
  x <- ordinal_values(x)
  y <- ordinal_values(y)
  valid <- function(z) is.numeric(z) && is.null(dim(z)) && all(is.finite(z))
  if (!valid(x) || !valid(y) || length(x) != length(y) || length(x) < 2L) {
    stop("Supply equal-length finite numeric vectors with at least two observations.")
  }
  if (all(y == y[1L])) stop("The score is undefined for constant y.")
  stopifnot(
    is.logical(regular), length(regular) == 1L, !is.na(regular),
    is.numeric(level), length(level) == 1L, level > 0, level < 1
  )
  o <- order(x)
  z <- fit_blocks(as.double(x[o]), as.double(y[o]))
  estimate <- sum(z$gain) / sum(z$denom)
  block <- integer(length(x))
  block[o] <- z$block
  ans <- list(
    estimate = estimate, block = block, multiple = z$multiple,
    pairs = sum(z$denom) / 2
  )
  if (regular) {
    if (z$multiple) {
      warning("Multiple sample optima. Wald inference uses one ordering and may be invalid.")
    }
    phi <- numeric(length(x))
    phi[o] <- 2 * (z$gain - estimate * z$denom) / mean(z$denom)
    ans$influence <- phi
    ans$se <- stats::sd(phi) / sqrt(length(x))
    if (ans$se > 0) {
      ans$level <- level
      ans$interval <- pmin(1, pmax(0, estimate + c(-1, 1) *
        stats::qnorm((1 + level) / 2) * ans$se))
    } else {
      warning("Zero estimated variance. No Wald interval returned.")
    }
  }
  ans
}
