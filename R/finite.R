# Rows increase in X, columns in Y. All gains and q use unordered mass.
pair_weights <- function(p) {
  k <- ncol(p)
  less <- p * 0
  for (j in 2:k) less[, j] <- less[, j - 1L] + p[, j - 1L]
  H <- tcrossprod(less, p) - tcrossprod(p, less)
  H[lower.tri(H, diag = TRUE)] <- 0
  H
}

# Each prefix optimum is an exact bound for backtracking near-optimal paths.
part_dp <- function(p) {
  H <- pair_weights(p)
  m <- nrow(p)
  W <- matrix(0, m, m)
  F <- numeric(m + 1L)
  prev <- integer(m)
  for (j in seq_len(m)) {
    i <- seq_len(j)
    if (j > 1L) W[i, j] <- W[i, j - 1L] + rev(cumsum(rev(H[i, j])))
    vals <- F[i] + W[i, j]
    prev[j] <- which.min(vals)
    F[j + 1L] <- min(vals)
  }
  j <- m
  block <- integer(m)
  while (j > 0L) {
    block[prev[j]:j] <- j
    j <- prev[j] - 1L
  }
  list(gain = max(0, sum(H) - F[m + 1L]), block = block, F = F, W = W)
}

near_paths <- function(dp, gap, cap) {
  m <- length(dp$block)
  paths <- list()
  visit <- function(j, budget, block) {
    i <- seq_len(j)
    cost <- dp$F[i] + dp$W[i, j]
    for (k in order(cost)) {
      if (cost[k] > budget + 1e-13 || length(paths) > cap) break
      block[k:j] <- j
      if (k > 1L) {
        visit(k - 1L, budget - dp$W[k, j], block)
      } else if (j < m) paths[[length(paths) + 1L]] <<- block
    }
  }
  visit(m, dp$F[m + 1L] + gap, integer(m))
  paths
}

# Differentiate g_block - t*q w.r.t. unrestricted cell probabilities.
contrast <- function(p, block, t) {
  S <- outer(block, block, "<") * 1
  T <- 2 * outer(seq_len(ncol(p)), seq_len(ncol(p)), "<") - 1
  diag(T) <- 0
  A <- S %*% p %*% t(T)
  B <- crossprod(S, p) %*% T
  grad <- A + B - t * matrix(sum(p) - colSums(p), nrow(p), ncol(p), byrow = TRUE)
  list(value = sum(p * grad) / 2, grad = as.vector(grad))
}

# For lower tests, add a violating partition after every restricted solve.
# For upper tests one fixed partition is required to reach the threshold.
null_fit <- function(counts, t, rule = NULL, max_cuts = 100L) {
  n <- sum(counts)
  emp <- matrix(as.numeric(counts), nrow(counts)) / n
  h <- as.vector(emp)
  pos <- h > 0
  shape <- function(v) matrix(v, nrow(emp))
  upper <- !is.null(rule)
  sign <- if (upper) -1 else 1
  start <- part_dp(emp)
  q <- (1 - sum(colSums(emp)^2)) / 2
  if (if (upper) contrast(emp, rule, t)$value >= 0 else start$gain <= t * q) {
    return(list(prob = emp, stat = 0, cuts = 0L, violation = 0))
  }
  rules <- list(if (upper) rule else start$block)
  objective <- function(v) {
    grad <- numeric(length(v))
    grad[pos] <- -h[pos] / v[pos]
    list(objective = sum(h[pos] * log(h[pos] / v[pos])), gradient = grad)
  }
  constraints <- function(v) {
    z <- lapply(rules, function(b) contrast(shape(v), b, t))
    list(
      constraints = sign * vapply(z, "[[", 0, "value"),
      jacobian = sign * do.call(rbind, lapply(z, "[[", "grad"))
    )
  }
  eq <- function(v) list(constraints = sum(v) - 1, jacobian = matrix(1, 1, length(v)))
  v <- h
  if (upper) {
    # A perfect two-point law satisfies every nonconstant upper rule.
    # Mix toward it until the initial point is feasible.
    perfect <- numeric(length(h))
    perfect[c(1, length(h))] <- .5
    mix <- .5
    while (mix > 1e-10) {
      v <- mix * h + (1 - mix) * perfect
      if (constraints(v)$constraints < 0) break
      mix <- mix / 2
    }
    v <- pmax(v, 1e-12 * pos)
  }
  repeat {
    opt <- nloptr::nloptr(v, objective,
      lb = 1e-12 * pos, ub = rep(1, length(v)),
      eval_g_ineq = constraints, eval_g_eq = eq,
      opts = list(
        algorithm = "NLOPT_LD_SLSQP", xtol_rel = 1e-10, ftol_abs = 1e-13,
        maxeval = 600L, tol_constraints_ineq = rep(1e-10, length(rules))
      )
    )
    v <- opt$solution
    if (!(opt$status %in% c(1:4, -4)) || abs(sum(v) - 1) > 1e-7 ||
      max(constraints(v)$constraints) > 1e-8) {
      stop("Restricted fit failed at t=", signif(t, 8), " (status ", opt$status, ")")
    }
    p <- shape(v / sum(v))
    check <- part_dp(p)
    violation <- if (upper) {
      -contrast(p, rule, t)$value
    } else {
      check$gain - t * (1 - sum(colSums(p)^2)) / 2
    }
    if (violation <= 1e-9) break
    if (length(rules) >= max_cuts || any(vapply(rules, identical, TRUE, check$block))) {
      stop("Could not certify feasibility at t=", signif(t, 8))
    }
    rules[[length(rules) + 1L]] <- check$block
  }
  # Pearson score, extending a cell with observed and fitted mass zero by zero.
  stat <- n * sum((emp[p > 0] - p[p > 0])^2 / p[p > 0])
  list(prob = p, stat = stat, cuts = length(rules), violation = violation)
}

check_table <- function(counts) {
  if (!is.matrix(counts) || !is.numeric(counts) || min(dim(counts)) < 2 ||
    any(!is.finite(counts)) || any(counts < 0 | counts != floor(counts)) ||
    any(rowSums(counts) == 0) || any(colSums(counts) == 0)) {
    stop("Use an ordered numeric count matrix with at least two observed levels per margin and no empty margins.")
  }
}

mono_null <- function(counts, t) {
  check_table(counts)
  stopifnot(is.numeric(t), length(t) == 1L, t >= 0, t < 1)
  null_fit(counts, t)
}

mono_table_ci <- function(counts, level = .95, max_rules = 64L, tol = 1e-5) {
  check_table(counts)
  stopifnot(
    length(level) == 1L, is.numeric(level), level > 0, level < 1,
    length(max_rules) == 1L, is.finite(max_rules), max_rules >= 1,
    max_rules == floor(max_rules), length(tol) == 1L, tol > 0, tol < .1
  )
  n <- sum(counts)
  p <- matrix(as.numeric(counts), nrow(counts)) / n
  dp <- part_dp(p)
  q <- (1 - sum(colSums(p)^2)) / 2
  estimate <- min(1, dp$gain / q)
  gap <- sqrt(log(n) / n)
  paths <- near_paths(dp, q * gap, max_rules)
  capped <- length(paths) > max_rules
  df <- if (capped) length(p) - 1L else max(1, min(length(paths), length(p) - 1L))
  crit <- stats::qchisq(level, df)
  cuts <- 0L
  lower_ok <- function(t) {
    f <- null_fit(counts, t)
    cuts <<- max(cuts, f$cuts)
    f$stat <= crit
  }
  bisect <- function(inside, outside, ok) {
    while (abs(inside - outside) > tol) {
      mid <- (inside + outside) / 2
      if (ok(mid)) inside <- mid else outside <- mid
    }
    outside
  }
  lower <- if (estimate == 0 || lower_ok(0)) 0 else bisect(estimate, 0, lower_ok)
  screened <- length(paths)
  # Test every upper alternative whenever all partitions fit the budget.
  if (!capped && nrow(p) - 1 <= log2(max_rules + 1)) {
    paths <- near_paths(dp, Inf, max_rules)
  }
  upper <- 0
  if (capped) {
    warning("Rule limit exceeded. Using ambient calibration and upper endpoint 1.")
    upper <- 1
  } else {
    # The upper test accepts if any screened rule can reach t.
    upper_ok <- function(t) {
      for (b in paths) if (null_fit(counts, t, b)$stat <= crit) {
        return(TRUE)
      }
      FALSE
    }
    if (length(paths) && (estimate > 0 || upper_ok(0))) {
      upper <- bisect(estimate, 1, upper_ok)
    }
  }
  list(
    estimate = estimate, interval = c(lower = lower, upper = upper), level = level,
    df = df, screen_gap = gap, screened = if (capped) NA_integer_ else screened,
    upper_rules = if (capped) NA_integer_ else length(paths), capped = capped, max_cuts_used = cuts, block = match(dp$block, unique(dp$block))
  )
}
