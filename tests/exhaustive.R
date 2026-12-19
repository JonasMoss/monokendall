library(monokendall)
stopifnot(
  mono_tau(1:3, c(1, 1, 2))$estimate == 1,
  mono_tau(c(1, 1, 2), 1:3)$estimate == 2 / 3,
  mono_tau(3:1, 1:3)$estimate == 0,
  mono_tau(rep(1, 4), 1:4)$estimate == 0,
  inherits(try(mono_tau(1:3, c(1, 1, 1)), silent = TRUE), "try-error")
)
set.seed(42)
for (i in 1:500) {
  n <- sample(2:9, 1)
  x <- if (i %% 3 == 0) sample(n) else sample.int(5, n, TRUE)
  y <- sample.int(5, n, TRUE)
  if (length(unique(y)) == 1) y[1] <- 0
  fit <- suppressWarnings(mono_tau(x, y, regular = TRUE))
  rankx <- match(x, sort(unique(x)))
  sy <- sign(outer(y, y, "-"))
  loss <- function(z) abs(sy) * abs(sy - sign(outer(z, z, "-")))
  costs <- vapply(0:(2^(max(rankx) - 1) - 1), function(mask) {
    cuts <- as.integer(intToBits(mask))[seq_len(max(rankx) - 1)]
    sum(loss(cumsum(c(1, cuts))[rankx]))
  }, numeric(1))
  expected <- 1 - min(costs) / sum(abs(sy))
  influence <- 2 * rowMeans((1 - expected) * abs(sy) - loss(fit$block)) / mean(abs(sy))
  stopifnot(
    abs(fit$estimate - expected) < 1e-12,
    sum(loss(fit$block)) == min(costs),
    fit$multiple == (sum(costs == min(costs)) > 1),
    max(abs(influence - fit$influence)) < 1e-12,
    abs(fit$se - stats::sd(influence) / sqrt(n)) < 1e-12
  )
}
for (i in 1:50) {
  x <- rep(0:1, each = 10)
  y <- sample.int(6, 20, TRUE)
  b <- abs(sign(outer(y, y, "-")))
  g <- b - b * abs(sign(outer(x, x, "-")) - sign(outer(y, y, "-")))
  s <- sum(g) / sum(b)
  se <- sd(2 * rowMeans(g - s * b) / mean(b)) / sqrt(20)
  ref <- pmin(1, pmax(0, s + c(-1, 1) * qnorm(.975) * se))
  stopifnot(max(abs(mono_ci(x, y, method = "binary") - ref)) < 1e-12)
}
stopifnot(identical(mono_ci(1:3, rep(0, 3), 3), c(lower = 0, upper = 1)))
for (n in c(10, 60)) {
  for (k in 0:n) {
    x <- rep(0:1, length.out = n)
    y <- ifelse(seq_len(n) <= k, x, 1 - x)
    ci <- mono_ci(x, y, method = "wilson")
    ref <- suppressWarnings(prop.test(k, n, correct = FALSE)$conf.int)
    stopifnot(max(abs(ci - pmax(0, 2 * ref - 1))) < 1e-10)
  }
}
for (i in 1:50) {
  x <- rep(0:1, each = 30)
  y <- sample.int(5, 60, TRUE) + x * 2
  b <- abs(sign(outer(y, y, "-")))
  g <- b - b * abs(sign(outer(x, x, "-")) - sign(outer(y, y, "-")))
  ci <- mono_ci(x, y, method = "score")
  for (t in ci[ci > 0 & ci < 1]) {
    se <- sd(2 * rowMeans(g - t * b) / mean(b)) / sqrt(60)
    stopifnot(abs(abs(sum(g) / sum(b) - t) / se - qnorm(.975)) < 1e-8)
  }
}

# Independent constrained likelihood checks in margin coordinates.
# With row and column totals x,y, solve for a from
# 2a(1-x-y+a) = x(1-x)+t*y(1-y).
rao <- monokendall:::rao_tables
crit <- qchisq(.95, 1)
for (n4 in list(c(33, 3, 6, 18), c(12, 18, 7, 23), c(42, 3, 3, 12), c(4, 1, 2, 53))) {
  X <- rep(c(0, 0, 1, 1), n4)
  Y <- rep(c(0, 1, 0, 1), n4)
  ci <- mono_ci(X, Y, method = "rao")
  stopifnot(max(abs(mono_ci(1 - X, 1 - Y, method = "rao") - ci)) < 1e-7)
  for (t in c(0, .1, .4, .8, ci[ci > 0 & ci < 1])) {
    f <- rao(matrix(n4, 1), crit, t)[1, ]
    negll <- function(v) {
      x <- v[1]
      y <- v[2]
      h <- 1 - x - y
      if (any(v <= 0 | v >= 1)) {
        return(1e10)
      }
      a <- x * y + t * y * (1 - y)
      p <- c(a, x - a, y - a, h + a)
      if (any(p <= 0)) {
        return(1e10)
      }
      -sum(n4 * log(p))
    }
    ref <- optim(c(.5, .5), negll, control = list(reltol = 1e-13, maxit = 1500))
    p <- f[1:4]
    stopifnot(
      abs(sum(p) - 1) < 1e-10,
      abs(p[1] * p[4] - p[2] * p[3] -
        t * sum(p[c(1, 3)]) * sum(p[c(2, 4)])) < 1e-9,
      abs(ref$value + sum(n4 * log(p))) < 1e-6
    )
    if (t %in% ci && t > 0) stopifnot(abs(f[5] - crit) < 1e-5)
  }
}
stopifnot(identical(mono_ci(c(0, 0), 0:1, method = "rao"), c(lower = 0, upper = 1)))

# Binary outcome: compare against the rank-sum AUC with midranks.
x <- rep(1:4, each = 5)
y <- rep(c(1, 0), 4)[rep(1:8, c(1,4,3,2,2,3,4,1))]
fit <- mono_tau(x, y, conf_int = FALSE)
positive <- y == 1
m <- sum(positive)
auc <- function(z) {
  (sum(rank(z)[positive]) - m * (m + 1) / 2) / (m * sum(!positive))
}
stopifnot(auc(fit$block) > auc(x),
          abs(fit$estimate - (2 * auc(fit$block) - 1)) < 1e-12)
