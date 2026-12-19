library(monokendall)
# Compare weighted DP with direct partition enumeration, including all near paths.
dp <- monokendall:::part_dp
paths <- monokendall:::near_paths
contrast <- monokendall:::contrast
set.seed(124)
for (m in 2:7) {
  for (k in 2:5) {
    counts <- matrix(sample.int(12, m * k, TRUE), m, k)
    p <- counts / sum(counts)
    cell <- which(counts > 0, arr.ind = TRUE)
    x <- rep(cell[, 1], counts)
    y <- rep(cell[, 2], counts)
    q <- (1 - sum(colSums(p)^2)) / 2
    result <- dp(p)
    all <- lapply(1:(2^(m - 1) - 1), function(i) {
      cumsum(c(1, as.integer(intToBits(i))[seq_len(m - 1)]))
    })
    vals <- vapply(all, function(b) contrast(p, b, 0)$value, 0)
    stopifnot(
      abs(result$gain - max(0, vals)) < 1e-10,
      abs(mono_tau(x, y)$estimate - result$gain / q) < 1e-10,
      length(paths(result, .02, 100)) == sum(vals >= result$gain - .02 - 1e-13)
    )
    b <- all[[length(all)]]
    eps <- 1e-6
    v <- matrix(rnorm(length(p)), m, k)
    diff <- (contrast(p + eps * v, b, .3)$value - contrast(p - eps * v, b, .3)$value) / (2 * eps)
    stopifnot(abs(diff - sum(v * contrast(p, b, .3)$grad)) < 1e-8)
  }
}

for (cells in list(c(33, 3, 6, 18), c(12, 18, 7, 23), c(42, 3, 3, 12), c(4, 1, 2, 53), c(45, 5, 5, 45))) {
  ref <- monokendall:::rao_tables(matrix(cells, 1), qchisq(.95, 1))
  ci <- mono_table_ci(matrix(cells, 2, byrow = TRUE))
  stopifnot(max(abs(ci$interval - ref)) < 2e-5)
}

counts <- matrix(c(95, 5, 50, 50, 5, 95), 3, byrow = TRUE)
fit <- mono_null(counts, 0)
stopifnot(fit$cuts == 2, fit$violation < 1e-8)
# Independently solve with all three partition constraints at once.
h <- as.vector(counts / sum(counts))
g <- function(v) {
  a <- v[1:3]
  b <- v[4:6]
  H <- 2 * outer(a, b) - outer(a + b, a + b)
  c(H[1, 2] + H[1, 3], H[1, 3] + H[2, 3], H[1, 2] + H[1, 3] + H[2, 3])
}
opt <- nloptr::nloptr(rep(1 / 6, 6), function(v) -sum(h * log(v)),
  lb = rep(1e-10, 6), ub = rep(1, 6), eval_g_ineq = g,
  eval_g_eq = function(v) sum(v) - 1,
  opts = list(algorithm = "NLOPT_LN_COBYLA", xtol_rel = 1e-10, maxeval = 5000)
)
stopifnot(max(g(opt$solution)) < 1e-6, abs(opt$objective + sum(h * log(fit$prob))) < 1e-6)
ci <- mono_table_ci(counts)
stopifnot(
  ci$df == 3, ci$max_cuts_used >= 2, ci$interval[1] < ci$estimate,
  ci$interval[2] > ci$estimate
)
stopifnot(suppressWarnings(mono_table_ci(counts, max_rules = 1))$capped)
