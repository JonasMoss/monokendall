# Invert |s-t| <= z * sd(A-t*B) / sqrt(n). The accepted component
# contains s. On a disconnected set return its hull after projection.
score_bounds <- function(s, aa, ab, bb, z) {
  # aa, ab, bb are entries of the covariance of the row means.
  A <- 1 - z^2 * bb
  H <- s - z^2 * ab
  C <- s^2 - z^2 * aa
  root <- sqrt(pmax(0, H^2 - A * C))
  # Solve A*t^2 - 2*H*t + C <= 0, avoiding cancellation.
  q <- H + ifelse(H < 0, -root, root)
  u <- q / A
  v <- ifelse(q == 0, 0, C / q)
  lo <- ifelse(A > 0, pmin(u, v), -Inf)
  hi <- ifelse(A > 0, pmax(u, v), Inf)
  cbind(lower = pmin(1, pmax(0, lo)), upper = pmin(1, pmax(0, hi)))
}

# Only for the symmetric binary model, with both variables coded 0/1.
wilson_bounds <- function(k, n, z) {
  mid <- (k + z^2 / 2) / (n + z^2)
  w <- z * sqrt(k * (1 - k / n) + z^2 / 4) / (n + z^2)
  transform <- function(p) pmax(0, 2 * pmin(1, pmax(0, p))^2 - 1)
  cbind(lower = transform(mid - w), upper = transform(mid + w))
}
