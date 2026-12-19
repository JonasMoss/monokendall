library(monokendall)
x <- rep(c(3, 7), each = 30)
y <- rep(c(FALSE, TRUE, FALSE, TRUE), c(24, 6, 6, 24))
check <- function(x, y, how) {
  auto <- suppressWarnings(mono_ci(x, y, level = .9))
  ref <- suppressWarnings(mono_ci(x, y, method = how, level = .9))
  stopifnot(
    attr(auto, "method") == how, attr(auto, "level") == .9,
    identical(as.numeric(auto), as.numeric(ref))
  )
}
check(x, y, "rao")
check(x, seq_along(y), "binary")
check(seq_along(y), y, "wald")
check(ordered(rep(1:3, each = 20)), y, "table")
check(ordered(x, levels = c(3, 5, 7)), ordered(y), "table")
stopifnot(
  attr(mono_ci(x, y, 2), "method") == "bounded",
  identical(mono_ci(x, y, method = "rao"), mono_ci(as.numeric(x == 7), as.numeric(y), method = "rao")),
  mono_tau(ordered(x), y)$estimate == mono_tau(x, as.numeric(y))$estimate,
  inherits(try(mono_ci(factor(x), y), silent = TRUE), "try-error")
)

fit <- mono_tau(x, y, conf_level = 0.9)
plain <- mono_tau(x, y, conf_int = FALSE)
stopifnot(
  inherits(fit, "htest"),
  identical(fit$data.name, "y given x"),
  identical(fit$ci_method, "rao"),
  identical(attr(fit$conf.int, "conf.level"), 0.9),
  identical(as.numeric(fit$conf.int), as.numeric(mono_ci(x, y, level = 0.9))),
  identical(plain$estimate, fit$estimate),
  is.null(plain$conf.int),
  is.null(plain$influence),
  !any(grepl("confidence interval", capture.output(print(plain)))),
  identical(mono_tau(ordered(rep(1:3, each = 20)), y)$ci_method, "table")
)
