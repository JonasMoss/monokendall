\name{mono_tau}
\alias{mono_tau}
\title{Estimate the monotone Kendall score with a confidence interval}
\usage{
mono_tau(x, y, conf_int = TRUE, conf_level = 0.95,
         method = "auto", ...)
}
\arguments{
\item{x, y}{Predictor and response of equal length. Use finite numeric
vectors, logical vectors or ordered factors. The response must vary.}
\item{conf_int}{Set to FALSE to skip inference.}
\item{conf_level}{Confidence level strictly between zero and one.}
\item{method}{Interval method. The default selects constrained Rao for
binary pairs, projected Wald for binary predictors, an experimental
table score for ordered factor predictors with ordered factor or binary
responses, and Wald otherwise. See \code{\link{mono_ci}} for details.}
\item{...}{Optional known predictor support bound \code{max_levels}
for bounded inference. Older calls with \code{regular} and \code{level}
are supported for compatibility.}
}
\description{
Predicts y from x with a nondecreasing function by minimizing absolute
pairwise sign loss over pairs with unequal responses. The estimate is one minus the minimum loss divided
by the number of pairs with distinct responses.
}
\details{
For pairs with different responses, a correct ordering earns one point,
a predicted tie earns half a point and a reversal earns zero. The score is
twice the maximum average reward minus one. For binary responses the
average reward is the area under the ROC curve (AUC) of the fitted ranks,
with the higher response as the positive class.

The estimate uses quadratic time and linear working memory. Equal
predictors remain together. Among optimal partitions the latest last
cut is preferred recursively. Wald inference assumes independent
identically distributed observations, common first-order projections
for every population optimizer and positive variance. A zero estimated
Wald variance omits the interval. Automatic selection infers binary
numeric support from the sample. Override it if this is inappropriate.
}
\value{
An \code{htest} object with \code{estimate}, \code{method},
\code{data.name}, and, when available, \code{conf.int} and
\code{ci_method}. No hypothesis test or p-value is computed.
Additional components include fitted \code{block} ranks in input order,
\code{multiple} for tied optimal partitions and \code{pairs} for
unequal-response pairs. Wald fits include \code{influence} and \code{se}.
}
\examples{
x <- rep(0:1, each = 30)
y <- rep(c(0, 1, 0, 1), c(24, 6, 6, 24))
mono_tau(x, y)
mono_tau(x, y, conf_level = 0.9)
mono_tau(x, y, conf_int = FALSE)
}
