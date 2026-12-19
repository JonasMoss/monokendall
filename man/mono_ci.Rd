\name{mono_ci}
\alias{mono_ci}
\title{Confidence intervals for monotone prediction}
\usage{
mono_ci(x, y, max_levels, level = 0.95,
        method = c("auto", "bounded", "binary", "score", "wilson",
                   "rao", "table", "wald"))
}
\arguments{
\item{x, y}{Numeric, logical or ordered factor vectors as in \code{mono_tau}.}
\item{max_levels}{A known upper bound on the number of population
predictor levels. Do not estimate it from observed levels. Supplying it selects bounded inference in auto mode.}
\item{level}{Confidence level.}
\item{method}{Choose automatic selection, Wald (wald), ordered-table inference (table), bounded, projected Wald (binary), studentized equation
inversion (score), symmetric binary Wilson (wilson), or unrestricted binary Rao (rao).}
}
\description{Deterministic intervals for independent identically
distributed pairs with nonconstant population response.}
\details{Auto selects rao for two binary variables and binary for
a binary predictor with other responses. It selects table for an
ordered factor predictor and an ordered factor or binary response.
Remaining cases use wald. Numeric binary variables are inferred from
observed distinct values. Override the method if these are misleading.
For table see \code{\link{mono_table_ci}}. The wald method assumes
common first-order projections for all population optimizers and positive
variance. Multiple sample optima trigger a warning. Zero estimated
variance returns [0,1]. No resampling is used.

The bounded method applies a one-sided Hoeffding inequality
to pair scores for each possible nonconstant partition for the lower
endpoint and a single population optimum for the upper endpoint.
For constant sample responses use the trivial interval.
The binary method assumes a binary population predictor. It projects
a Wald interval for the signed separating score onto the nonnegative
half-line. Coverage is pointwise asymptotic for positive separating
variance, including at a zero separating score. Missing predictor
levels or zero estimated variance give the trivial interval for binary
and score. The score method uses the same assumptions and inverts
the row-based estimating equation with variance evaluated at each
candidate value. It returns the full interval if the quadratic is
not strictly convex. The wilson method requires 0/1 observations and
the joint law P00=P11=p/2, P01=P10=(1-p)/2. It projects the Wilson
interval for the agreement probability via max(0,2p^2-1), even for
constant samples. Neither normal nor Wilson intervals guarantee exact
finite-sample coverage.

The rao method accepts binary pairs in increasing order without symmetry assumptions. It
profiles the multinomial likelihood at each signed score, using
a Pearson statistic against the fitted null with one degree of freedom.
It inverts the acceptance component around the estimate and projects
onto [0,1]. Empty margins return [0,1]. The chi-square calibration
is asymptotic for interior populations. Sparse tables and boundary
distributions require caution.}
\value{Named lower and upper bounds. Auto adds method and level attributes.}
\examples{
mono_ci(c(0,0,1,1), c(1,2,2,3), method="binary")
}
