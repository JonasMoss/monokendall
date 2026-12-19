\name{mono_table_ci}
\alias{mono_table_ci}
\alias{mono_null}
\title{Experimental constrained score inference for ordered tables}
\usage{
mono_null(counts, t)
mono_table_ci(counts, level = .95, max_rules = 64L, tol = 1e-5)
}
\arguments{
\item{counts}{Ordered numeric matrix of nonnegative integer counts, with
increasing X down the rows and increasing Y across columns. Both margins
must have at least two levels and no empty levels.}
\item{t}{Candidate upper bound on the population score in [0,1).}
\item{level}{Nominal confidence level.}
\item{max_rules}{Budget for upper-end partition screening.}
\item{tol}{Absolute bisection tolerance for the endpoints.}
}
\description{Fits multinomial probabilities under a score bound by
adding constraints found with dynamic programming. The interval uses
a conservative asymptotic chi-square calibration for multiple optima.}
\details{For fixed finite support with all cell probabilities positive.
The lower endpoint uses all inequalities via separation. The upper
endpoint uses the best of the individual constrained fits. For large
tables only partitions within sqrt(log(n)/n) of the empirical score
are screened in. If their number exceeds the budget the upper endpoint
is one. Calibration uses the number of near-optimal nonconstant rules
bounded by the multinomial dimension and at least one. On overflow the
full dimension is used. This is an experimental pointwise method.
Sparse tables, non-global numerical optima and disconnected acceptance
sets can affect coverage. No finite-sample guarantee.}
\value{The null fit returns fitted probabilities, Pearson statistic,
number of cuts, and maximum signed feasibility residual. The interval
function returns the estimate, interval, level, calibration degrees of
freedom, screening diagnostics, maximum lower fit cut count and fitted
block labels.}
\examples{
tab <- rbind(c(95,5), c(50,50), c(5,95))
mono_null(tab, 0)
mono_table_ci(tab)
}
