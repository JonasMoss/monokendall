# monokendall

Run from this repository with R, Rcpp, nloptr and a C++ toolchain installed.

    R CMD INSTALL .
    Rscript tests/exhaustive.R

## Quick start

    library(monokendall)
    mono_tau(x, y)
    mono_tau(x, y, conf_level = 0.90)
    mono_tau(x, y, conf_int = FALSE)

The result is an R htest object. Use fit$estimate and fit$conf.int
to extract the score and interval. No p-value is computed.

The default interval depends on how the observations are coded.

| Predictor | Response | Method |
|---|---|---|
| Binary | Binary | Constrained Rao |
| Binary | Other | Projected Wald |
| Ordered factor | Ordered factor or binary | Experimental finite-table score |
| Other | Any | Regular-case Wald |

Use ordered factors to declare ordinal support. Numeric inputs with two
observed values are treated as binary, so override method when the
sample misses population levels. For numeric ordinal codes request
method="table" explicitly. The table solver is intended for modest tables.
Wald inference assumes all optimal population orderings have the same
first-order projection and positive variance. The sample cannot verify
this assumption. Supplying a known max_levels selects the distribution-free
bound. The level defaults to 0.95.

## Examples

    library(monokendall)
    a <- mono_tau(1:3, c(0, 0, 1), conf_int = FALSE)
    a$estimate  # 1
    a$block     # 1 1 2, in original observation order
    mono_tau(c(0, 0, 1), 1:3)  # 2/3

    set.seed(27)
    x <- rnorm(500)
    y <- x + rnorm(500)
    fit <- mono_tau(x, y, method = "wald")
    print(fit)
    fit$multiple
    head(fit$influence)

The score predicts y from x using a nondecreasing function. Use -x
for a prespecified decreasing relationship. Constant y is undefined.
The C++ solver keeps one cumulative cost per possible last cut and
backtracks the optimal blocks. It takes quadratic time and linear memory.

No resampling is performed. The default includes a 95% interval when available.
Only request Wald inference under the conditions in [the proof](proof.md).
Distinct sample optima trigger a warning with method = "wald". A unique
sample partition does not imply population regularity. See the
[general limit theorem](nonunique.md) for the nonregular case.

## Deterministic intervals

    mono_ci(x, y, method = "binary")  # binary predictor
    mono_ci(x, y, max_levels = 5)    # known population support bound

For binary X the parameter is max(0,s), where s is the score for
separating both levels. Project a Wald interval for s through this
monotone map. Covering s implies covering the target, even at s=0.
This requires a nondegenerate separating score for the normal approximation.

For at most m population levels let K=2^(m-1)-1. For a fixed partition
write g=b-loss. At t=xi the kernel g-t*b lies in [-1-t,1-t] and has
nonpositive expectation, with equality for a population optimum.
Hoeffding's inequality for the average over floor(n/2) independent
disjoint pairs also applies to the U-statistic by averaging over
permutations and using Jensen on the exponential. Thus a one-sided
tail at radius r is at most exp(-floor(n/2)*r^2/2). For the lower
endpoint union bound over K nonconstant rules (the constant cannot
overshoot). For the upper endpoint only one fixed optimal rule is
needed. Divide both radii by the observed unequal-pair fraction.
This yields finite-sample coverage at least the requested level but
can produce a nearly vacuous interval. The support bound must be
known in advance. Run Rscript exact.R from paper/ for the
binary comparison by enumeration.

## Binary score inversion

    mono_ci(x,y,method="score")
    mono_ci(x,y,method="wilson")  # symmetric binary model only

For the separating score s, invert (s_hat - t)^2 <= z^2 Var_hat(A-tB),
where A and B are twice the gain and denominator row means divided by
the overall unequal-pair fraction, and Var_hat denotes sample variance
divided by n. This inverts a studentized estimating equation, without
refitting a constrained multinomial distribution. Project onto [0,1].
For the symmetric 0/1 model P00=P11=p/2 and P01=P10=(1-p)/2,
Wilson instead inverts the binomial score for the agreement count and
maps endpoints via max(0,2p^2-1). The matched comparison in exact.R
maps an ordinary binomial Wald interval the same way.

## Constrained Rao interval for any 0/1 table

    mono_ci(x, y, method="rao")

Write a,b,c,d for cells 00,01,10,11. For t in [0,1) maximize the
multinomial log likelihood subject to

    2ad - (a+b)(c+d) = t (a+c)(b+d).

No equal-margin or symmetry assumption is needed. The solver uses
unnormalized weights (A, AB, C, 1), A=exp(h), and u in [0,1] with
B=u(1-t)/(1+tA), C=(1-u)(1-t)/(1+t/A+(1+t)B).
It uses a multistart Newton search in h,u. At t=0 it profiles the
conditional correct-classification probabilities with product 1/2.

At an interior constrained maximum p, the likelihood score along the
nuisance tangent vanishes, so the full squared score norm in the
inverse Fisher metric is the efficient score statistic for the one
restriction. In multinomial coordinates this is sum (N_i-np_i)^2/(np_i).
Use the 1 df chi-square cutoff. For fitted zero cells with zero counts
use zero contribution. Empty margins return [0,1]. These are boundary
conventions, not a finite-sample calibration guarantee.

Bisect outward from the empirical signed score, retaining the connected
acceptance component and projecting negative scores to zero. When the
estimate is nonpositive, include zero and search upward only if zero
is accepted. This relies on a single crossing per side. Global optimization
and connectedness are not guaranteed for every possible input.

Run Rscript compare_rao.R from paper/ after installation.
It sums multinomial probabilities for all 39,711 tables at n=60 and
checks reversal symmetry and direct test agreement at six positive
null values on all tables with nonempty margins. The grid CSV reports
cell probabilities in row-major order, population score, coverage and
expected width. The 969 distributions use positive cell probabilities
in steps of 0.05. The separate symmetric benchmark uses 243 agreement
probabilities from 0.708 through 0.950. All averages weight grid points
equally. Wald uses [0,1] for empty margins or zero estimated variance.

## Ordered tables of arbitrary finite size (experimental)

Install nloptr as well as Rcpp. Rows are ordered X, columns ordered Y.

    tab <- rbind(c(95,5), c(50,50), c(5,95))
    mono_table_ci(tab)
    mono_null(tab, t=0)

The first call gives a deterministic score interval. The second fits
the multinomial under the hypothesis that the score is at most t.
See [derivation and limitations](finite-inference.md) for the
multiple-rule calibration and screening. When the upper search exceeds
its budget the upper endpoint defaults to 1 with a warning.
