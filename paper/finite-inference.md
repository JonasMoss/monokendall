# Constrained score inference on finite ordered support

For an m by k probability table P, write q for half the probability
of distinct responses. For i<j let

    H_ij = 2 sum_{u<v} P_iu P_jv - P_i+ P_j+.

For a contiguous row partition B, g_B is the sum of H over separated
rows. The score is max_B g_B/q. The constant partition contributes
zero. Notice the factor 1/2 convention for both numerator and denominator.

## The lower endpoint: intersection

At threshold t, xi <= t iff all g_B - t q <= 0. Fit the multinomial
likelihood under just the empirical best partition inequality. At the
fitted table find the most violated inequality by the weighted DP.
Append that partition and refit until feasible. Column prefix sums build
H in O(m^2 k) time. The DP uses O(m^2) time and space. There are at most
2^(m-1)-1 nonconstant cuts, but often very few are required.

If each restricted solve globally maximizes likelihood, feasibility
certifies global optimality for the full problem by set inclusion.
SLSQP is local. The final DP certifies feasibility to tolerance only.
The code stops on detected failure, including the 100-cut limit.
Pearson distance is sum (observed-expected)^2/expected at the constrained
fit, with zero over zero omitted. When more than one inequality binds,
this is a cone projection statistic, not generally chi-square with one df.

## The upper endpoint: union

For t>0, xi >= t iff at least one nonconstant partition reaches t.
Accept if any individual constrained fit passes. This is a union of
score tests. It is not equivalent to selecting the single empirical
winner or treating the lower constraint as equality. At zero the true
parameter always satisfies the upper null. A signed test at zero is
used to decide whether to extend the interval to positive values.

Backtrack near-optimal paths by retaining a suffix only when the best
possible prefix plus its cost is within budget. All paths are used for
upper tests if their total count fits max_rules. Otherwise use paths
whose empirical score is within sqrt(log(n)/n) of the maximum. If even
these exceed the cap, report upper=1 and calibrate in ambient dimension.
This is a computational compromise. A screened endpoint can differ from
full inversion at finite n. Both endpoints use bisection assuming one
crossing per side and round outward within tol. The final interval is
an experimental approximation, not a guaranteed global inversion.

## Why the conservative calibration

Consider fixed m,k and a strictly positive population table. Let S be the
active nonconstant partitions at the true t. With probability tending to
one the shrinking screen includes exactly S: all finitely many score
estimates have root-n error and the threshold times sqrt(n) diverges.
This argument is pointwise and does not hold uniformly over shrinking gaps.

In multinomial Fisher coordinates on the simplex tangent space the
standardized empirical fluctuation tends to an isotropic Gaussian Z.
Each active inequality linearizes to a halfspace through zero. There is
a common strict descent direction: move equal mass from the two diagonal
corner cells to the two opposite corners, preserving margins. For every
nonconstant partition the bottom and top X levels are separated, and
both shifts strictly reduce cross-block wins under full support. Thus
linearized feasible directions can be approximated by strict feasible
directions. The one-rule upper constraint has the reverse direction.

The multinomial likelihood expansion on bounded local neighborhoods is
a constant minus half squared Fisher distance to Z, up to op(1). The
true table is feasible at the true threshold so a global constrained
MLE is root-n local by the KL bound and the empirical CLT. The local
quadratic limit gives projection onto the lower intersection or a
single upper halfspace. Pearson distance has the same quadratic limit.

Let V span the active normals. The orthogonal complement of V is feasible
for all these linearized problems. Every required squared projection
distance is therefore bounded by the SAME ||Proj_V Z||^2, chi-square
with rank(V) df. Hence a common cutoff with min(|S|,mk-1) df is
conservative for both sides together, without splitting alpha. Use at
least one df. If S is empty the score is locally zero. For a unique
active positive rule the two directions recover the usual two-sided
one-df statistic. With multiple active rules a sharper calibration could
use their actual angles. The returned df counts screened rules up to
ambient dimension and is not the number of cuts the solver added.

This reasoning concerns ideal pointwise asymptotic tests and their
inversion. It does not certify optimizer accuracy, connected acceptance
sets, finite-sample coverage, or structural-zero and increasing-dimension
models. Zero observed cells are allowed, but empty margins must be removed
or handled separately. Pass rows and columns in the intended ordinal order.
