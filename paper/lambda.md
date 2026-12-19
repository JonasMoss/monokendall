# How much should it cost to distinguish equal outcomes?

Run lambda.R after examples.py. The CSV gives one optimal rule per segment.
Each starts field lists the minimum predictor value in each block. From the
indicated lambda onward, until the next switch, the forward score is
(s - lambda t)/q. Reverse scores are max(0, reverse0 + lambda reverseSlope).
At switches multiple rules can tie. These are in-sample comparisons.

For independent copies, let V and A be the signs of the outcome and fitted
differences. Weight |V-A| by 1 for unequal outcomes and lambda for equal
outcomes. The constant rule still costs q = P(V != 0). Hence the fractional
loss reduction is

    sup_f (C_f - D_f - lambda T_f)/q

over nondecreasing rules, with C and D the probabilities of concordance and
discordance and T the probability of separating equal outcomes. The sample
analogue uses unordered pair counts. This upper envelope is convex and
nonincreasing. Wherever a single line wins, the slope is -T_f/q.
Continuous outcomes make lambda irrelevant. At zero a rule may freely
distinguish equal outcomes. A perfect sample score still requires ordering
every unequal outcome pair correctly, in which case the observed outcome
itself is a nondecreasing function of the predictor.

## Binary outcomes

For adjacent blocks with success rates p and r, the gain per cross-block
pair from keeping them separate is

    r - p - lambda [(1-p)(1-r) + pr].

Merging affects only those pairs. In a coarsest optimum this gain must
be strictly positive. The vectors (1-p,p) and (1-r,r) have determinant
r-p and dot product equal to the bracketed term. Thus their polar angles
must increase by more than atan(lambda). All angles lie in [0, pi/2].
For positive lambda there are at most ceil(pi/(2 atan(lambda))) blocks,
including at most two at lambda one.

Every nonadjacent pair of blocks then also has positive gain. Consequently
any boundary of a positive coarsest optimum gives a positive two-block
rule by itself, since its gain sums positive cross-boundary gains.
So the precise extinction threshold is the largest positive ratio of
r-p to the bracket over single cuts (zero if none, infinity for perfect
separation). This argument is for finite ordered support.

For eyewitnesses the last split is below 80 versus at least 80.
Its gain is 592369 - lambda * 918711. The optimal cuts need not be nested.
For example the boundary at 20 moves to 10 near lambda 0.0942.
