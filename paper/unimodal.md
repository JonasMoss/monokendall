# Unimodal rank prediction

For independent copies of (X,Y) with real ordered coordinates and nonconstant Y,
maximize the conditional mean of sign(f(X)-f(X')) sign(Y-Y') given Y != Y'.
Use a supremum over functions satisfying f(a) >= min(f(b), f(c)) for b < a < c.
Equivalently, every upper level set is an interval. This includes flat tops,
both monotone directions and constants. A valley is a separate model, obtained
by negating Y. No symmetry about a peak is required.

The score is twice the best conditional ordering accuracy minus one, counting
predicted ties as half correct. Thus it is the proportional reduction in
ordering error from guessing. For binary Y the accuracy is the AUC. The gain
over the better monotone direction is nonnegative. Report it separately to
distinguish a change of direction from simply reversing a predictor. A positive
sample gain can arise from fitting noise. Choose both orientation and peak
on training data when evaluating predictive performance.

## Exact finite-sample fit

Index distinct sorted predictor values from 1 to m. Let W(i,j) sum sign(y_j-y_i)
over observations at levels i and j. Let G(a,k,b) sum W over rows a through k
and columns k+1 through b. This is the gain from placing the left interval
below the right. Reversing them gives -G because equal outcomes have zero weight.

Write F(a,b) for maximum unnormalized gain on [a,b]. Set F(a,a)=0. Then

    F(a,b) = max over a <= k < b of
             max(0, G(a,k,b) + F(k+1,b), -G(a,k,b) + F(a,k)).

To see why, the minimum rank of any nonconstant unimodal fit occupies one
or both ends. If both, give one end a new rank just below the other.
Only comparisons between the ends change. The two choices give opposite
changes, so one cannot hurt. Thus some optimum has a whole lowest block
at just one end. Removing it leaves a unimodal problem, and adjoining a
lower block to either end always preserves unimodality. Induction proves
the recurrence. This argument depends on ignoring equal outcomes.

Divide F(1,m) by the number of unordered pairs with unequal outcomes.
Rectangle sums take constant time after prefix summation. This gives
O(n^2 + m^3) time and O(m^2) solver storage. The exploratory R wrapper
additionally materializes an n by n matrix. Backtracking gives one
optimizer. Its top interval need not identify a unique peak.

## Reproduction

Run Rscript unimodal.R from paper/ after examples.py with the updated
monokendall package, Rcpp and a C++ compiler. The script checks all weak
unimodal orders on each of 240 random samples with up to six predictor
levels. For X uniform on 1,...,9 and Y = -abs(X-5), the scores are
0.375 in either monotone direction and 1 for a peak. The empirical
scores equal the population scores here because the nine points have
equal mass and identical draws are excluded. On the three manuscript
examples, the fitted peak and increasing scores coincide.
