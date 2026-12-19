# Kendall's tau as population risk reduction

Let (X,Y) and (X',Y') be independent draws from the same joint law with
continuous marginals. No density, moments or independence between X and Y
are needed. Write U = sign(X-X') and V = sign(Y-Y'). Both are in {-1,1}
almost surely. Kendall's tau is E[UV].

## Predict a comparison

A measurable score f predicts A = sign(f(X)-f(X')). Give a correct prediction
loss zero, an incorrect prediction loss one and an abstention loss one half.
This is the error probability if abstentions are resolved by a fair coin.

    risk(f) = E[|V-A|/2] = (1 - E[VA])/2

The second equality follows pointwise from V being either -1 or 1.
Every constant score abstains everywhere, so its risk is 1/2.

## Fix the direction

For every strictly increasing f, A = U almost surely. Hence

    1 - inf_{f strictly increasing} risk(f) / risk(constant)
      = 1 - 2 P(U != V)
      = E[UV]
      = tau.

The infimum is redundant. All such scores give exactly the same forecast.
Equivalently, evaluate the identity score against the constant baseline.
Negative tau means the prescribed direction does worse than guessing.

## What if we actually fit a model?

Allowing both strictly increasing and strictly decreasing scores yields |tau|.
Adding only constants to the increasing class yields max(0,tau).
Any model containing the baseline has nonnegative optimal risk reduction,
so it cannot reproduce signed tau for every joint law.

For a least-squares analogue predict V by bU with real b. The zero forecast
has risk one. Since E[(V-bU)^2] = 1 - 2 b tau + b^2, the optimum is b = tau
and the fractional reduction is tau^2. This fits comparison strength.

---
# Kendall association as loss reduction

Write x and y for vectors of pairwise signs, one coordinate per i < j.
Let Mx and My count nonzero entries and S = x dot y = concordances minus discordances.
Assume both counts positive unless indicated. The constant prediction has sign vector zero.

## Three choices of loss or model

1. **Absolute sign error on all pairs.** For z = signs of f(X), use sum |y-z|.
   A reversal costs two, a tie mismatch one. With strict increasing f and no ties,
   the loss is twice the minimum adjacent swap count (each adjacent swap changes
   one inversion and bubble sort removes one per swap). Null loss is My.
   The fractional gain is (y dot z - number of pairs tied only in Y relative to z) / My.
   Indeed each correctly ordered pair earns one, each reversal loses one,
   each false distinction loses one and an abstention earns zero.
2. **Ignore outcome ties.** Sum the same loss over y != 0 only.
   Fractional gain becomes (y dot z) / My. For strict increasing f this is S/My,
   conventionally Somers' D(X|Y), even though we are predicting Y from X.
   Swapping variables gives S/Mx. Their product is Kendall tau-b squared.
   See [SAS FREQ](https://support.sas.com/documentation/onlinedoc/stat/151/freq.pdf#page=107).
3. **Squared error with a fitted scale.** Minimize sum (y - a x)^2.
   Expanding gives My - 2aS + a^2 Mx. At a = S/Mx the fractional gain is
   S^2/(Mx My), exactly tau-b squared. This is through-origin regression on
   comparisons. Including both orientations centers the data and gives the same
   result with an intercept. A nonnegative scale replaces S by max(S,0) in the gain.
   The scale changes comparison strength, which a strict increasing transformation
   of the observations cannot do.

## Fitting a weakly increasing function

For either absolute loss, sort the distinct X levels. Every possible fit partitions
these levels into contiguous blocks. Start from the gain numerator for z=x.
Pooling a block removes all its internal contributions and leaves cross-block
contributions unchanged. Let W(i,j) sum the original contributions within levels
i through j (one-based). The minimum removed sum satisfies

    F(0) = 0
    F(j) = min over 1 <= i <= j of F(i-1) + W(i,j)

The last block starts at i, proving the recurrence. Subtract F(m) from the
original numerator and divide by My. Interval sums can be precomputed in
quadratic time by aggregating pair weights by level and using prefix sums.
The constant fit ensures nonnegative optimal gain. A constant outcome makes
the ratio undefined. A constant predictor gives zero gain for nonconstant Y.

For X=(1,2,3), Y=(2,1,3), strict gain is 1/3. Pooling the first two levels
gives 2/3 under either loss. Fitting changes the statistic even without input ties.

For X=(1,2,3), Y=(1,1,2), pooling gives perfect gain. In reverse the first
two observations cannot be distinguished, so the best gain is 2/3.
Under the all-pairs loss, perfect gain requires matching the entire weak order.
Ignoring outcome ties also permits splitting tied outcomes.

These are in-sample scores. Evaluate learned cuts on held-out observations
for predictive use.


## Nondecreasing scores with continuous marginals

Keep U,V and the half-scaled risk above. For nondecreasing f,

    A = U 1{f(X) != f(X')}.
    R = sup_f E[UV 1{f(X) != f(X')}].

Only positive-mass level intervals I of f matter. There are at most countably
many. Write p_I = P(X in I) and tau_I for Kendall's tau under the conditional
law given X in I. Independence of the two draws gives

    R = tau - inf_{disjoint intervals I} sum_I p_I^2 tau_I.

Indeed the removed pairs lie in a common level interval. Conversely, map each
interval to an interior point of itself and leave the complement fixed.
Endpoints have zero probability. The empty family is allowed. The sum converges
absolutely since sum p_I^2 <= 1. Thus R >= max(0,tau), and R > tau exactly
when some positive-mass interval has negative conditional tau.

Example: X uniform on [0,1], Y = X below 1/2 and Y = 3/2 - X otherwise.
Y is uniform too. Only pairs in the upper half are discordant, so tau = 1/2.
Flattening the upper half removes exactly these pairs. The resulting score
3/4 is optimal since no score in this class can exceed the concordance probability.
