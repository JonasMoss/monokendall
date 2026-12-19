# Near-linear estimation by restricting cut locations

Let B be a positive integer. Sort by X, preserve each X level, and make
consecutive bins greedily up to B observations. Each level larger than B
gets its own unsplittable bin. Adjacent bin sizes sum to more than B,
so m <= 2n/B + 1. Optimize exactly over partitions of these bins.

## Deterministic error

Take any full optimum. In each bin move all observations to the fitted
label of the first observation. This preserves monotonicity. A pair i<j
can change status only when one endpoint belongs to a split bin.
More precisely, for each such bin the old labels form a range [a,b].
External observations affected must have label a on the left or b on
the right (apply the comparison to original labels, or count by the
following boundary argument).

For an old plateau of size s, at most B members are lost at its left edge
and at most B are added on the right. This includes disappearing plateaus.
Old within-plateau pairs lost number at most Bs. New within-plateau pairs
gained number at most B times the new size. Sum over labels to get at most
2Bn changed pairs. Each changes loss by at most one. Thus with D unequal-Y
unordered pairs, the full score minus the restricted score lies in [0,2Bn/D].
For B=1 there is no error. If D=0 neither score is defined.

## Computing without expanding pairs

Use pair gain 2*1{earlier Y < later Y}-1 between different bins.
Sweep Y in increasing order, keeping counts by bin of strictly smaller
outcomes. For each observation in bin j add counts[i] to wins[i,j] for
all i<j. Update counts only after an entire tie group. Compute D in
the same sweep. Set H[i,j]=2 wins[i,j]-size[i] size[j]. Within-bin
pairs always abstain and contribute zero gain. Apply the usual DP to H.
Time O(n log n + nm + m^2), space O(n+m^2).

For fixed q=P(Y!=Y')>0, D/n^2 converges to q/2. Taking B=floor(n^(1/3))
gives O(n^(5/3)) time and o_p(n^(-1/2)) error. Taking B near n/log n
gives O(n log n) time and O_p(1/log n) error only.

## Faster first-order approximation by choosing a smaller bin size

Instead take B=max(1,floor(sqrt(n)/log(n+1))). This yields
O(n^(3/2) log n) time and o_p(n^(-1/2)) error. A fixed multiple of
sqrt(n) gives O(n^(3/2)) time but only O_p(n^(-1/2)) by this bound.

## Failure of monotone optimal cuts

With increasing distinct X and Y=(1,0,0,1,0), the candidate costs
F(k)+W(k+1,j) for k=0,...,j-1 are (-2,1,0,-3) at j=4 and
(-6,-2,-2,-4,-3) at j=5. The unique last cut moves from 3 to 0.
This rules out the usual monotone-argmin shortcut, not all faster algorithms.
