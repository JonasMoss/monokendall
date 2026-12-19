# Asymptotic linearity and efficiency of the exact monotone estimator

## Theorem

Let $Z_i=(X_i,Y_i)$ be iid from any Borel law $P$ on the real plane.
Write $Q^2=Q\otimes Q$ and $P_n$ for the empirical law. For all
nondecreasing real functions $f$, put

$$
b(z,z')=1\{y\ne y'\},\qquad
L_f(z,z')=|\operatorname{sign}(y-y')-
                 \operatorname{sign}(f(x)-f(x'))|.
$$

Let $q=P^2 b>0$, $R=\inf_f P^2L_f$, and $\xi=1-R/q$.
Assume all minimizing rules give the same comparison
$\operatorname{sign}(f(X)-f(X'))$ almost surely under $P^2$.
Write $L_*$ for any optimal kernel. Define

$$
r(z)=P L_*(z,\cdot),\quad d(z)=P b(z,\cdot),\qquad
\phi(z)=\frac{2}{q}\{(1-\xi)d(z)-r(z)\}.
$$

The exact plug-in $\hat\xi=1-\min_f P_n^2 L_f/P_n^2 b$ satisfies

$$
\hat\xi-\xi=(P_n-P)\phi+o_p(n^{-1/2}).
$$

Here the minimum applies to the numerator. Both kernels vanish on the
diagonal, so this is exactly the ratio based on unordered pairs. Set the
estimate to zero if the denominator vanishes, an event of vanishing
probability. The function $\phi$ is the canonical gradient in the full
nonparametric model at this law. The limiting variance is $P\phi^2$,
possibly zero. No margin, smoothness or finite-support assumption is used.

## 1. Compactness and identification

The loss class is compact modulo equality in $L_2(P^2)$. To see this,
list each rule's nonsingleton level intervals in decreasing order of
positive marginal mass, padding with empty intervals. There are only
countably many nonsingleton intervals since their interiors contain
distinct rationals. Zero-mass intervals can be ignored. Outside the
squares of these intervals the comparison equals the identity comparison
almost surely, including on the diagonal.

For any sequence of rules take a diagonal subsequence along which the
endpoints of every listed interval converge in the extended line and
membership of each finite limiting endpoint stabilizes for that interval.
Empty slots can also be stabilized. Thus each interval indicator converges
pointwise to an interval indicator, possibly empty or a singleton. The
limits are disjoint by pointwise convergence. Collapse each limiting
nonsingleton interval to one interior point and leave other points fixed.
This defines a nondecreasing rule. For the first K intervals convergence
of the corresponding losses follows by bounded convergence. The omitted
squares have total pair mass at most $\sum_{j>K}p_j^2\le 1/(K+1)$
for ordered interval masses $p_j$, including in the limit. This proves
compactness. In particular a minimum exists. By continuity and uniqueness,
every sequence of losses with risks tending to R converges to $L_*$ in
$L_2(P^2)$ (otherwise extract a contradictory convergent subsequence).

## 2. A uniform bound using only one-observation sections

Write $\mathbb G_n=\sqrt n(P_n-P)$ and
$A_n(L)=\sqrt n(P_n^2-P^2)L$. Symmetry gives the exact identity

$$
A_n(L)=(P_n+P)_z\,\mathbb G_{n,w} L(z,w).
$$

For fixed z the three possible comparisons in x partition the other
x-axis into intervals, with arbitrary endpoint conventions. The same
holds in y. Thus each section is constant on at most nine rectangles.
Sections, differences of sections and their squares lie in a common
bounded VC-type class H of fixed finite sums of rectangle indicators
with bounded integer coefficients (expand products by intersection).
Include zero. The bounded VC Donsker theorem gives

$$
M_n=\sup_{h\in H}|\mathbb G_n h|=O_p(1),\qquad
\omega_n(\delta)=\sup_{h\in H:\|h\|_{P,2}\le\delta}|\mathbb G_n h|,
\quad \lim_{\delta\downarrow0}\limsup_n
\Pr(\omega_n(\delta)>\epsilon)=0
$$

for every positive epsilon. Use outer probabilities if needed. Rectangles
with open or closed boundaries are pointwise approximable by rational
rectangles. An empirical minimizer is measurable by deterministic tie
breaking among finitely many partitions of the observed ordered levels,
extending blocks by collapsing their closed sample spans.

In particular $\sup_L |A_n(L)|\le 2M_n$. For $D=L-L_*$ put
$a(z)^2=P_w D(z,w)^2$. By symmetry and the squared-section bound,

$$
(P_n+P)a^2\le 2\|D\|_{P^2,2}^2+M_n/\sqrt n.
$$

Split the outer integral at $a(z)=\delta$ and use Markov's inequality:

$$
|A_n(D)|\le 2\omega_n(\delta)+
\frac{M_n}{\delta^2}(2\|D\|_{P^2,2}^2+M_n/\sqrt n).
$$

Consequently $A_n(\hat L-L_*)=o_p(1)$ for **any** random loss
converging in that norm, taking n to infinity before sending delta to zero.
This avoids assuming the class of entire pair kernels is VC.

## 3. Oracle equivalence

For the exact empirical minimum $\hat L$ the uniform bound gives
$0\le P^2(\hat L-L_*)\le 4M_n/\sqrt n$. Section 1 therefore gives
norm consistency. By Section 2 and the two optimality inequalities,

$$
0\le \sqrt n P_n^2(L_*-\hat L)
\le A_n(L_*-\hat L)=o_p(1).
$$

This is the key same-sample step. For fixed symmetric bounded kernel K,

$$
P_n^2 K-P^2 K=2(P_n-P)P K+O_p(n^{-1}).
$$

Indeed the remainder is the empirical double average of
$K(z,w)-PK(z,\cdot)-PK(w,\cdot)+P^2K$. Its diagonal is bounded by
a constant times $1/n$ and its off-diagonal variance is $O(n^{-2})$
since pairs sharing only one index have zero covariance by conditioning.
Apply this to $L_*$ and b and expand the ratio to prove the theorem.
The iid CLT gives the stated Gaussian limit.

## 4. Pathwise derivative and efficiency

Along any quadratic-mean differentiable submodel through P with score s,
$P_t=P+t sP+o(|t|)$ in total variation by expanding the square roots
and applying Cauchy-Schwarz. Hence uniformly over the bounded losses,

$$
P_t^2L=P^2L+t B(L)+o(|t|),\qquad
B(L)=2P[s(\cdot)P L(\cdot,\star)].
$$

Here the inner P integrates the star argument. If $L_t$ minimizes at
$P_t$, uniform convergence gives $P^2L_t\to R$, hence norm convergence
to $L_*$. Cauchy-Schwarz gives $B(L_t)\to B(L_*)$. Squeeze using

$$
(P_t^2-P^2)L_t\le R(P_t)-R(P)\le (P_t^2-P^2)L_*.
$$

Both sides equal $t B(L_*)+o(|t|)$ for either sign of t. Differentiating
q similarly gives $2P[sd]$. The quotient rule gives
$\dot\xi_P(s)=P[\phi s]$. Since $P\phi=0$ and the tangent space is
all of $L_2^0(P)$ (bounded centered scores are dense), this is the EIF.
Uniqueness is a condition at P only. Nearby laws need not be unique.

## 5. Standard errors

Replace r and d by empirical row averages using the fitted loss and b,
and q and xi by their plug-ins. Leaving out the row's own index and
using the unordered-pair denominator gives the same influence values
as including it throughout, by cancellation of the scaling factors.
The uniform section bound makes empirical integration error uniformly
$O_p(n^{-1/2})$. Jensen bounds the remaining squared fitted-row error
averaged over observations by $P_n a^2=o_p(1)$ from Section 2.
Thus $P_n(\hat\phi-\phi)^2=o_p(1)$ and $P_n\hat\phi^2\to_p P\phi^2$.
Use the sample SD divided by square root n for positive limiting variance.
This is pointwise inference. Uniqueness alone does not ensure positive
variance or uniform validity near nonunique laws.

Background for the empirical process step: J. A. Wellner,
[Empirical Processes: Theory and Applications](https://sites.stat.washington.edu/people/jaw/RESEARCH/TALKS/Delft/emp-proc-delft-big.pdf).
