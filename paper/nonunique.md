# Inference with multiple optimal orderings

Keep the notation of [the regular proof](proof.md), assuming only iid real
pairs and q>0. Define the estimate as zero on samples with zero denominator.
Index by losses L, identifying population limits in the pseudometric
rho(L,H) = ||L-H|| in L2(P^2). Let S = {L : P^2 L = R}. For each L in S set

    r_L(z) = P L(z,.)
    phi_L(z) = 2 [(1-xi)d(z) - r_L(z)] / q.

## Theorem

With G the centered P-Brownian bridge acting on one-observation functions,

    sqrt(n)(xi_hat - xi) = sup_{L in S} G_n phi_L + o_p(1)
                        => T = sup_{L in S} G phi_L.

Here G_n = sqrt(n)(P_n-P). The covariance is P(phi_L phi_H).
Use one common bridge. For finite X there are finitely many distinct
partitions on its support. In general the process admits a bounded
rho-continuous version. Supremums may be read in outer probability,
or use finite nets for the asymptotic representation.

### Proof

Sections 1 and 2 of the regular proof did not use uniqueness for
compactness or the section bounds. In particular for any pair L,H,

    |A_n(L-H)| <= 2 omega_n(delta)
                  + M_n [2 rho(L,H)^2 + M_n/sqrt(n)] / delta^2,

where A_n(L)=sqrt(n)(P_n^2-P^2)L. This holds simultaneously over all
pairs since the bounding class contains every squared section difference.
First fix delta, send n to infinity and the rho radius to zero, then
send delta to zero. Thus A_n is asymptotically equicontinuous. The same
argument with outer measure 2P in place of P_n+P gives equicontinuity
of B_n(L)=2 G_n r_L. At each fixed kernel A_n-B_n=o_p(1) by the
degenerate remainder bound. Cover the compact class by a finite rho-net
and use both moduli to obtain sup_L |A_n-B_n|=o_p(1). Finite-dimensional
convergence follows by the iid CLT, jointly with G_n d. Total boundedness
and asymptotic equicontinuity give weak convergence of the processes.

The empirical minimizer Lhat has population excess risk O_p(1/sqrt(n))
by the uniform bound. Compactness implies dist(Lhat,S)=o_p(1), since
on the closed complement of any neighborhood the risk has a positive
gap if that complement is nonempty. Therefore

    inf_S A_n - o_p(1) <= A_n(Lhat)
       <= sqrt(n)(Rhat-R) <= inf_S A_n.

The first inequality uses equicontinuity, the next population optimality,
the last empirical optimality. Substitute B_n, expand the denominator
with its fixed-kernel projection, and note that the negative coefficient
of Rhat turns the infimum into a supremum. The supremum map is Lipschitz
in uniform norm. This proves the theorem.

Along a quadratic-mean differentiable path with score s the right
derivative is sup_S P(phi_L s). Indeed use the uniform path expansion
from Section 4, distance to S for a perturbed optimum, and the same
squeeze with the continuous linear perturbation in place of A_n.
The left derivative is the infimum. Thus an EIF exists exactly when
all active projections agree P-a.s. If two differ, their bounded centered
difference is itself a valid score separating the derivatives. Otherwise
the common gradient is the EIF and the limit is normal, possibly zero.

## A concrete kink

Let X,Y be binary, P00=P11=p/2 and P01=P10=(1-p)/2. The two rules are
constant and separating. The separating gain per pair is +1 for 00 vs
11, -1 for all other distinct-X pairs, and zero for equal X. Thus its
mean is p^2-1/2, q=1/2, and xi=max(0,2p^2-1). At p=1/sqrt(2)
the influence of the separating score takes values 4p-2 on the diagonal
and -2 off it. Its variance is 16p^3(1-p). The constant has zero
influence. Hence T=max(0,sigma Z), Z standard normal, with mass 1/2 at
zero. In particular a Wald interval using just the selected partition
need not work. The ordinary centered bootstrap at this kink has the
random conditional limiting form (G+G')_+ - G_+ given G, with independent
N(0,sigma^2) variables. Its law depends on G.

## Pointwise confidence intervals by subsampling

Take m -> infinity with m/n -> 0, for example floor(n^(2/3)), and
B -> infinity. Draw B independent uniform subsets of m distinct indices,
allowing overlap between subsets. Refit the full optimizer within each.

    T_b = sqrt(m) (xi_hat_b - xi_hat).

For bounded Lipschitz h, first center at the truth. The average of h
over all subsets has mean tending to E h(T). Its variance is at most
||h||_infty^2 / floor(n/m) by writing it as the conditional expectation
of the average over disjoint blocks of a random permutation. Monte Carlo
sampling adds variance at most ||h||_infty^2/B. Replacing the truth by
xi_hat shifts each statistic by O_p(sqrt(m/n)). Thus the empirical law
converges weakly in probability to the law of T.

If quantiles are continuous and strictly identified, invert signed
quantiles: [xi_hat - c_(1-alpha/2)/sqrt(n), xi_hat - c_(alpha/2)/sqrt(n)].
For a guarantee even at atoms, let c_hat be the empirical (1-alpha)
lower quantile of |T_b|. Choose any fixed epsilon>0 in root-n units.

    [xi_hat - (c_hat+epsilon)/sqrt(n), xi_hat + (c_hat+epsilon)/sqrt(n)]
    intersected with [0,1]

has limiting inferior coverage at least 1-alpha. Indeed if c is the
lower population quantile, c_hat >= c-epsilon/2 with probability tending
to one (use a continuity point strictly below c, or nonnegativity).
The open interval |T| < c+epsilon/2 has probability at least 1-alpha.
Apply Portmanteau. No claim of uniformity over moving laws or finite
sample coverage. The padding cannot automatically be sent to zero.
At a regular positive-variance law ordinary Wald inference is simpler.

Background: [Fang and Santos](https://arxiv.org/abs/1404.3763) and
Politis and Romano (1994), Large Sample Confidence Regions Based on
Subsamples under Minimal Assumptions.
