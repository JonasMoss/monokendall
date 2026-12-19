# Estimating the optimal population value

Assume iid real pairs Z=(X,Y), q=P^2 b>0. Write b=1{Y != Y'},
h=sign(X-X')sign(Y-Y')-1{X != X', Y=Y'}, and
g_f=h 1{f(X) != f(X')}. Here P^2 means integration against two
independent draws. Let M=sup_f P^2 g_f and theta=M/q.

## Estimator

Solve max_f U_n(g_f - t b)=0, where U_n averages unordered pairs.
If all observed Y agree the estimate is undefined. All kernels vanish
on the diagonal, so the ratio is exactly the empirical plug-in.

Sort distinct X values into m levels. Let H_ij sum h over observations
at levels i<j. Define W(i,j)=sum of H_ab for i<=a<b<=j.
With F(0)=0, use F(j)=min_{1<=i<=j} [F(i-1)+W(i,j)].
Store minimizing starts and backtrack. The estimate is
(sum H_ij - F(m)) / (number of pairs with unequal Y).
Column suffix sums give W(i,j) from W(i,j-1) in constant time per cell.
Total time O(n^2) including naive pair construction.

## Regular case

For any maximizing f, set r_f(z)=P g_f(z,.) and d(z)=P b(z,.).
The fixed-rule canonical gradient is 2(r_f-theta d)/q by differentiating
both factors of P. If all maximizers have the same r_f almost surely,
this is also the optimal-value gradient. Otherwise the directional
derivative takes the maximum of the active linear derivatives, which
is nonlinear. For binary X and Y with support {0,1} (two variables, all four
cells possible), take P00=P11=p/2, P01=P10=(1-p)/2.
Then q=1/2 and theta=max(0,2p^2-1).
There is a kink at p=1/sqrt(2).

For finite X support this follows immediately from a finite maximum
and the joint U-statistic CLT. In the regular case estimate each gradient
by averaging 2(g_fit - estimate*b)/U_n(b) over the other n-1 observations.
Use their sample SD divided by sqrt(n) as the standard error.
Near a tie pointwise normal inference can be misleading.

## Proof for general X

See [the full proof](proof.md) for the same-sample expansion, canonical
gradient and consistent standard errors under uniqueness of the optimal
comparison. The proof uses one-observation sections of the loss.

See [inference without uniqueness](nonunique.md) for the general theorem.
