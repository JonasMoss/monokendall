# Population risk reduction with ties

Take two independent draws (X,Y), (X',Y') from any joint law. Write
U = sign(X-X'), V = sign(Y-Y'), A = sign(f(X)-f(X')).
Keep L(Y,f(X)) = E|V-A|. Assume qY = P(V != 0) > 0.
The constant risk is qY. Put qX = P(U != 0).

Pointwise, |V|-|V-A| = VA - 1{V=0, A!=0}. For nondecreasing f,
A = U 1{A!=0}. Thus the optimal fractional risk reduction is

    xi(Y|X) = sup_f E[(UV - 1{V=0}) 1{A!=0}] / qY.

For strictly increasing scores this becomes

    B = (C-D-TY)/qY = sqrt(qX/qY) tau_b - TY/qY,

where C,D are concordance and discordance probabilities, TY is the
probability of a tie only in Y, and tau_b = E[UV]/sqrt(qX qY)
when qX > 0. If X is constant, xi = B = 0.

For each interval I of positive X mass p, define w(I) as C-D-TY
computed under the conditional law given X in I. Then

    xi = B - inf sum_I p(I)^2 w(I) / qY

over disjoint interval families, including the empty family. Use open,
closed or half-open endpoints as appropriate since boundary atoms matter.
Each plateau removes exactly its internal gain. Conversely collapse
each interval to an interior point and leave everything else fixed.
Singletons contribute zero. The series converges absolutely.

The constant and identity scores give max(0,B) <= xi. Since a tie only
in X forces unit loss, xi <= 1 - P(U=0,V!=0)/qY.
If Y is a nondecreasing function of X, xi = 1.

Example: X uniform on {1,2,3}, Y = 1{X=3}. Then qX=6/9, qY=4/9,
C=4/9, D=0, TY=2/9. Strict gain is 1/2, tau_b = sqrt(2/3).
Pooling 1 and 2 predicts Y perfectly. In reverse the identity attains
the upper bound 2/3.
