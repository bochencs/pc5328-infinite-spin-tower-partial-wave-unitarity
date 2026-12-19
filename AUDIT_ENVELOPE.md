# Audit of the negative-weight bounds and the missing endpoint

I checked [ENVELOPE](ENVELOPE.md) independently of its arithmetic implementation. Both triangular tests and the stated bounds are valid for both forward-normalized products. The distinction between arbitrary spaced tails and a tail required to be unitary at *new* levels matters. Below is a complete criterion for attainment of the lower endpoint when no new levels are tested.

## Triangular arrays

The direct expansion of the rational factor in [PROOF (1)](PROOF.md) gives constant coefficient $b(a-1)/(a(b-1))=1+d$ and coefficient $-d(a-1)a^{-r}$ for $r\ge1$. This covers $b=0$ without division by $b$. For lower poles $b<1$, and for higher poles $b>1$, giving the prescribed sign rule. In particular the absolute norm of $F_j-1$ in power coefficients is exactly $2\eta_j$. Since $1<s<a_1\le 3^e$, every majorizing series converges there. The positive constant coefficient of $M$ gives a strict inequality even when an actual omitted coefficient sum vanishes.

The sum of the Legendre coefficients of $x^p$ is one and all are nonnegative. Multiplication by $x$ has this property at each recurrence step. Equivalently, integrating Rodrigues' formula $l$ times by parts gives the displayed double factorial ratio with the factor $2l+1$. Thus the polynomial change of basis contracts the absolute coefficient norm. For $e=2$ the retained powers end at $2(n-1)$ and all odd modes vanish, so there is no untested mode of the retained polynomial. The map $c\mapsto\sum_l(-c_l)_+$ is one-Lipschitz in the absolute coefficient norm. These facts give (9), whence necessity of the stronger (8) and of (7). Conversely the two tail estimates for $\eta_j$ follow from $r-2\ge r/2$ for $r\ge4$. For each fixed level this bounds the majorizer at $s$ and gives absolute convergence of the residue series. Each fixed mode is tested eventually with error tending to zero. Clearing denominators by positive squares preserves all strict signs.

## Monotonicity and the two-sided envelope

The inverse of a higher pole is a strictly positive power series of sum one. The logarithm of the ratio after lifting a higher pole has positive coefficients in every positive degree, by strict decrease of $r^{-p}-(r+2)^{-p}$ for $p>0$. Exponentiation preserves strict positivity of every coefficient. Multiplication by either series is a stochastic map on the relevant Legendre degrees. Its entries are strictly positive because some power carries each degree to each other via the three-term recurrence, with even path length sufficient for the even degrees. This also proves strict contraction of the absolute norm for a vector with both signs. The conclusion persists on infinite tails by factoring off one strict factor and taking the absolute-norm limit in the rest. Thus any upward motion in any higher location strictly improves an old level with positive defect, and otherwise cannot worsen it.

Spacing orders the arithmetic tail below every competitor coordinatewise. A common translation of that tail gives a continuous path to arbitrarily small tail effect by summable domination. This proves the range and the simultaneous extremal bounds as stated. It does not claim that arbitrary combinations of prescribed intermediate values at different levels occur together. For (10), the first omitted pole is at least $\mu_N+\mu_1$. The decreasing integral bound starts at $\mu_N$, giving $h^{e+1}/(e\mu_1\mu_N^e)$ with no endpoint term. Since $\|R\|_{\mathrm L}=1+2D(R)$ by normalization, multiplying this norm bound and using (9) gives exactly (10). The running supremum is justified even though the individual lower estimates need not be increasing. The $x=0$ example bounds the residue itself and entails no lower rate on the negative part.

## Attainment criterion for both products

Let a nonempty finite spaced prefix and any subset of its levels be given. **An infinite spaced continuation attaining the prefix negative weights at the selected levels exists if and only if every relevant Legendre coefficient at each selected prefix level is strictly positive.** Relevant means every spin for $A$, every even spin for $B$. The same tail can serve a finite selection of tests from both products. New levels are not constrained. For rational input the strict test terminates by [PROOF §5](PROOF.md).

Necessity is immediate from removing a higher pole and the strict positivity of the mixing matrix. If the final vector has both signs, the norm drops strictly upon removal. Otherwise it is nonnegative with sum one, and the prefix is strictly positive in every relevant entry.

For sufficiency let $h$ be one selected level and $G(y)$ its current normalized rational residue with strictly positive relevant coefficients. Append $m$ and put $z=1+2m/h$. The additional factor is
$$
       \frac{(z^e-1)((z-2)^e-y)}{((z-2)^e-1)(z^e-y)}.
$$
Old canceled poles remain canceled. For all sufficiently large $m$ the surviving old partial fraction coefficients are multiplied by numbers tending to one and nonzero. The new partial fraction coefficient, in the notation of PROOF §5, is
$$
      D_{\rm new}=\frac{(z^e-1)((z-2)^e-z^e)}{(z-2)^e-1}G(z^e).
$$
For $e=1$ this is bounded since $G$ has a finite limit at infinity. For $e=2$ the finite product has $G(y)=O(1/y)$ at infinity, so $D_{\rm new}/z=O(z^{-2})$. Thus the closest surviving pole has its rescaled coefficient bounded below by a positive constant and the sum of the absolute rescaled coefficients at all farther poles remains bounded. The maximum of the ratios $(z_1+1)/(z_i+1)$ there stays below a fixed number less than one. One cutoff $J$ in PROOF (6) works for every sufficiently large new location. The finitely many lower spins remain strictly positive by uniform convergence of the new factor to one on the physical interval.

Take a common large enough new pole for the selected finite tests, also enforcing spacing and at least doubling. Repeat indefinitely, always requiring strict positivity only at the selected old levels. Their limiting coefficients are nonnegative by convergence, hence their defects vanish. This proves sufficiency. The criterion does not decide the more restrictive question of positive coefficients at every newly generated level for the symmetric product.
