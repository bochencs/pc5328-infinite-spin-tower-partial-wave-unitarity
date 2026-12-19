# Independent audit of the pole-prefix criterion

**Verdict.** I find the finite-prefix characterization, the two extension arguments, and the obstruction to uniform finite reading valid for the convergence hypothesis in [the problem](problem.json), in the forward-positive convention specified in [PROOF](PROOF.md). The new information over the cited #3016 is substantive. Each stage uses finitely many known locations, and a finite failure rules out every future tail.

## Normalization and inverse factor

At $s=h$ the ordered coefficient of $1/(h-s)$ is $(h+t)/(h-t)$ before multiplying the spectator factors. In the symmetric case $h+t=-u$ and $h+u=-t$ give $2h^2/[(h-t)(h-u)]$ after multiplying the ordinary residue by $h^2$. Thus both forward values are one and both $C_e$ match. The opposite ordinary residue sign for the ordered case is correctly disclosed. For $j<k$ one has $b_j<1$, where $b_j=0$ is harmless. For $j>k$, $a_j>b_j>1$ holds for both values of $e$. The coefficient of degree $r>0$ of $H_j$ is
$$
          \frac{(b_j-1)(a_j-b_j)}{(a_j-1)b_j^{r+1}} >0 .
$$
The constant term is positive as well. On distinct nonantipodal points the functions of $v^{\otimes e}$ indeed separate points even for the squared product.

The contour step near $t=-h$ needs the specified nesting of the two circles to avoid $u=0$. The finite residue formula is holomorphic on a fixed small disk there and likewise at zero. The maximum principle therefore extends Cauchy convergence to the interior. The deleted product ratio near one has a positive nonzero limit, as both residues have value one at the endpoint. The geometric coefficient bound in §2 then gives uniform absolute convergence of deviations from one on the entire closed disk. In particular there is no hidden divergence if an interior retained zero masks divergence of a bare forward factor. Separating one deleted factor and taking the Schur product of the remaining positive matrix with unit diagonal gives a genuine strict margin for each fixed test matrix. Strict leading minors are equivalent to positive definiteness at each tested stage. A failure by equality is also detected by strict negative forms at some stage if the infinite input is bad.

## Spacing and stopping

After matching the shifted and unshifted lists, the first uncancelled denominator to the right determines the radius from $1$. In the symmetric case a matching at positive argument cancels the corresponding negative denominator as well. Unmatched negative poles at $-z$ are farther from $1$ than their positive partners. The positive Taylor series argument is therefore valid up to the offending zero. All finite obstructions persist under extension by §2. The two equidistant positivity inputs are confirmed in [Shao and Vichi, §§IV.1, V and Appendix D](https://arxiv.org/html/2607.27300v2). For omission of $L+1$, at $h=L+2$ the compared entries after the common $1,\ldots,L$ are $L+1$ and $L+2$, so the first $2L+2$ entries actually suffice. The displayed claim using $2L+3$ is true but one longer than necessary. The argument against an always-halting adaptive procedure correctly takes the maximum chosen index on the good input.

## Extension arguments

The logarithmic coefficient of the ratio in §4.1 is strictly positive because the derivative of $r^{-e\ell}-(r+2)^{-e\ell}$ is negative. Exponentiation with a positive constant term gives every degree. The three-term recurrence permits the shortest path of length $|j-d|$ between degrees and arbitrarily many added two-step loops. This proves strict positivity on all relevant spins, including a constant-only seed. For the ordered extension any cancelled old pole stays cancelled. The new pole at $z$ has coefficient $-2(z-1)G(z)/(z-3)$, bounded since $G$ has a finite limit at infinity. With the old nearest coefficient separated from zero, all remaining ratios in (6) stay bounded above by a single number less than one. The finite exceptional spins are then handled by convergence. At the new level all numerator and denominator series are positive after reversing the lower-pole signs. Iterated doubling ensures convergence of amplitudes on compacta as required.

The symmetric three-point test gives the stated determinant. The individual factor deficit is $(3d-d^3)/(1+3d/2-d^3/2)$, so the coarse upper bound follows without an unstated spacing assumption. In the compactness argument, a fixed positive first pole plus the spacing constraint give a uniform positive lower bound on all denominators at each fixed index after clearing factors. The non-strict stage conditions are closed and compatible under deletion of the last untested coordinate. Coordinatewise compactness therefore suffices even though the infinite product is calculated only at the end. The claimed decision scope is one-sided for a failed completion.

## Last finite level

The largest denominator survives, so the coefficient-sign cutoff of §5 handles eventual strict positivity on all relevant spins. Vanishing of every high harmonic moment implies a finite harmonic density by uniform density of spherical polynomials. The antipodal averaging in the symmetric case cannot erase a nonzero atomic weight on the selected sequence. This verifies the use of strict minors at the terminal truncation. I did not rely on numeric extrapolation for these arguments.

## Direct witness in §7

I evaluated the two original products with symbolic $s,x$, $t=150(x-1)$ and $u=-s-t$, multiplying first by $300-s$ and $300^2(s-300)$ respectively. After cancelling, setting $s=300$, and cancelling the newly removable forward singularities, both forward values are exactly one. Summing $(-1)^j R((7+\cos(\pi j/4))/8)$ for $0\le j<8$ by exact symbolic arithmetic gave respectively
$$
 -8.04318634719025431\cdot10^{-7},\qquad
 -8.70706400005948585\cdot10^{-6}
$$
after rounding, verifying the revised two thresholds in §7 independently of the partial-fraction decomposition.
