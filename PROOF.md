# A finite-prefix characterization of both infinite-spin products

## Result

Use the [PC-5328 problem](problem.json) with the forward-positive convention of [Qian, #3016](https://github.com/OpenRSI-Foundation/physics-commons/issues/3016). For **each** product, the following three conditions on an infinite spectrum are equivalent.

1. The spectrum is unitary.
2. Every finite initial segment is unitary.
3. The explicit polynomial inequalities below hold. At stage $n$ there are just $n^2$ strict sign tests, all in $\mu_1,\dots,\mu_n$ alone. The tests use rational arithmetic on rational locations.

Every failure has a **strict finite witness valid against every continuation**, even with no control of the unknown tail beyond the problem's convergence hypothesis. The tests can run as the poles arrive. No test that always stops after reading finitely many poles can give both answers for unrestricted infinite spectra, even with integer locations satisfying the spacing bound. We prove this by constructing an explicit pair of opposite completions at every depth.

For finite spectra the same polynomial inequalities apply with their list of poles held fixed after the last input. Section 5 also gives a terminating finite test in terms of rational operations and logarithms, with exact treatment of equality for rational data. The finite cutoff in that section is due to [Qian](https://github.com/QingyunQian/OpenProblemHunter/blob/6d3cb25ef36dd2b7b00eb94f29b0950189ab9500/problems/PC-005328-forward-hankel/proof.md).

## 1. Explicit pole inequalities

Fix once and for all a sequence of distinct rational unit vectors $v_i$ dense on the two-sphere, with no two antipodal. For example enumerate the distinct pairs $p,q$ of rational numbers with odd numerators and odd denominators in reduced form, by increasing maximum absolute numerator or denominator, breaking ties lexicographically. Use
$$
        v=\frac{(2p,2q,1-p^2-q^2)}{1+p^2+q^2}.
$$
These parameters are dense in $\mathbb R^2$. The antipodal parameters $(-p,-q)/(p^2+q^2)$ have even reduced denominators. Any other such fixed sequence works.

Choose $e=1$ for the ordered product $A$, $e=2$ for the symmetric product $B$. At stage $n=1,2,\ldots$ take $N=n$ for an infinite input, and $N=\min(n,L)$ for length $L$. For each $1\le k\le N$ put $h=\mu_k$ and define
$$
 a_j=(1+2\mu_j/h)^e,\qquad b_j=(2\mu_j/h-1)^e,\qquad
    y_{i\ell}=(v_i\cdot v_\ell)^e .
$$
Form the following $n$ by $n$ real symmetric matrix from the first $N$ poles:
$$
 \begin{split}
 K^{(n)}_{k,i\ell}
   &= C_e(y_{i\ell})
       \prod_{\substack{1\le j\le N\\j\ne k}}
          \frac{(a_j-1)(b_j-y_{i\ell})}
               {(b_j-1)(a_j-y_{i\ell})},
       \qquad 1\le i,\ell\le n,\\
 C_1(y)&=\frac{1+y}{3-y},\qquad C_2(y)=\frac8{9-y}.
 \end{split}                                                        \tag{1}
$$
The conditions are
$$
 \boxed{\quad
  \det K^{(n)}_k[1:r,1:r]>0,\quad
      1\le k\le N,\quad 1\le r\le n,\quad n\ge1 .
 \quad}                                                              \tag{2}
$$
The intervals $1:r$ include both endpoints. Denominators are nonzero since $\mu_j>0$ and the poles are distinct. Multiplying each matrix by the square of the product of its polynomial denominators gives literal polynomial conditions over $\mathbb Q$ with the same signs. Strict positivity in (2) may equivalently be replaced by positive semidefiniteness of each matrix, tested with **all** principal minors in the non-strict version.

The dimensions in (2) are prescribed in advance. There are no tail sums, angular integrals, spin indices, derivatives, limits inside the tests or bounds to estimate from unobserved poles. A failed leading minor at a given stage rules out a unitary input of that length or longer. A strictly negative quadratic form with rational coefficients always suffices to witness a nonunitary spectrum at some stage.

## 2. Why deleting higher poles preserves positivity

At a pole $h$ put $x=1+2t/h$ and $y=x^e$. For $A$ take the coefficient of $1/(h-s)$, and for $B$ take $h^2$ times the coefficient of $1/(s-h)$ with $u=-s-t$. Evaluating the factor at $h$ cancels the massless singularities and gives $C_e(y)$. Each other pole contributes precisely the factor of (1). Thus the normalized residue $R_{k,N}(x)$ has value one at $x=1$. This convention agrees with the intended positivity and spacing question. If one literally uses the complex residue in $s$ for $A$, its forward value is $-1$ and there are no nonempty unitary ordered spectra under that convention. The $B$ sign is unchanged.

The problem's convergence hypothesis gives convergence of these finite residues to the infinite one, locally uniformly near $[-1,1]$. To see this away from the endpoints take a small $s$-contour about $h$ avoiding the other poles. For an endpoint take a small circle in $t$ about $0$ or $-h$, using an $s$-radius smaller than this circle's radius to avoid $u=0$ there. The resulting finite residues are holomorphic inside that $t$-circle by (1), so uniform convergence extends across it by the maximum principle. The forward value remains one. The same argument, or the absolutely convergent products for spaced poles, applies locally at each fixed level.

For a continuous real zonal kernel $R(v\cdot w)$ on $S^2$, nonnegative Legendre coefficients are equivalent to positive semidefiniteness on every finite set of points. Here this familiar criterion follows immediately from the addition theorem. For one direction our residues are analytic around the segment, so their Legendre series converge absolutely and uniformly. For instance truncate the Laurent series on an annulus after substituting $x=(z+z^{-1})/2$ to get exponentially accurate polynomial approximants, and use orthogonality and $|P_j|\le1$ to bound each coefficient. In the other direction approximate the integrated quadratic form on a real spherical harmonic by finite sums. With normalized surface measure the eigenvalue on degree $j$ is the coefficient of $P_j$ divided by $2j+1$.

The essential property of **these** products is the following. The inverse of the factor of any pole $\mu_j>h$ is
$$
 H_j(y)=\frac{b_j-1}{a_j-1}
        \left(1+\frac{a_j-b_j}{b_j-y}\right),\qquad a_j>b_j>1 .       \tag{3}
$$
It has a strictly positive coefficient of every power of $y$, with coefficient sum $H_j(1)=1$. Hence it gives a positive semidefinite kernel on the sphere. Indeed $y^m$ is a Gram kernel of tensor powers of $v^{\otimes e}$. On distinct nonantipodal points it gives **strictly** positive definite $H_j$, since these tensors separate the points. Explicitly, if a weighted sum of each tensor power is zero, the weighted sum of each polynomial on the distinct vectors $v_i^{\otimes e}$ vanishes. Polynomial interpolation on this finite set forces every weight to vanish.

The inverse product over an infinite deleted tail also converges. At fixed $k$ its finite products have nonnegative coefficients with sum one. At $y=0$ each factor is $(1-1/b_j)/(1-1/a_j)$. One way to see that their infinite product is positive is to choose $x$ with $0<x<1$ close enough to one that the limiting residue and the finite retained residue are positive. At $y=x^e$ the products converge to the positive ratio of these residues. For $0<y<1$, nonnegative coefficients with sum one give
$$
       (1-y)(1-H_j(0))\le 1-H_j(y)\le 1-H_j(0).
$$
Consequently $\sum_{\rm tail}(1-H_j(0))<\infty$. The products converge uniformly on $|y|\le1$ since $|1-H_j(y)|\le 2(1-H_j(0))$ there. Their limit is a positive semidefinite kernel with diagonal one.

At every retained level the truncated residue equals the full one multiplied by the deleted inverse product. The entrywise product of two positive semidefinite matrices is positive semidefinite, as seen by tensoring Gram vectors. When at least one pole is removed the product is strictly positive definite on the stipulated points. Indeed separate one strictly positive definite factor $H_j\succeq \epsilon I$ on the finite set. All the remaining factors together with the full residue give a positive semidefinite matrix with diagonal one, so the product dominates $\epsilon I$.

This proves both the prefix property and (2) for every proper prefix of a unitary input. Conversely, positivity of all prefixes implies positivity in the uniform limit. More strongly, checking just (2) suffices. Any fixed square block on the enumerated points is eventually tested as part of a larger positive matrix. Passage to the limit gives positive semidefiniteness on the dense sequence, then on the whole sphere by continuity. Thus even a single negative quadratic form for the full residue is detected by a finite test. If it is strictly negative, the points can first be approximated by the prescribed points and the vector by a rational vector, and the negativity persists for all sufficiently late prefixes.

The proof of strictness for finite inputs at their last level of truncation is given in §5. Infinite inputs never require that extra argument.


## 3. A spacing obstruction and the optimal stopping limitation

For each $k$ compare these two increasing lists, padding a finite list by infinities:
$$
  (\mu_{k+1}-\mu_k,\ \mu_{k+2}-\mu_k,\ldots)
       \quad\text{and}\quad
  (\mu_1,\mu_2,\ldots).
$$
For either unitary product the **first list must be lexicographically at least the second**. In particular this implies the familiar spacing bound and constrains every subsequent gap following equality.

To prove it, first take a finite spectrum. In (1) the denominator poles in $x>1$ are the points $1+2\mu_j/h$, including the pole from $C_e$ at $3$. The numerator zeros there are $1+2(\mu_j-h)/h$ for $j>k$. Matched entries cancel. If the first mismatch has the shifted entry smaller, there is a residue zero in $1<x<x_*$ before the first uncancelled denominator pole $x_*$. This is impossible. A rational function analytic up to that zero, with all singularities real and outside $(-x_*,x_*)$, has a Taylor series about $1$ reaching it. All Taylor coefficients there are nonnegative by the Legendre expansion, since each $P_j^{(r)}(1)\ge0$ and termwise differentiation is valid by exponential convergence and polynomial derivative bounds. Its value at $1$ is one. For infinite spectra a bad first mismatch already occurs at some finite prefix, so §2 proves the claim. In particular no favorable adjustment at higher energy can repair that mismatch.

For a sharp information limitation take the integer spectrum $\mu_j=j$. It is unitary for both products in four dimensions by the equidistant result of [Shao and Vichi, §§IV–V and Appendix D](https://arxiv.org/html/2607.27300v2). For any $L\ge1$, keep $1,\ldots,L$ but omit $L+1$ and use $L+2,L+3,\ldots$ afterwards. This second spectrum still obeys the spacing bound, with the required meromorphic convergence by normal product convergence. At $h=L+2$ the two lists match for $L$ entries and then give $L+1<L+2$. Consequently **both products fail** for this completion. Already the prefix through $2L+3$ forces failure. The two infinite inputs agree on their first $L$ poles. This excludes any universally terminating decision from finitely many coordinate queries, since on the unitary input such a procedure would inspect only finitely many indices. Conversely (2) detects every bad rational input in finite time, and the strictly negative rational quadratic-form witnesses work even with convergent enclosures for real coordinates.

For example $(1,3,4,5)$ fails at $h=3$. The first two shifted entries are $1,2$ compared with $1,3$ in the pole list. This is an obstruction even for the ordered case. One can make **every gap strict** in this example and in the counterexamples at arbitrary depths. At the finite failing prefix some negative quadratic form is strict and persists by continuity under small changes of the poles. Hold $\mu_1=1$ fixed, add $(j-1)\epsilon$ to the other entries and choose $\epsilon>0$ sufficiently small, continuing with gaps $1+\epsilon$. The failure persists by §2.

## 4. Restrictions on extending a finite spectrum

### 4.1 Raising the next pole helps every old level

Fix a prefix and consider only unitarity at its existing levels after adding $m$ above its last pole. The set of accepted $m$ is an upper interval, possibly empty. Any accepted value becomes strictly positive at every relevant spin of every old level if $m$ is increased. Here relevant means all spins for $A$ and even spins for $B$.

Indeed write $F_m=1/H_m$ for the new factor at an old level. For $m'>m$ the logarithm of $F_{m'}/F_m$ has, in every positive degree $\ell$ in $y$, coefficient
$$
    \frac{b_m^{-\ell}-a_m^{-\ell}
           - b_{m'}^{-\ell}+a_{m'}^{-\ell}}{\ell}>0 .
$$
This follows since $r^{-e\ell}-(r+2)^{-e\ell}$ decreases for $r=2m/h-1>1$. The constant term exponentiates to a positive number. Thus the ratio has strictly positive coefficients in every power of $y$. To justify the assertion about spins, the product of a nonzero positive residue with such a kernel has positive projection at every relevant spin. Choose any $P_d$ with strictly positive coefficient of the residue. For a target $j$ choose an integer $r$ with $er\ge|j-d|$ and $er\equiv j-d\bmod 2$. The coefficient of $P_j$ in $x^{er}P_d$ is strictly positive by the three-term recurrence for $xP_l$, following a path of nonnegative degrees from $d$ to $j$. All other contributions are nonnegative. The same argument with (3) proves strict spin positivity for every proper prefix of a unitary input.

### 4.2 Exact extendibility test for the ordered product

A finite ordered spectrum extends to an infinite unitary ordered spectrum **if and only if** every spin coefficient at every level of the finite spectrum is strictly positive. This is a finite test by §5. One can demand any prescribed lower growth rate for the added locations.

Necessity follows from §4.1. For sufficiency add $m$ large. At each old level the finite partial fractions in §5 retain all their original nonzero poles, with coefficients converging to the original ones, plus one pole at $z=1+2m/h$. The coefficient at that new pole stays bounded as $m\to\infty$. In fact the added factor is
$(z-1)(z-2-x)/[(z-3)(z-x)]$, with pole coefficient $-2(z-1)/(z-3)$, and the old rational residue stays bounded at infinity. Therefore the positive nearest-pole dominance in §5 holds for every sufficiently large spin **uniformly** for all sufficiently large $m$. Indeed the old nearest coefficient is bounded away from zero, the other old coefficients are bounded, and all the ratios in (6) are uniformly bounded below one. The finitely many remaining coefficients stay positive by convergence on the physical segment.

At the new level $h=m$, choose $m>2\max_j\mu_j$. Every lower-pole numerator in (1) is then a positive multiple of $x+1-2\mu_j/m$, with denominator $1+2\mu_j/m-x$ and positive normalization after reversing the numerator sign. Together with $C_1$ this gives a strictly positive Taylor coefficient at every degree in $x$. The new level is strictly positive in every spin by the recurrence just used. Iterate with at least doubling growth, which also ensures local normal convergence of the infinite product away from the poles. Every prefix is unitary, so §2 proves the assertion. For example this constructs infinite non-equidistant unitary ordered inputs from the one-pole seed. The construction works from **any** strictly admissible finite data.

### 4.3 A universal upper bound and finite completion tests for the symmetric product

At every level after the first, a unitary symmetric spectrum satisfies
$$
 \boxed{\qquad
      \mu_k\le \frac{6}{1-9/(8\sqrt2)}
               \sum_{i<k}\mu_i
              <30\sum_{i<k}\mu_i .
 \qquad}                                                             \tag{4}
$$
By §2 it suffices to work with a finite spectrum whose highest pole is $h=\mu_k$. The normalized residue there vanishes at $x=2\mu_i/h-1$ for any lower pole. Take two unit vectors with that dot product and a third perpendicular to both. The three-point Gram determinant gives $1-2R_{k,k}(0)^2\ge0$. If $h\le2\max_{i<k}\mu_i$, (4) holds already. Otherwise put $d_i=2\mu_i/h<1$. From (1)
$$
 |R_{k,k}(0)|
     =\frac89\prod_{i<k}
      \frac{(1+d_i/2)(1-d_i)^2}{(1-d_i/2)(1+d_i)^2}
     \ \ge\ \frac89\left(1-6\sum_{i<k}\mu_i/h\right).
$$
Each factor lies in $[0,1]$ and its deficiency from one is
$(3d_i-d_i^3)/(1+3d_i/2-d_i^3/2)\le3d_i$.
This proves (4). The constant is not claimed optimal. In particular a fixed number of lower levels cannot accommodate a pole sent to infinity in the symmetric product.

There is also an exact hierarchy to decide **obstructions to any infinite completion** for finite symmetric data, or for simultaneous ordered and symmetric positivity. Given the prescribed prefix, at every depth $n$ beyond it ask for *some* further poles through $n$ obeying spacing, the coarse bound $\mu_j\le30\sum_{i<j}\mu_i$ for all $j>1$, and all the **non-strict, positive semidefinite** stage tests through $n$. These are finite systems of polynomial inequalities with bounded variables. For rational prescribed data each question is decidable by real quantifier elimination. The prefix has an infinite completion iff every such system is feasible. Necessity follows from the preceding results. For sufficiency, the upper bound gives compact coordinate ranges at each fixed index. The constraints are closed by spacing and pole positivity, so a diagonal subsequence of longer and longer feasible vectors gives one infinite solution. Spacing guarantees normal convergence, since the deviations of the product factors from one are $O(\mu_j^{-2})$ for $A$ and $O(\mu_j^{-3})$ for $B$ on compact sets away from the poles. Section 2 now applies. Thus failure of extendibility itself admits a finite obstruction for the symmetric problem.


## 5. Terminating finite test and equality cases

For clarity here is a full specification of the finite calculation, adapting [Qian's finite cutoff](https://github.com/QingyunQian/OpenProblemHunter/blob/6d3cb25ef36dd2b7b00eb94f29b0950189ab9500/problems/PC-005328-forward-hankel/proof.md) to (1). Fix $N$ and $k$ and use the right side of (1) as a rational function $G(y)$. Compute
$$
    D_i=[(a_i-y)G(y)]_{y=a_i},\qquad
    D_\infty=
        \begin{cases}
         -\prod_{i\ne k}(a_i-1)/(b_i-1),&e=1,\\
         0,&e=2.
        \end{cases}
$$
Remove the $i$ with $D_i=0$. These are precisely the cancelled poles. The largest remains because $a_N>b_j$ for every other-pole numerator. Relabel the remaining terms in increasing order of $z_i=1+2\mu_i/h$, and put $A_i=D_i/z_i^{e-1}$. The complete decomposition is $G(y)=D_\infty+\sum_i D_i/(z_i^e-y)$. Define
$$
 \begin{split}
 Q_0(z)&=\tfrac12\log((z+1)/(z-1)),\qquad Q_1(z)=zQ_0(z)-1,\\
 (l+1)Q_{l+1}(z)&=(2l+1)zQ_l(z)-lQ_{l-1}(z),\qquad l\ge1 .
 \end{split}
$$
For each relevant $l$ the sign to test is that of
$$
             D_\infty\mathbf1_{l=0}+\sum_i A_i Q_l(z_i).             \tag{5}
$$
In fact this is the coefficient divided by $2l+1$. Here $Q_l(z)=\frac12\int_{-1}^1 P_l(x)/(z-x)\,dx$, which gives the recurrence. For $e=2$ partial fractions in $\pm z$ give the same formula on even spins, while odd spins vanish. Rodrigues' formula and integration by parts give
$$
 Q_l(z)=2^{-l-1}\int_{-1}^1\frac{(1-x^2)^l}{(z-x)^{l+1}}\,dx>0.
$$
Choose the first integer $J\ge1$ such that
$$
 \sum_{i>1}|A_i|
        \left(\frac{z_1+1}{z_i+1}\right)^{J+1}
           < |A_1| .                                                  \tag{6}
$$
It exists, and all relevant spins $l\ge J$ have the sign of $A_1$ by the integral comparison. Thus require $A_1>0$ and (5) nonnegative for the finitely many relevant $l<J$. Use strict comparisons instead for the extension test of §4.2.

For rational input all pole comparisons through (6) are rational. Expression (5) is rational plus a rational linear combination of logarithms of positive rationals. It vanishes iff the rational part vanishes and each rational prime has zero total exponent under the logarithms. To see this clear denominators. If the integer constant is nonzero, equality would make a nonzero integral power of $e_{\rm Euler}$ rational, impossible by transcendence. Otherwise use unique factorization. Thus equality is a finite exact test, and in the nonzero case interval refinement determines the sign. The companion code also uses rational partial sums for the logarithms.

Finally strict positive definiteness in (2) at the final truncation of a unitary finite input follows from eventual strict positivity at every relevant spin. If a quadratic form on the prescribed points vanished, the corresponding finite signed atomic measure would annihilate every sufficiently high spherical harmonic by the addition theorem. For $B$ first average this measure with its antipodal image, also annihilating odd modes. A measure with this property agrees with a finite harmonic polynomial density on all spherical harmonics and hence on all continuous functions by polynomial density. An atomic measure equal to a continuous density must vanish. The points are distinct and nonantipodal, so every original weight vanishes. This completes the proof of (2) also for finite inputs.

## 6. Scope and comparison

The problem was motivated by [Shao and Vichi](https://arxiv.org/abs/2607.27300) and the separation condition in [§4.3 of arXiv:2609.29919](https://arxiv.org/html/2609.29919v1). [Qian, #3016](https://github.com/OpenRSI-Foundation/physics-commons/issues/3016) established the finite high-spin cutoff and full-spectrum forward Hankel reformulation. The full-spectrum criteria there involve the entire infinite input at each level. The finite-prefix theorem uses the strict positive inverse factors (3) to eliminate **every dependence on the unobserved tail** at each stage. It turns this into prescribed finite polynomial checks, gives the sharp finite-observation limitation, and controls extension of partially specified data. No finite computation is claimed to accept every good infinite input. Such a requirement would contradict §3.


## 7. A four-pole obstruction with all spacings strict

Both products fail for every spectrum starting with
$$
                (100,\ 300,\ 401,\ 502).
$$
All the gaps of this prefix exceed $\mu_1$. The first three poles **do** give a strict unitary spectrum for each product, as checked in the log below. For a direct four-pole witness set $h=300$, and take eight points at a common latitude on $S^2$, with horizontal radius squared $1/8$ and azimuths $j\pi/4$. Write $R$ for the normalized residue of the four-pole prefix. Its kernel matrix on these points has alternating eigenvector $((-1)^j)_{j=0}^7$. The eigenvalue is
$$
 1+2R(7/8)+R(3/4)
       -2\{R(7/8+\sqrt2/16)+R(7/8-\sqrt2/16)\}.
$$
This rational number is less than $-8\cdot10^{-7}$ for $A$ and less than $-8.70\cdot10^{-6}$ for $B$. The conjugate sum needs only rational arithmetic. The prefix theorem makes this a certificate against arbitrary extensions. Adding the infinite tail $603,704,805,\ldots$ gives explicit strictly spaced, normally convergent infinite counterexamples.

[verify.py](verify.py) contains the polynomial test, rational finite decision procedure and checks. Run it with Python 3.10 or later and no extra packages. See [verify.log](verify.log) for the output. Each logarithmic sign is certified by a finite rational enclosure after an exact test for equality.

