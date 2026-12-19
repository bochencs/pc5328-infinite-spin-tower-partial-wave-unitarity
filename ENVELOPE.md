# Optimal continuation bounds and a second pole-only criterion

Here is a quantitative form of the [prefix theorem](PROOF.md) for PC-5328. It determines the best and worst effects of arbitrary unobserved higher poles **at every observed level**. It also gives a second characterization using triangular scalar arrays, with explicit error bounds and no sampling of directions. The proof applies to both products.

Write $e=1$ for $A$ and $e=2$ for $B$. Use the forward-positive normalization of [Section 2](PROOF.md). Impose $\mu_{i+1}-\mu_i\ge \mu_1$, already necessary by Section 3. This guarantees normal convergence of the products and allows precise control of the tail. At a level $h=\mu_k$ let
$$
     R(x)=\sum_{l\ge0}c_l P_l(x),\qquad D(R)=\sum_{l\ge0}(-c_l)_+ .
$$
Here $D$ is the total negative partial-wave weight, zero exactly at unitarity of the level. For $B$ the odd coefficients vanish. All the series used below converge absolutely. We first state the test without needing to compute any $c_l$.

## 1. A scalar array with rational entries

At stage $n$ read $N=n$ poles or all $N=L$ poles if a finite list of length $L<n$ has ended. For each $k\le N$ define
$$
 \begin{aligned}
  a_j&=(1+2\mu_j/h)^e,\quad b_j=(2\mu_j/h-1)^e,\quad
  s=(1+a_1)/2,\\
  d_j&=(a_j-b_j)/(a_j(b_j-1)),\quad
  \eta_j=\operatorname{sign}(j-k)d_j\qquad(j\ne k),\\
  C_1(y)&=(1+y)/(3-y),\qquad C_2(y)=8/(9-y).
 \end{aligned}
$$
In particular $1<s<a_1$ and $\eta_j=|d_j|$. Work in the polynomial ring modulo $y^n$. Form the $n$ rational expressions $u_r$ from
$$
 \sum_{r=0}^{n-1} u_r y^r
  \equiv C_e(y)\prod_{j\ne k,\ j\le N}
 \left[1+d_j-d_j(a_j-1)\sum_{r=1}^{n-1}a_j^{-r}y^r\right]
 \pmod {y^n}.
$$
Use the following positive tolerance and scalar sums, with $0\le t<n$ and $l=et$:
$$
 \begin{aligned}
   M(z)&=C_e(z)\prod_{j\ne k,\ j\le N}
          \left[1+\eta_j+\eta_j(a_j-1)\frac{z}{a_j-z}\right],
       &E&=s^{-n}M(s),\\
   q_l&=(2l+1)\!\!\!
     \sum_{\substack{0\le r<n,\ er\ge l\\er-l\ \mathrm{even}}}
     u_r\,\frac{(er)!}{(er-l)!!(er+l+1)!!}.
 \end{aligned}
$$
Take $0!!=1$. The conditions for each product are spacing and
$$
 \boxed{\qquad q_{et}+E>0\qquad (1\le k\le N,\ 0\le t<n,\ n\ge1).\qquad}       \tag{7}
$$
Each stage has at most $n^2$ comparisons. These involve just rational operations on observed poles. Multiplication by squared denominators converts them into polynomial inequalities. As an alternative with the same necessity and sufficiency use
$$
          W_{k,n}:=\sum_{t=0}^{n-1}(-q_{et})_+ < E .                      \tag{8}
$$
The positive part in (8) needs only comparisons. Both versions give exact infinite characterizations. Section 5 of the main proof supplies a terminating test for finite rational data.

**Proof.** At $y=x^e$ the factor of pole $j\ne k$ in the normalized residue is
$$
         F_j(y)=1+d_j-d_j(a_j-1)y/(a_j-y) .
$$
Let $R_{k,N}$ be the resulting prefix residue. Its full power series in $y$ is absolutely majorized coefficient by coefficient by $M$. The sum of the absolute values of the omitted coefficients of degrees $\ge n$ is strictly less than $E$, since the constant term of $M$ is positive. In Legendre coordinates the monomial $x^p$ has nonnegative coefficients summing to one, by the recurrence for $xP_l$. Its coefficient at degree $l$ for $p\ge l$ with $p-l$ even is $(2l+1)p!/((p-l)!!(p+l+1)!!)$ by Rodrigues' formula and the beta integral, and is zero otherwise. Thus the coefficients of the retained polynomial are precisely the $q_l$ above. The error in the sum of absolute coefficient differences, including all omitted spins, is strictly less than $E$. In particular
$$
              |D(R_{k,N})-W_{k,n}|<E .                               \tag{9}
$$
If the full input is unitary, every prefix is unitary by the positive inverse factors. This gives (8) and hence (7).

Conversely, fix $k$. As $n$ grows, $M(s)$ stays bounded. Indeed $s$ is fixed, $(a_j-1)s/(a_j-s)$ is bounded and at $r=2\mu_j/h\ge4$,
$$
 \eta_j=
 \begin{cases}
  2/[(r+1)(r-2)] & e=1,\\
  4/[(r+1)^2(r-2)] & e=2
 \end{cases}
 \qquad\le (h/\mu_j)^{e+1}.
$$
Spacing gives summability. The same bound yields convergence of the product in the norm of absolutely summable power coefficients, since $\|F_j-1\|_1=2\eta_j$ in that norm. Consequently every fixed $q_l$ converges to the full residue coefficient and $E\to0$ exponentially at fixed $k$. Condition (7) implies nonnegativity at every spin and level.

## 2. Sharp bounds from the given prefix

Fix any spaced nonempty prefix $\mu_1,\ldots,\mu_N$. Use the notation $D_{k,N}=D(R_{k,N})$. Let $D_{k,*}$ correspond to the continuation
$$
                 \mu_{N+i}=\mu_N+i\mu_1,\qquad i\ge1.
$$
For every $k\le N$ the **exact** range of $D$ over all infinite spaced continuations at that level has infimum $D_{k,N}$ and maximum $D_{k,*}$. Every intermediate value is attained. Both extremal bounds hold simultaneously for all retained levels. In particular, all infinite spaced completions preserve unitarity at every retained level iff this one arithmetic continuation does. This assertion concerns the retained levels only. New levels require their own checks.

**Proof.** Write $\|R\|_{\mathrm L}=\sum |c_l|=1+2D(R)$, with the last equality following from $R(1)=1$. The norm is submultiplicative. Each $P_iP_j$ has nonnegative Legendre coefficients by the sphere addition theorem and the Schur product of their Gram matrices. The coefficients sum to one, so expansion of both factors and the triangle inequality prove the claim. The inverse factor of a deleted higher pole and the ratio obtained by moving a higher pole upwards both have nonnegative power coefficients summing to one, by Sections 2 and 4.1 of the main proof. Each has Legendre norm one. Thus deleting a higher pole or moving it upwards cannot increase $D$. Compare finite prefixes of equal length coordinate by coordinate, or just multiply their factor ratios. The arithmetic completion gives the smallest possible higher locations. Passing to the absolutely convergent limit proves both inequalities.

For $u\ge0$ take the completion $\mu_{N+i}=\mu_N+i\mu_1+u$. The tail products depend continuously on $u$ in the same norm by summable domination, and tend to one as $u\to\infty$. The intermediate value assertion follows. When $D_{k,N}>0$ the infimum is unattainable for an infinite tail. Multiplying the completed residue by even one inverse factor mixes every relevant spin into every other one with strict positive weight by Section 4.1. Since both signs are present, the triangle inequality is then strict at at least one spin. Likewise lifting an entire tail with positive $D$ strictly reduces it. This also determines the remaining endpoint. The infimum is attained precisely when **all relevant prefix coefficients at that level are strictly positive**. Necessity follows by deleting a higher pole with strictly positive mixing. For sufficiency insert an arbitrarily distant new pole. At the old level its factor tends to one, the rescaled coefficient of its new partial fraction is bounded, and the nearest surviving old pole keeps a strictly positive coefficient. Thus the high-spin cutoff in Section 5 of [the main proof](PROOF.md) works uniformly for all sufficiently distant insertions. Finitely many low spins are stable by strict positivity. Iterate with at least doubling growth and take the limit. This works simultaneously for any finite choice of observed levels from either or both products. See [the full attainment proof](AUDIT_ENVELOPE.md) for the partial-fraction estimate.

## 3. Two-sided estimates without an infinite product

If $\mu_N\ge2h$, let
$$
       B=\frac{h^{e+1}}{e\,\mu_1\mu_N^e}.
$$
Then for any infinite spaced continuation with negative weight $D_k$,
$$
 \boxed{\quad
     (W_{k,n}-E)_+ \le D_{k,N}\le D_k
      \le \frac{(1+2W_{k,n}+2E)\exp(2B)-1}{2}.
      \quad}                                                         \tag{10}
$$
In particular at fixed $k$ the uncertainty is $O(\mu_N^{-e})+O(s^{-n})$ with a constant depending on the level and the spectrum. For a finite list with no missing poles set $B=0$ regardless of the size of the last location. For a completely rational upper bound when $2B<1$, replace the exponential by $1/(1-2B)$.

Indeed the norm of the product of the unknown factors is bounded by
$$
 \prod_{j>N}(1+2\eta_j)\le\exp\left(2\sum_{j>N}\eta_j\right)\le e^{2B},
$$
using
$$
 \sum_{i=1}^\infty\left(\frac{h}{\mu_N+i\mu_1}\right)^{e+1}
 \le\frac1{\mu_1}\int_{\mu_N}^{\infty}(h/x)^{e+1}dx=B .
$$
Submultiplicativity, monotonicity and (9) give (10). In particular the exact full negative weight obeys
$$
          D_k=\sup_{n\ge k}\,(W_{k,n}-E)_+ .
$$
The lower bounds hold even before the displayed cutoff on $\mu_N$. A single positive lower bound rules out every continuation, and their running maximum converges to the exact defect.

The same power of the last location is in general necessary for **the residue itself**, even with the spacing fixed. For example take $\mu_j=j$, $k=1$, $N\ge2$. The first $N$ poles used alone and the full integer continuation differ at $x=0$ by
$$
    R_{1,N}(0)\left(\prod_{j>N}(1+\eta_j)-1\right)
      \ge C_e(0)\sum_{j>N}\eta_j .
$$
The sum is of order $N^{-e}$ by the exact formulas above. Infinite tails with arbitrarily small effect at this level are obtained by translating the remaining sequence far enough to the right. This example is for the residue, with no claim of an optimal lower rate for its negative weight.

For an explicit certificate take the spaced prefix $(100,300,401,502)$ and level $h=300$. With 192 retained terms (9) puts $D_{2,4}$ between $0.00017362$ and $0.00017363$ for $A$, and between $0.00046061$ and $0.00046062$ for $B$. Both lower bounds hold against **every** continuation. An additional pole at $602$ increases the negative weight strictly more than a pole at $1000$, and both increases are strictly positive. The [replay log](envelope.log) displays rounded values. The asserted strict comparisons are made with exact fractions.

The accompanying [exact arithmetic checks](envelope.py) verify the rational recurrences and bounds independently of the angular Gram test.
