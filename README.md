# PC-5328 · Deciding partial-wave unitarity from pole data

[Problem statement](problem.json) · [Main theorem](PROOF.md) · [Quantitative continuation bounds](ENVELOPE.md)

**Answer.** For either product a convergent infinite spectrum is unitary if and only if **every finite prefix is unitary**. More explicitly, at stage $n$ one may use either of the following entirely finite prescriptions on $\mu_1,\ldots,\mu_n$.

* Test the $n$ leading principal minors of each of $n$ explicit rational matrices by [equations (1)–(2)](PROOF.md). The directions defining their rational constants are fixed once, independently of the spectrum.
* Check spacing and use [equations (7)–(8)](ENVELOPE.md). These are triangular scalar recurrences with rational coefficients. They give a computable lower bound on the total negative partial-wave weight at each observed mass. Any strictly positive lower bound rules out every extension. The running maxima converge to the full negative weights.

Both prescriptions use at most $n^2$ sign tests per stage, apart from spacing and arithmetic to form the expressions. They admit rational computation on rational inputs, without locating any pole past the current list. The finite-spectrum case also has a terminating decision procedure, including equality, by the earlier cutoff discussed below. For unrestricted infinite spectra the correct guarantee is finite rejection of every failure. No procedure that only reads finitely many locations on each input can give both answers, even with integer spacings. Section 3 of the main proof constructs opposite completions at arbitrary depths.

**Key step.** At any retained level the inverse of the factor of each deleted higher pole has strictly positive power coefficients summing to one. Removing poles therefore acts by a positivity-preserving contraction on the Legendre coefficients of this particular product. It cannot increase their total negative weight. Raising any higher pole gives a second contraction. For spaced continuations the worst possible tail at all observed levels simultaneously has every additional spacing equal to the first mass-squared location. The infimum is the prefix value. [The attainment argument](AUDIT_ENVELOPE.md) determines exactly when this endpoint is achievable. The test for an entire spectrum still includes every new level.

**Example.** At the second pole of $(100,300,401,502)$ the total negative weights exceed $0.00017362$ and $0.00046061$, respectively, including for any continuation. All spacings are strict. The first three poles alone pass both finite tests strictly. An independent eight-point negative quadratic form gives a short certificate for the four-pole obstruction.

## Prior result and scope

[Qian's contribution #3016](https://github.com/OpenRSI-Foundation/physics-commons/issues/3016) gave a forward moment reformulation, a finite high-spin cutoff and a symmetric counterexample. We use the [finite cutoff](https://github.com/QingyunQian/OpenProblemHunter/blob/6d3cb25ef36dd2b7b00eb94f29b0950189ab9500/problems/PC-005328-forward-hankel/proof.md) in Section 5 with exact equality handling. The new prefix equivalence, finite polynomial tests, optimal stopping limitation and extension bounds address the outstanding infinite case. The equal-spacing input used for the stopping limitation follows from [Shao and Vichi, Sections IV–V and Appendix D](https://arxiv.org/html/2607.27300v2). Neither the test nor its proof needs that example.

Use the coefficient of $1/(h-s)$ for $A$ and $h^2$ times the coefficient of $1/(s-h)$ for $B$, agreeing with the forward-positive convention of the earlier contribution. If “residue” is instead read literally as the ordinary complex residue in $s$ for $A$, its forward value is $-1$ and all nonempty ordered spectra fail. Section 2 treats this distinction explicitly.

## Reproduction

The code uses only Python 3.10 or later and its standard library. Run with assertions enabled. The reported signs are established by rational arithmetic. Decimals display estimates. The primary tests are stated for arbitrary real locations.

~~~bash
python3 -B -W error verify.py
python3 -B -W error envelope.py
python3 -B verify.py finite 1 100 300 401 502
python3 -B envelope.py 2 2 192 100 300 401 502
~~~

In the last command the arguments give product 2, level 2, precision 192 and the observed locations. An unavailable upper bound means the simple geometric estimate needs a longer prefix. It has no bearing on the lower certificate. [Finite test log](verify.log) · [Continuation log](envelope.log) · [Audit of main proof](AUDIT_FOUNDATIONS.md) · [Audit of bounds](AUDIT_ENVELOPE.md).
