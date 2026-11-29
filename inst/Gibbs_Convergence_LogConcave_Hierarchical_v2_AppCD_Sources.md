# Explicit Convergence Bounds for Two-Block Gibbs Samplers in Hierarchical Models with Log-Concave Likelihoods: Appendices C and D (sources and statements of cited results)

*Part of a paper split across several files; Sections 1–7 are in [`Gibbs_Convergence_LogConcave_Hierarchical_v2_Main.md`](Gibbs_Convergence_LogConcave_Hierarchical_v2_Main.md).*

- [`Gibbs_Convergence_LogConcave_Hierarchical_v2_Main.md`](Gibbs_Convergence_LogConcave_Hierarchical_v2_Main.md): Sections 1–7
- [`Gibbs_Convergence_LogConcave_Hierarchical_v2_AppA1_Lemmas.md`](Gibbs_Convergence_LogConcave_Hierarchical_v2_AppA1_Lemmas.md): Appendix A, part 1: §A.1–A.5 (supporting lemmas; proofs of the lemmas of Section 2)
- [`Gibbs_Convergence_LogConcave_Hierarchical_v2_AppA2_Proofs.md`](Gibbs_Convergence_LogConcave_Hierarchical_v2_AppA2_Proofs.md): Appendix A, part 2: §A.6–A.8 (proofs of Theorem 3.1 and of the results of Section 4 and Appendix F)
- [`Gibbs_Convergence_LogConcave_Hierarchical_v2_AppB_Lineage.md`](Gibbs_Convergence_LogConcave_Hierarchical_v2_AppB_Lineage.md): Appendix B (assumptions behind each result; lineage charts for Theorem 3.1 and Corollaries 4.7–4.8)
- [`Gibbs_Convergence_LogConcave_Hierarchical_v2_AppCD_Sources.md`](Gibbs_Convergence_LogConcave_Hierarchical_v2_AppCD_Sources.md): Appendices C and D (sources and statements of cited results)
- [`Gibbs_Convergence_LogConcave_Hierarchical_v2_AppE_Families.md`](Gibbs_Convergence_LogConcave_Hierarchical_v2_AppE_Families.md): Appendix E (families: logit, Poisson, probit, complementary log-log, Gamma)
- [`Gibbs_Convergence_LogConcave_Hierarchical_v2_AppF_StartingValues.md`](Gibbs_Convergence_LogConcave_Hierarchical_v2_AppF_StartingValues.md): Appendix F (starting values at the ICM point: joint mode, a priori offsets, optional gradient routes)
- [`Gibbs_Convergence_LogConcave_Hierarchical_v2_Legacy.md`](Gibbs_Convergence_LogConcave_Hierarchical_v2_Legacy.md): Legacy redundant material

---

## Appendix C. Sources of external results

Full statements of the cited results are in Appendix D. Each row gives the result as used, where it is used, the exact source, the source's hypotheses, and how our setting meets them. Results not listed are proved in the text or in Appendix A, or are standard inequalities (Jensen, Minkowski, Cauchy–Schwarz, Markov, the triangle inequality).

| result used | where | exact source | hypotheses in the source | verification here |
|---|---|---|---|---|
| Marginals of strongly log-concave densities are strongly log-concave, with the marginal covariance parameter | Lemma A.1, hence A.2(iii), A.6, A.7, A.4 | Saumard and Wellner (2014), Theorem 3.8; attributed there to Brascamp and Lieb (1976), Theorem 4.3, p. 380, and to Simon (2011), Theorem 13.13 | $`p\in\mathrm{SLC}_2(0,\Sigma,m+n)`$, i.e. $`p=g\varphi_\Sigma`$ with $`g`$ log-concave; no smoothness | $`K`$-strong log-concavity is $`\mathrm{SLC}_2`$ with $`\Sigma=K^{-1}`$ (Saumard and Wellner, Definition 2.9); the affine change of variables is in the proof of Lemma A.1 |
| Transportation inequality $`W_2^2\le\tfrac2c\,D`$ for uniformly convex potentials, arbitrary norms | Lemma A.4(ii), hence Theorem 3.1(1) when $`\mathrm{rank}A_i\ge2`$ | Bobkov and Ledoux (2000), Proposition 4.2 | $`\mu=e^{-V}dx`$ on a finite-dimensional normed space, $`V`$ convex, condition (3.6) with $`p\ge2`$, $`c>0`$; $`\nu\ll\mu`$ with finite $`p`$-th moment; no $`C^2`$ | (3.6) holds with $`p=2`$, $`c=1`$ in the norm $`\Vert \cdot\Vert _K`$, by $`K`$-strong convexity; tilts have Gaussian tails |
| Existence of optimal couplings | Lemma A.4(iii) | Villani (2009), Theorem 4.1 | Polish spaces; cost lower semicontinuous and bounded below | $`\mathbb R^q`$; cost $`\Vert x-y\Vert ^2_K\ge0`$, continuous |
| Measurable selection of optimal plans | Lemma A.4(iii), Theorem 3.1(1) | Villani (2009), Corollary 5.22 | Polish spaces; cost continuous and bounded below; $`\omega\mapsto(\mu_\omega,\nu_\omega)`$ measurable | $`(\gamma,\tilde\gamma)\mapsto(f_i(\cdot\mid\gamma),f_i(\cdot\mid\tilde\gamma))`$ is continuous in TV by dominated convergence |
| $`W_1`$-contraction implies an $`L^2`$ spectral-radius bound for reversible chains | Lemma A.10, Theorem 3.1(3) | Ollivier (2009), Proposition 29 (arXiv:math/0701886v4 numbering); definitions in Definitions 1–3 and 18 | Polish space; $`x\mapsto m_x`$ measurable with finite first moments; coarse Ricci curvature $`\ge\kappa>0`$; average spread $`\sigma<\infty`$; $`\nu`$ reversible | Checked in the proof of Lemma A.10: $`\kappa\ge1-\rho`$, $`\sigma^2\le p(1+\rho_{\rm hi})`$, reversibility from $`K=TT^*`$ |
| Brascamp–Lieb variance inequality | not needed (the linear case is Lemma A.2(iii)) | Brascamp and Lieb (1976), Theorem 4.1; Saumard and Wellner (2014), Proposition 10.1(a); Bobkov and Ledoux (2000), Proposition 2.1 | $`V\in C^2`$, strictly convex | not used; Lemma A.2(iii) proves the needed case without $`C^2`$ |
| Tweedie's formula (attribution only) | Lemma A.7 | Efron (2011); Robbins (1956) | normal location model | the identity used is proved directly in Lemma A.7 |
| A differentiable convex function on $`\mathbb R^d`$ is continuously differentiable | Lemma 2.8 | Rockafellar (1970), Corollary 25.5.1 | $`f`$ convex and finite on an open convex set, differentiable there | $`f=-\ell_i`$ is finite and convex on $`\mathbb R^q`$ (LC), and differentiable by step 1 of the proof |
| For convex $`C^1`$ functions, the quadratic upper bound is equivalent to an $`L`$-Lipschitz gradient | Lemma 2.8 | Nesterov (2004), Theorem 2.1.5 | $`f`$ convex and continuously differentiable on $`\mathbb R^n`$ | step 2 of the proof |
| Aleksandrov's theorem; measure-valued Hessian of convex functions | §2.5 remark 2 (not used in proofs); Definition 2.1, remark 3 (existence of reference points) | Evans and Gariepy (2015), §6.3–6.4 | $`f`$ convex on $`\mathbb R^n`$ | $`-\ell_i`$ is convex (LC) |
| Block coordinate descent converges for a differentiable convex function plus a block-separable convex function | Lemma F.1 (convergence of ICM) | Tseng (2001) | the function is the sum of a differentiable convex part and convex functions of disjoint blocks, with bounded level sets | $`-\log\pi`$ is a strongly convex quadratic plus the convex $`g_i(\beta_i)`$ (proof of Lemma F.1) |
| Reversibility and non-negative spectrum of the two-block marginal chain | Lemma A.10, Theorem 3.1(3)–(4) | Liu, Wong and Kong (1994) (context) | two-component Gibbs sampler | proved directly in Lemma A.10 ($`K=TT^*`$) |

**Results proved in the text rather than cited:** the quantile Lipschitz bound (Lemma A.3); second moments about the mode and the covariance bound (Lemma A.2); the Cramér–Rao lower bound (Lemma A.6(2)); the Bregman form of the KL divergence and its bound (Lemma A.4(i)); the Gaussian total-variation formula and convexity of total variation (Lemma A.9); the gradient certificate (Lemma 4.5); the mean–mode bounds (Propositions F.2 and A.11); and the ridge bounds (Propositions 5.1–5.2).

**Items still to verify against the original sources:**

1. Ollivier (2009): the proposition numbering in the journal version (only the arXiv v4 numbering was checked), and the journal volume and pages (only the DOI was checked).
2. Brascamp and Lieb (1976), Theorem 4.3: checked only through Saumard and Wellner's attribution; the dimension labelling in Saumard and Wellner's Theorem 3.8 should be compared with the original.
3. Simon (2011), Theorem 13.13: not checked.
4. Villani (2009), Theorem 4.1 and Corollary 5.22: checked only through statements quoted in other papers, not against the book (Appendix D.3).
5. Rockafellar (1970), Corollary 25.5.1; Nesterov (2004), Theorem 2.1.5; Evans and Gariepy (2015), §6.3–6.4 (Lemma 2.8, Lemma 2.9, §2.5): cited from standard knowledge of these books; numbering not checked against the editions.
6. Tseng (2001): cited for convergence of block coordinate descent; the exact theorem number and its hypotheses have not been checked against the paper.

## Appendix D. Statements of the cited results

The results the proofs rely on are restated below in full, with the original numbering, so that the proofs can be followed without the source papers. Each is restated in the source's own notation where that differs from ours, followed by how it is used. Each entry also records how closely the statement was checked.

### D.1 Saumard and Wellner (2014): strongly log-concave densities and their marginals

**Definition 2.9 ($`\mathrm{SLC}_2`$).** Let $`\mu\in\mathbb R^d`$ and let $`\Sigma`$ be a $`d\times d`$ positive definite matrix. A density $`p`$ on $`\mathbb R^d`$ belongs to $`\mathrm{SLC}_2(\mu,\Sigma,d)`$ if

```math
p(x)=g(x)\,\varphi_\Sigma(x-\mu)\qquad\text{for all }x\in\mathbb R^d,
```

for some log-concave function $`g`$, where $`\varphi_\Sigma`$ is the $`\mathcal N_d(0,\Sigma)`$ density. Equivalently, $`-\log p(x)-\tfrac12(x-\mu)^\top\Sigma^{-1}(x-\mu)`$ is convex. With $`\Sigma=\sigma^2I`$ this is the class $`\mathrm{SLC}_1(\sigma^2,d)`$ of their Definition 2.8.

**Theorem 3.8 (preservation of strong log-concavity under marginalization).** Let $`p\in\mathrm{SLC}_2(0,\Sigma,m+n)`$ be a density on $`\mathbb R^{m+n}`$, with $`x\in\mathbb R^m`$, $`y\in\mathbb R^n`$, and partition

```math
\Sigma=\begin{pmatrix}\Sigma_{11}&\Sigma_{12}\\\Sigma_{21}&\Sigma_{22}\end{pmatrix},\qquad\Sigma_{11}\in\mathbb R^{m\times m}.
```

Then the marginal $`q(x)=\int_{\mathbb R^n}p(x,y)\,dy`$ belongs to $`\mathrm{SLC}_2(0,\Sigma_{11},m)`$. No smoothness is assumed. Saumard and Wellner attribute the result to Brascamp and Lieb (1976), Theorem 4.3, p. 380, and to Simon (2011), Theorem 13.13.

*Use.* Lemma A.1, with $`\Sigma=K^{-1}`$, after a translation (the class is translation-covariant) and the linear change of variables in the proof.

*Checked:* against the arXiv text of the review (arXiv:1404.5886). The review's statement labels the marginal's dimension inconsistently; the version above, with $`\Sigma_{11}`$ the block of the retained coordinates, is the one its proof supports.

### D.2 Bobkov and Ledoux (2000): transportation inequality

**Setting.** $`(E,\|\cdot\|)`$ is a finite-dimensional normed space with a fixed Lebesgue measure $`dx`$. For $`p\ge1`$ and Borel probability measures $`\mu,\nu`$ on $`E`$,

```math
W_p(\mu,\nu)=\inf_\pi\Bigl(\iint_{E\times E}\|x-y\|^p\,d\pi(x,y)\Bigr)^{1/p},
```

the infimum over all probability measures $`\pi`$ on $`E\times E`$ with marginals $`\mu`$ and $`\nu`$. For $`\nu\ll\mu`$, the relative entropy is $`D(\nu\|\mu)=\int\frac{d\nu}{d\mu}\log\frac{d\nu}{d\mu}\,d\mu`$.

**Condition (3.6).** $`V`$ is convex on $`E`$ and, for some $`p\ge2`$ and $`c>0`$,

```math
tV(x)+sV(y)-V(tx+sy)\ \ge\ \frac cp\,\bigl(s+o(s)\bigr)\,\|x-y\|^p
```

for all $`t,s>0`$ with $`t+s=1`$ and all $`x,y\in E`$, where $`o(s)/s\to0`$ as $`s\to0`$.

**Proposition 4.2.** Let $`\mu`$ be the probability measure $`d\mu=e^{-V}dx`$ on $`E`$, with $`V`$ convex and satisfying (3.6). Then for every probability measure $`\nu`$ on $`E`$ that is absolutely continuous with respect to $`\mu`$ and has a finite moment of order $`p`$,

```math
W_p^{\,p}(\mu,\nu)\ \le\ \frac pc\,D(\nu\|\mu).
```

No $`C^2`$ assumption is made.

*Use.* Lemma A.4(ii), with $`E=\mathbb R^d`$, $`\|\cdot\|=\|\cdot\|_K`$, $`p=2`$ and $`c=1`$, which gives $`W_{2,K}^2(\mu,\nu)\le2D(\nu\|\mu)`$. Condition (3.6) is verified in that proof, with $`o(s)=-s^2`$.

*Checked:* against the authors' posted PDF of the published article.

### D.3 Villani (2009): optimal couplings

**Theorem 4.1 (existence of an optimal coupling).** Let $`(\mathcal X,\mu)`$ and $`(\mathcal Y,\nu)`$ be Polish probability spaces, and let $`c:\mathcal X\times\mathcal Y\to\mathbb R\cup\{+\infty\}`$ be a lower semicontinuous cost function such that $`c(x,y)\ge a(x)+b(y)`$ for some upper semicontinuous $`a\in L^1(\mu)`$ and $`b\in L^1(\nu)`$. Then there is a coupling $`\pi`$ of $`(\mu,\nu)`$ that minimizes $`\int c\,d\pi`$ among all couplings. In particular this holds when $`c`$ is lower semicontinuous and bounded below.

*Use.* Lemma A.4(iii), with $`c(x,y)=\|x-y\|^2_K\ge0`$, continuous on $`\mathbb R^q\times\mathbb R^q`$.

**Corollary 5.22 (measurable selection of optimal plans).** Let $`\mathcal X,\mathcal Y`$ be Polish spaces and $`c:\mathcal X\times\mathcal Y\to\mathbb R`$ a continuous cost function with $`\inf c>-\infty`$. Let $`\Omega`$ be a measurable space and $`\omega\mapsto(\mu_\omega,\nu_\omega)`$ a measurable map $`\Omega\to\mathcal P(\mathcal X)\times\mathcal P(\mathcal Y)`$, where $`\mathcal P(\cdot)`$ carries the Borel $`\sigma`$-algebra of weak convergence. Then there is a measurable map $`\omega\mapsto\pi_\omega`$ such that, for each $`\omega`$, $`\pi_\omega`$ is an optimal transference plan between $`\mu_\omega`$ and $`\nu_\omega`$.

*Use.* Lemma A.4(iii) and Theorem 3.1(1), with $`\Omega=\mathbb R^p\times\mathbb R^p\ni(\gamma,\tilde\gamma)`$ and $`(\mu_\omega,\nu_\omega)=(f_i(\cdot\mid\gamma),f_i(\cdot\mid\tilde\gamma))`$. This map is continuous, even in total variation, by dominated convergence.

*Checked:* only through statements quoted in several recent papers (for example arXiv:2311.05672, Propositions 2.4–2.5, and arXiv:2402.04159, Lemma 4.20), **not against the book itself**. The general lower bound $`c\ge a+b`$ in Theorem 4.1 is recalled from the book and should be checked. Only the special case "$`c`$ bounded below", which is the one quoted in those papers, is used here.

### D.4 Ollivier (2009): coarse Ricci curvature and the spectral gap

Numbering as in arXiv:math/0701886v4 (30 July 2007).

**Standing setting (Definitions 1–2).** $`(X,d)`$ is a Polish metric space with its Borel $`\sigma`$-algebra. A random walk $`m`$ on $`X`$ is a family $`(m_x)_{x\in X}`$ of probability measures on $`X`$ such that $`x\mapsto m_x`$ is measurable, and each $`m_x`$ has finite first moment: $`\int d(o,y)\,dm_x(y)<\infty`$ for some (hence every) $`o\in X`$. $`T_1`$ denotes the $`L^1`$ transportation distance,

```math
T_1(\mu,\nu)=\inf_\xi\iint d(x,y)\,d\xi(x,y),
```

over couplings $`\xi`$ of $`\mu`$ and $`\nu`$; this is $`W_1`$ in our notation. The averaging operator is $`Mf(x)=\int f\,dm_x`$.

**Definition 3 (coarse Ricci curvature).** For distinct $`x,y\in X`$,

```math
\kappa(x,y)=1-\frac{T_1(m_x,m_y)}{d(x,y)}.
```

The Ricci curvature of $`X`$ is at least $`\kappa`$ if $`\kappa(x,y)\ge\kappa`$ for all distinct $`x,y`$.

**Definition 18 (spread).** The spread of the walk at $`x`$ is

```math
\sigma(x)=\Bigl(\tfrac12\iint d(y,z)^2\,dm_x(y)\,dm_x(z)\Bigr)^{1/2}.
```

If $`\nu`$ is an invariant distribution, the average spread is $`\sigma=\|\sigma(\cdot)\|_{L^2(X,\nu)}`$.

**Proposition 29 (spectral radius).** Let $`(X,d,m)`$ be a metric space with random walk and invariant distribution $`\nu`$. Suppose that the Ricci curvature of $`X`$ is at least $`\kappa>0`$ and that $`\sigma<\infty`$. Suppose also that $`\nu`$ is reversible, or that $`X`$ is finite. Then the spectral radius of the averaging operator $`M`$ acting on $`L^2(X,\nu)/\{\mathrm{const}\}`$ is at most $`1-\kappa`$.

(Corollary 30 restates this as a lower bound $`\kappa`$ on the spectral gap of $`-\Delta=\mathrm{Id}-M`$, for an ergodic random walk with reversible $`\nu`$.)

*Use.* Lemma A.10, with $`X=\mathbb R^p`$, $`d(x,y)=\|x-y\|_{P_0}`$, $`m_x=K(x,\cdot)`$, $`\nu=\pi_\gamma`$ and $`\kappa=1-\rho`$. The hypotheses are checked in that proof.

*Checked:* against the arXiv v4 text. The journal version's numbering was not checked.

### D.5 Brascamp and Lieb (1976), Theorem 4.1, for reference only

**Brascamp–Lieb variance inequality** (as stated in Saumard and Wellner 2014, Proposition 10.1(a)). Let $`X`$ have density $`e^{-\phi}`$ on $`\mathbb R^d`$, with $`\phi\in C^2(\mathbb R^d)`$ strictly convex, and let $`G\in C^1(\mathbb R^d)\cap L^2`$. Then

```math
\mathrm{Var}\bigl(G(X)\bigr)\le E\bigl[\nabla G(X)^\top(\nabla^2\phi(X))^{-1}\nabla G(X)\bigr].
```

*Not used.* Lemma A.2(iii) proves the case $`G(x)=a^\top x`$ that the paper needs, with $`\nabla^2\phi\succeq K`$ replaced by $`K`$-strong convexity and no $`C^2`$ assumption.

### D.6 Tweedie's formula, for attribution only

If $`z\mid\mu\sim\mathcal N(\mu,\sigma^2)`$ and $`\mu`$ has prior $`g`$, with marginal density $`f`$ of $`z`$, then $`E[\mu\mid z]=z+\sigma^2\,\tfrac{d}{dz}\log f(z)`$ (Efron 2011, who attributes it to Robbins 1956).

*Use.* Lemma A.7 proves the multivariate analogue, $`\nabla\log Z_i=A_i^\top(E[\beta_i\mid\gamma]-H_i\gamma)`$, directly by differentiation under the integral. The formula is cited only for its name.

---

## References

- Bobkov, S. G. and Ledoux, M. (2000). From Brunn–Minkowski to Brascamp–Lieb and to logarithmic Sobolev inequalities. *Geometric and Functional Analysis* 10(5), 1028–1052. doi:10.1007/PL00001645.
- Brascamp, H. J. and Lieb, E. H. (1976). On extensions of the Brunn–Minkowski and Prékopa–Leindler theorems, including inequalities for log concave functions, and with an application to the diffusion equation. *Journal of Functional Analysis* 22(4), 366–389. doi:10.1016/0022-1236(76)90004-5.
- Efron, B. (2011). Tweedie's formula and selection bias. *Journal of the American Statistical Association* 106(496), 1602–1614. doi:10.1198/jasa.2011.tm11181.
- Evans, L. C. and Gariepy, R. F. (2015). *Measure Theory and Fine Properties of Functions*, revised edition. CRC Press, Boca Raton.
- Liu, J. S., Wong, W. H. and Kong, A. (1994). Covariance structure of the Gibbs sampler with applications to the comparisons of estimators and augmentation schemes. *Biometrika* 81(1), 27–40. doi:10.1093/biomet/81.1.27.
- Madras, N. and Sezer, D. (2010). Quantitative bounds for Markov chain convergence: Wasserstein and total variation distances. *Bernoulli* 16(3), 882–908. doi:10.3150/09-BEJ238.
- Nesterov, Y. (2004). *Introductory Lectures on Convex Optimization: A Basic Course*. Kluwer Academic Publishers, Boston.
- Nygren, K. and Nygren, L. M. (2006). Likelihood subgradient densities. *Journal of the American Statistical Association* 101(475), 1144–1156. doi:10.1198/016214506000000357.
- Nygren, K. (2020). On the total variation distance between multivariate normal densities with applications to two-block Gibbs samplers. Manuscript, version dated 20 July 2020.
- Ollivier, Y. (2009). Ricci curvature of Markov chains on metric spaces. *Journal of Functional Analysis*. doi:10.1016/j.jfa.2008.11.001. Cited by the numbering of arXiv:math/0701886v4 (30 July 2007).
- Robbins, H. (1956). An empirical Bayes approach to statistics. *Proceedings of the Third Berkeley Symposium on Mathematical Statistics and Probability*, Vol. 1. *(Cited only through Efron 2011; details to be checked.)*
- Roberts, G. O. and Rosenthal, J. S. (2002). One-shot coupling for certain stochastic recursive sequences. *Stochastic Processes and their Applications* 99(2), 195–208. doi:10.1016/S0304-4149(02)00096-0.
- Rosenthal, J. S. (1995). Minorization conditions and convergence rates for Markov chain Monte Carlo. *Journal of the American Statistical Association* 90, 558–566.
- Rockafellar, R. T. (1970). *Convex Analysis*. Princeton University Press, Princeton.
- Sampford, M. R. (1953). Some inequalities on Mill's ratio and related functions. *Annals of Mathematical Statistics* 24(1), 130–132. doi:10.1214/aoms/1177729093.
- Saumard, A. and Wellner, J. A. (2014). Log-concavity and strong log-concavity: a review. *Statistics Surveys* 8, 45–114. doi:10.1214/14-SS107.
- Simon, B. (2011). *Convexity: An Analytic Viewpoint*. Cambridge Tracts in Mathematics 187. Cambridge University Press.
- Tseng, P. (2001). Convergence of a block coordinate descent method for nondifferentiable minimization. *Journal of Optimization Theory and Applications* 109(3), 475–494.
- Vehtari, A., Simpson, D., Gelman, A., Yao, Y. and Gabry, J. (2024). Pareto smoothed importance sampling. *Journal of Machine Learning Research* 25(72), 1–58.
- Villani, C. (2009). *Optimal Transport: Old and New*. Grundlehren der mathematischen Wissenschaften 338. Springer, Berlin.

