# Explicit Convergence Bounds for Two-Block Gibbs Samplers in Hierarchical Models with Log-Concave Likelihoods: Legacy redundant material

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

## Legacy redundant material

*This section keeps discussion from earlier drafts, for reference while the paper is revised. It compares the present argument with earlier proof attempts and with the exact Gaussian analysis, and ends with the earlier abstract, introduction, and discussion of open problems. None of the results depends on it. The main caveat it records, that the comparison with the Gaussian model is of rates and not of distances, is also stated in the abstract.*

**What Theorem 3.1 compares.** Parts 1, 3 and 4 compare **rates**: $`\rho^{\rm G}`$ is the exact rate of a Gaussian model, so the true sampler's contraction and $`L^2`$ rate are bounded above by an exact Gaussian rate, and, under UB, also bounded below by the rate quantity $`\rho_{\rm lo}`$. Part 2 is a **bound** whose rate is a Gaussian rate. It is not a comparison with the Gaussian sampler's actual distance from stationarity. It decays like $`\rho^k`$ with a stationary-coupling constant, whereas the exact Gaussian analysis gives $`a^{2k}`$ decay from the center (Nygren 2020).

**Why no small set is needed.** The contraction holds for every pair of states, because the curvature floor $`C_{i,\min}+\Psi_i^{-1}`$ is uniform, and the exactly Gaussian final step plays the role a minorization plays in drift–minorization arguments. The set $`\mathcal C`$ is not a small set. It only bounds the expected distance from the start to a stationary draw.

**Why no symmetry or variance monotonicity is needed.** Exact Gaussian analyses track the **law** of $`\gamma^{(k)}`$: its mean converges geometrically, and its variance increases monotonically toward the stationary variance. TV is then computed from the mean offset and the variance deficit. For non-Gaussian likelihoods, the variance of $`\mathcal L(\gamma^{(k)})`$ need not be monotone. From a start in a region where the conditionals of the $`\beta_i`$ are flat and wide, it can overshoot the stationary variance and then decrease.

The proof of Theorem 3.1 (Appendix A.6) never uses the variance of $`\mathcal L(\gamma^{(k)})`$. It tracks the **distance between two coupled copies**, and that distance shrinks by at least the factor $`\rho_{\rm hi}`$ at every step, monotonically, wherever the chains are. The worst case over all states, including the tails where the conditionals are widest, is already built into $`\rho_{\rm hi}`$ through the curvature floor: $`\mathrm{Cov}(\beta_i\mid\gamma)\preceq(C_{i,\min}+\Psi_i^{-1})^{-1}`$ everywhere. A start far in the tails enters only through the term $`\|\gamma^{(0)}-c\|_{P_0}`$. The price is that the variance-deficit structure, which gives $`a^{2k}`$ decay from the center in the Gaussian case, is not exploited.


### Earlier abstract

We consider the two-block Gibbs sampler for hierarchical models with a Gaussian population layer and log-concave group likelihoods, as in hierarchical generalized linear models. We assume that each group's log-likelihood is concave, with curvature bounded below by a matrix $`C_{i,\min}`$, which may be zero. The sampler's convergence can then be compared with that of the Gaussian hierarchical model whose group likelihoods are Gaussian with precisions $`C_{i,\min}`$. We prove three results.

1. A coupling contracts at the exact rate $`\rho^{\rm G}(C_{\min})`$ of that Gaussian model.
2. The total-variation distance to stationarity is bounded explicitly at that rate, from any start, with a simplified form for starts between the posterior mode and mean.
3. The $`L^2`$ geometric rate is at most $`\rho^{\rm G}(C_{\min})`$.

None of these needs an upper bound on the curvature, or any differentiability of the likelihood, so they cover Poisson likelihoods and likelihoods with kinks. If, in addition, the curvature is bounded above by $`C_{i,\max}`$, the $`L^2`$ rate is also bounded below, by a rate quantity of the Gaussian model with precisions $`C_{i,\max}`$.

The rate is below one for any proper prior on the population parameter. For common GLMs the global curvature floor is zero, and the rate then degrades toward one as the prior weakens. A ridge modification, mixing each log-likelihood with its quadratic approximation at weight $`\omega`$, restores a floor that does not depend on the prior. We bound the total-variation distance between the true and modified posteriors (linear in $`\omega`$ to first order), which gives an end-to-end bound for the distance between the modified sampler's output and the true posterior.

The comparison is between **rates**, not between distances. The total-variation bound is weaker than the exact Gaussian analysis of Nygren (2020), and a comparison of actual distances with the Gaussian sampler remains open.

### Earlier introduction

Explicit convergence bounds for Gibbs samplers usually rest on drift and minorization conditions (Rosenthal 1995), whose constants are hard to make sharp. For Gaussian hierarchical models, the two-block sampler is a Gaussian autoregression in the population parameter, and its distance from stationarity can be computed exactly (Nygren 2020). This paper extends what can be said, explicitly and with constants, to log-concave group likelihoods.

The key structural facts are:

1. **Each group-effect conditional is an exponential tilt** of a strongly log-concave measure, with the tilt parameter linear in the population parameter $`\gamma`$.
2. **The $`\gamma`$-update is exactly Gaussian.**
3. **Strong log-concavity gives contraction.** Through quantile and transport couplings, it gives a contraction of the $`\gamma`$-chain at the rate of a Gaussian model.
4. **The Gaussian final step turns contraction into total variation.** This is a one-shot coupling argument (Roberts and Rosenthal 2002; Madras and Sezer 2010), and no small set or minorization is needed.

**How the $`k`$-step kernel is avoided.** Without conjugacy, the law of $`\gamma^{(k)}`$ has no closed form, so the exact approach of the Gaussian case (compute $`\mathcal L(\gamma^{(k)})`$, then its TV distance) is unavailable. The argument never computes it.

1. **Two copies, one inequality.** Run the chain from $`\gamma^{(0)}`$ alongside a copy started at stationarity. Because $`\pi_\gamma`$ is invariant, the copy stays at stationarity, so its law at every step is $`\pi_\gamma`$, even though $`\pi_\gamma`$ is not known in closed form.
2. **Only a one-step sensitivity bound is needed.** For block 1 the argument uses no formula for the conditional $`f_i(\cdot\mid\gamma)`$, only how much it can move when $`\gamma`$ moves. Because it is an exponential tilt, in $`\gamma`$, of a strongly log-concave base, its quantiles (Lemma A.3) or its $`W_2`$-optimal transport (Lemma A.4) move by at most the Gaussian factor $`(C_{i,\min}+\Psi_i^{-1})^{-1}`$ per unit tilt. Combined with the linear block-2 mean, this gives a contraction inequality, $`E\|\Delta\gamma'\|^2\le\rho^2\|\Delta\gamma\|^2`$, that holds **for every pair of states**.
3. **Inequalities compose; kernels do not.** A bound valid for every pair of states can be applied at each step regardless of where the chains are, so after $`k`$ steps the distance is at most $`\rho^k`$ times the initial one. The $`k`$-step kernel is never written down.
4. **The only exact formula used is the last Gaussian step.** Given the final $`\beta`$'s, both copies' $`\gamma^{(k)}`$ are normal with common covariance $`P_0^{-1}`$. That converts the coupling distance into total variation (Lemma A.9).
5. **The stationary law enters only through moments.** Strong log-concavity bounds the expected distance from the start to a stationary draw (Lemmas A.2 and A.8), without knowing $`\pi_\gamma`$.

The price of not computing the kernel is precision: the result is a bound at the Gaussian rate, not the exact distance. In particular it loses the $`a^{2k}`$ decay from the center that the exact Gaussian calculation gives.

Section 2 sets up the model, its ridge modification and the sampler, defines the distances, couplings and rates used throughout, and states the assumptions. Section 3 states and proves the main theorem, and §4 gives its corollaries, including starting values and run lengths. Section 5 treats the ridge modification and its distance from the true posterior. Section 6 specializes to the logit and Poisson families, §7 gives a worked example, and §8 discusses limitations and open problems. The supporting lemmas are in Appendix A. Appendix B shows which assumptions and lemmas each result uses, and Appendices C and D give the sources and full statements of the external results.

### Earlier discussion and open problems

**(1) Comparison of distances.** The natural strengthening of Theorem 3.1 is

```math
\|\mathcal L(\gamma^{(k)})-\pi_\gamma\|_{TV}\le\|\mathcal L^{\rm G}(\gamma^{(k)})-\pi^{\rm G}_\gamma\|_{TV}
```

for the Gaussian model with precisions $`C_{\min}`$ and a matched start. It would let the exact Gaussian formulas of Nygren (2020) be used directly for log-concave likelihoods. It is not established.

**(2) $`a^{2k}`$ decay from the center.** The coupling bound loses the variance-deficit structure that gives $`a^{2k}`$ decay in the Gaussian case.

**(3) Local floors.** For GLMs the curvature is positive wherever the posterior mass is but tends to $`0`$ in the tails. A theorem using a floor over a region of high posterior probability, with explicit control of excursions, would avoid both the prior-only rate and the ridge bias. Piecewise-quadratic approximations of the likelihood (a companion line of work) are one device for this.

**(4) Directional rates** for $`p\ge2`$ without commuting rate matrices.

**(5) Random variance components** $`\Psi_i`$ and $`\Lambda`$.

**(6) Tighter bias bounds** for the ridge, without true-posterior moments of $`S`$. Such a bound would let Procedure 5.4 choose $`\omega`$ before sampling, without a calibration run.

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

