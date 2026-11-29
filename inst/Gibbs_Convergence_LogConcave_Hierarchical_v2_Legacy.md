# Explicit Convergence Bounds for Two-Block Gibbs Samplers in Hierarchical Models with Log-Concave Likelihoods: Legacy redundant material

*Part of a paper split across several files; Sections 1–8 are in [`Gibbs_Convergence_LogConcave_Hierarchical_v2_Main.md`](Gibbs_Convergence_LogConcave_Hierarchical_v2_Main.md). References without an appendix letter point to that file.*

- [`Gibbs_Convergence_LogConcave_Hierarchical_v2_Main.md`](Gibbs_Convergence_LogConcave_Hierarchical_v2_Main.md): Sections 1–8
- [`Gibbs_Convergence_LogConcave_Hierarchical_v2_AppA1_Lemmas.md`](Gibbs_Convergence_LogConcave_Hierarchical_v2_AppA1_Lemmas.md): Appendix A, part 1: §A.1–A.5 (supporting lemmas; proofs of Lemmas 2.8, 2.9 and 2.11)
- [`Gibbs_Convergence_LogConcave_Hierarchical_v2_AppA2_Proofs.md`](Gibbs_Convergence_LogConcave_Hierarchical_v2_AppA2_Proofs.md): Appendix A, part 2: §A.6–A.8 (proofs of Theorem 3.1 and of the results of Section 4)
- [`Gibbs_Convergence_LogConcave_Hierarchical_v2_AppB_Lineage.md`](Gibbs_Convergence_LogConcave_Hierarchical_v2_AppB_Lineage.md): Appendix B (assumptions behind each result; lineage charts)
- [`Gibbs_Convergence_LogConcave_Hierarchical_v2_AppCD_Sources.md`](Gibbs_Convergence_LogConcave_Hierarchical_v2_AppCD_Sources.md): Appendices C and D (sources and statements of cited results)
- [`Gibbs_Convergence_LogConcave_Hierarchical_v2_Legacy.md`](Gibbs_Convergence_LogConcave_Hierarchical_v2_Legacy.md): Legacy redundant material

---

## Legacy redundant material

*This section keeps discussion from earlier drafts, for reference while the paper is revised. It compares the present argument with earlier proof attempts and with the exact Gaussian analysis, and none of the results depends on it. The main caveat it records, that the comparison with the Gaussian model is of rates and not of distances, is also stated in the abstract.*

**What Theorem 3.1 compares.** Parts 1, 3 and 4 compare **rates**: $`\rho^{\rm G}`$ is the exact rate of a Gaussian model, so the true sampler's contraction and $`L^2`$ rate are bounded above by an exact Gaussian rate, and, under UB, also bounded below by the rate quantity $`\rho_{\rm lo}`$. Part 2 is a **bound** whose rate is a Gaussian rate. It is not a comparison with the Gaussian sampler's actual distance from stationarity. It decays like $`\rho^k`$ with a stationary-coupling constant, whereas the exact Gaussian analysis gives $`a^{2k}`$ decay from the center (Nygren 2020).

**Why no small set is needed.** The contraction holds for every pair of states, because the curvature floor $`C_{i,\min}+\Psi_i^{-1}`$ is uniform, and the exactly Gaussian final step plays the role a minorization plays in drift–minorization arguments. The set $`\mathcal C`$ is not a small set. It only bounds the expected distance from the start to a stationary draw.

**Why no symmetry or variance monotonicity is needed.** Exact Gaussian analyses track the **law** of $`\gamma^{(k)}`$: its mean converges geometrically, and its variance increases monotonically toward the stationary variance. TV is then computed from the mean offset and the variance deficit. For non-Gaussian likelihoods, the variance of $`\mathcal L(\gamma^{(k)})`$ need not be monotone. From a start in a region where the conditionals of the $`\beta_i`$ are flat and wide, it can overshoot the stationary variance and then decrease.

The proof of Theorem 3.1 (Appendix A.6) never uses the variance of $`\mathcal L(\gamma^{(k)})`$. It tracks the **distance between two coupled copies**, and that distance shrinks by at least the factor $`\rho_{\rm hi}`$ at every step, monotonically, wherever the chains are. The worst case over all states, including the tails where the conditionals are widest, is already built into $`\rho_{\rm hi}`$ through the curvature floor: $`\mathrm{Cov}(\beta_i\mid\gamma)\preceq(C_{i,\min}+\Psi_i^{-1})^{-1}`$ everywhere. A start far in the tails enters only through the term $`\|\gamma^{(0)}-c\|_{P_0}`$. The price is that the variance-deficit structure, which gives $`a^{2k}`$ decay from the center in the Gaussian case, is not exploited.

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
- Saumard, A. and Wellner, J. A. (2014). Log-concavity and strong log-concavity: a review. *Statistics Surveys* 8, 45–114. doi:10.1214/14-SS107.
- Simon, B. (2011). *Convexity: An Analytic Viewpoint*. Cambridge Tracts in Mathematics 187. Cambridge University Press.
- Tseng, P. (2001). Convergence of a block coordinate descent method for nondifferentiable minimization. *Journal of Optimization Theory and Applications* 109(3), 475–494.
- Villani, C. (2009). *Optimal Transport: Old and New*. Grundlehren der mathematischen Wissenschaften 338. Springer, Berlin.

