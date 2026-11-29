# Explicit Convergence Bounds for Two-Block Gibbs Samplers in Hierarchical Models with Log-Concave Likelihoods: Appendix B (assumptions behind each result; lineage charts)

*Part of a paper split across several files; Sections 1–8 are in [`Gibbs_Convergence_LogConcave_Hierarchical_v2_Main.md`](Gibbs_Convergence_LogConcave_Hierarchical_v2_Main.md). References without an appendix letter point to that file.*

- [`Gibbs_Convergence_LogConcave_Hierarchical_v2_Main.md`](Gibbs_Convergence_LogConcave_Hierarchical_v2_Main.md): Sections 1–8
- [`Gibbs_Convergence_LogConcave_Hierarchical_v2_AppA1_Lemmas.md`](Gibbs_Convergence_LogConcave_Hierarchical_v2_AppA1_Lemmas.md): Appendix A, part 1: §A.1–A.5 (supporting lemmas; proofs of Lemmas 2.8, 2.9 and 2.11)
- [`Gibbs_Convergence_LogConcave_Hierarchical_v2_AppA2_Proofs.md`](Gibbs_Convergence_LogConcave_Hierarchical_v2_AppA2_Proofs.md): Appendix A, part 2: §A.6–A.8 (proofs of Theorem 3.1 and of the results of Section 4)
- [`Gibbs_Convergence_LogConcave_Hierarchical_v2_AppB_Lineage.md`](Gibbs_Convergence_LogConcave_Hierarchical_v2_AppB_Lineage.md): Appendix B (assumptions behind each result; lineage charts)
- [`Gibbs_Convergence_LogConcave_Hierarchical_v2_AppCD_Sources.md`](Gibbs_Convergence_LogConcave_Hierarchical_v2_AppCD_Sources.md): Appendices C and D (sources and statements of cited results)
- [`Gibbs_Convergence_LogConcave_Hierarchical_v2_Legacy.md`](Gibbs_Convergence_LogConcave_Hierarchical_v2_Legacy.md): Legacy redundant material

---

## Appendix B. Which results use which assumptions

### B.1 Assumptions behind each result

| result | LC | LB | UB | Condition R | other conditions |
|---|---|---|---|---|---|
| Lemma 2.8 (smoothness from UB) | ✓ | — | ✓ | — | — |
| Lemma 2.11 (when Condition R holds) | ✓ | ✓ | — | characterizes it | — |
| Lemma 2.9 (ridge floor) | ✓ | gives LB for $`\ell^\omega`$ | carried over if assumed | — | $`\ell_i`$ twice differentiable at $`m_i`$ |
| Lemma A.5 (tilt representation) | ✓ | for the strong convexity | for the Hessian upper bound | — | — |
| Lemma A.6, upper bound on $`\mathrm{Cov}(\beta_i\mid\gamma)`$ | ✓ | ✓ | — | — | — |
| Lemma A.6, lower bound (Cramér–Rao) | ✓ | ✓ | ✓ | — | — |
| Lemma A.7: identities, curvature floor of $`\pi_\gamma`$ | ✓ | ✓ | — | — | — |
| Lemma A.7: lower bound $`R(\gamma)\succeq R_{\rm lo}`$ | ✓ | ✓ | ✓ | — | — |
| Lemma A.8 (admissible segment) | ✓ | ✓ | — | ✓ | — |
| **Theorem 3.1(1)–(3)**: contraction, total variation, $`\rho_\star\le\rho_{\rm hi}`$ | ✓ | ✓ | — | (2), (3) | — |
| **Theorem 3.1(4)**: $`\rho_\star\ge\rho_{\rm lo}`$ | ✓ | ✓ | ✓ | — | — |
| Corollaries 4.1–4.6, Lemma 4.5, Proposition 4.8, Proposition 4.12, Proposition A.11 | ✓ | ✓ | — | ✓ (except 4.2–4.4) | — |
| Lemma 4.7 (joint mode; ICM converges) | ✓ | ✓ | — | — | PP, or strong LB with FD |
| Proposition 4.9(a) at the ICM point | ✓ | ✓ | ✓ | — | — |
| Sharpening of Proposition 4.8 under UB (Appendix A.8) | ✓ | ✓ | ✓ | ✓ | — |
| Proposition 4.9(b) at the ICM point | ✓ | ✓ | — | — | TD |
| Corollary 4.10 | ✓ | ✓ | — | ✓ | TD only for the choice from 4.9(b) |
| Corollary 4.11 | ✓ | ✓ | ✓ | ✓ | TD only for the choice from 4.9(b) |
| Procedure 4.13 | ✓ | ✓ | only in the branch using 4.9(a) | ✓ | TD only in the branch using 4.9(b) |
| Propositions 5.1–5.2, Theorem 5.3 | ✓ | — (supplied by the ridge) | — | for Theorem 5.3, for the modified model | moment conditions in each statement |

Lemmas A.1–A.4, A.9 and A.10 and Proposition 4.9 as stated are general facts about densities and Markov kernels. Their hypotheses, including the derivative conditions of Proposition 4.9, are in their statements, and they use none of the assumptions of §2.5 directly. No result needs smoothness of $`\ell_i`$ beyond what LC, LB and UB give, except Proposition 4.9(b) through Assumption TD.

### B.2 Lineage of Theorem 3.1

The diagrams below show which assumptions, external theorems and lemmas each part of Theorem 3.1 rests on. An arrow from A to B means that the proof of B uses A. Coral nodes are assumptions, gray nodes are external theorems (stated in Appendix D), unshaded nodes are lemmas proved here, and purple nodes are parts of the theorem. Lemma A.7 is split into its three parts, because they need different assumptions. Steps carried out inside a proof, such as the weighted Cauchy–Schwarz inequality in part 1, are not shown.

**Part 1 (contraction).** Lemma A.5 is the only place where LC and LB enter. The two couplings are the rank-one quantile coupling and the general $`W_2`$-optimal coupling.

```mermaid
flowchart TD
  LC["Assumption LC<br/>log-concave likelihood"]:::asm
  LB["Assumption LB<br/>lower curvature bound"]:::asm
  SW["Saumard–Wellner (2014)<br/>Theorem 3.8"]:::ext
  BL["Bobkov–Ledoux (2000)<br/>Proposition 4.2"]:::ext
  VI["Villani (2009)<br/>Theorem 4.1, Corollary 5.22"]:::ext
  L31["Lemma A.5<br/>tilt representation"]
  L35["Lemma A.1<br/>one-dimensional projections"]
  L37["Lemma A.2<br/>moments; Cov ⪯ K⁻¹"]
  L34["Lemma A.3<br/>quantile Lipschitz bound"]
  L36["Lemma A.4<br/>tilts in W₂"]
  T1["Theorem 3.1(1)<br/>contraction at rate ρ_hi"]:::thm
  LC --> L31
  LB --> L31
  SW --> L35
  L35 --> L37
  L37 --> L36
  BL --> L36
  VI --> L36
  L31 --> T1
  L34 -->|rank-one coupling| T1
  L35 -->|rank-one coupling| T1
  L36 -->|general coupling| T1
  classDef asm fill:#FAECE7,stroke:#993C1D,color:#712B13
  classDef ext fill:#F1EFE8,stroke:#5F5E5A,color:#444441
  classDef thm fill:#EEEDFE,stroke:#534AB7,color:#3C3489
```

**Part 2 (total variation).** Part 1 plus Gaussian smoothing. The dashed arrow marks Lemma A.8: the bound holds for every $`c\in\mathcal C`$ without it, and the lemma only shows that the posterior mode, the mean and the segment between them lie in $`\mathcal C`$.

```mermaid
flowchart TD
  CR["Condition R<br/>ρ_hi < 1"]:::asm
  LC["Assumption LC<br/>log-concave likelihood"]:::asm
  LB["Assumption LB<br/>lower curvature bound"]:::asm
  L31["Lemma A.5<br/>tilt representation"]
  L37["Lemma A.2<br/>moments; Cov ⪯ K⁻¹<br/>(via Lemma A.1)"]
  L32a["Lemma A.6(1)<br/>Cov upper bound"]
  L33a["Lemma A.7(1)<br/>Tweedie identities"]
  L33b["Lemma A.7(2)<br/>curvature floor of π_γ"]
  L38["Lemma A.8<br/>mode–mean segment in 𝒞"]
  D22["Definition 2.12<br/>admissible set 𝒞"]
  L39["Lemma A.9<br/>Gaussian smoothing; convexity of TV"]
  T1["Theorem 3.1(1)<br/>contraction (diagram above)"]:::thm
  T2["Theorem 3.1(2)<br/>total-variation bound"]:::thm
  LC --> L31
  LB --> L31
  LC --> L33a
  L31 --> L32a
  L37 --> L32a
  L33a --> L33b
  L32a --> L33b
  L33b --> L38
  L37 --> L38
  T1 --> T2
  L39 --> T2
  D22 --> T2
  L38 -.->|mode and mean lie in 𝒞| T2
  CR --> T2
  classDef asm fill:#FAECE7,stroke:#993C1D,color:#712B13
  classDef thm fill:#EEEDFE,stroke:#534AB7,color:#3C3489
```

**Part 3 (upper bound on the $`L^2`$ rate).** Part 1 plus Ollivier's theorem. The curvature floor of $`\pi_\gamma`$ enters only through the finite-spread check in Lemma A.10.

```mermaid
flowchart TD
  CR["Condition R<br/>ρ_hi < 1"]:::asm
  LC["Assumption LC<br/>log-concave likelihood"]:::asm
  LB["Assumption LB<br/>lower curvature bound"]:::asm
  OL["Ollivier (2009)<br/>Proposition 29"]:::ext
  L31["Lemma A.5<br/>tilt representation"]
  L37["Lemma A.2<br/>moments; Cov ⪯ K⁻¹<br/>(via Lemma A.1)"]
  L32a["Lemma A.6(1)<br/>Cov upper bound"]
  L33a["Lemma A.7(1)<br/>Tweedie identities"]
  L33b["Lemma A.7(2)<br/>curvature floor of π_γ"]
  L310["Lemma A.10<br/>W₁ contraction gives L² rate"]
  T1["Theorem 3.1(1)<br/>contraction (diagram above)"]:::thm
  T3["Theorem 3.1(3)<br/>ρ⋆ ≤ ρ_hi"]:::thm
  LC --> L31
  LB --> L31
  LC --> L33a
  L31 --> L32a
  L37 --> L32a
  L33a --> L33b
  L32a --> L33b
  OL --> L310
  L33b -->|finite spread| L310
  T1 -->|W₁ ≤ W₂| T3
  L310 --> T3
  CR --> L310
  classDef asm fill:#FAECE7,stroke:#993C1D,color:#712B13
  classDef ext fill:#F1EFE8,stroke:#5F5E5A,color:#444441
  classDef thm fill:#EEEDFE,stroke:#534AB7,color:#3C3489
```

**Part 4 (lower bound on the $`L^2`$ rate).** This part does not use part 1. Assumption UB enters only through the Cramér–Rao bound, Lemma A.6(2), directly and through the smoothness it implies (Lemma 2.8).

```mermaid
flowchart TD
  LC["Assumption LC<br/>log-concave likelihood"]:::asm
  LB["Assumption LB<br/>lower curvature bound"]:::asm
  UB["Assumption UB<br/>upper curvature bound"]:::asm
  L23["Lemma 2.8<br/>smoothness from UB"]
  L31["Lemma A.5<br/>tilt representation"]
  L37["Lemma A.2(i)<br/>integration by parts<br/>(via Lemma A.1)"]
  L32b["Lemma A.6(2)<br/>Cramér–Rao lower bound"]
  L33a["Lemma A.7(1)<br/>Tweedie identities; linear drift"]
  L33c["Lemma A.7(3)<br/>R(γ) ⪰ R_lo"]
  T4["Theorem 3.1(4)<br/>ρ⋆ ≥ ρ_lo"]:::thm
  LC --> L31
  LB --> L31
  LC --> L33a
  UB --> L23
  LC --> L23
  L23 --> L32b
  UB --> L32b
  L31 --> L32b
  L37 --> L32b
  L32b --> L33c
  L33a --> L33c
  L33a -->|drift of linear functions| T4
  L33c --> T4
  classDef asm fill:#FAECE7,stroke:#993C1D,color:#712B13
  classDef thm fill:#EEEDFE,stroke:#534AB7,color:#3C3489
```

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

