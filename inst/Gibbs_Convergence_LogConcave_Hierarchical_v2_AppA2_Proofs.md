# Explicit Convergence Bounds for Two-Block Gibbs Samplers in Hierarchical Models with Log-Concave Likelihoods: Appendix A, part 2: §A.6–A.8 (proofs of Theorem 3.1 and of the results of Section 4 and Appendix F)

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

## Appendix A (continued). Supporting lemmas and proofs

### A.6 Proof of Theorem 3.1

*Proof of Theorem 3.1(1).* Write $`\Delta\gamma=\gamma-\tilde\gamma`$.

**Coupling for rank-one $`A_i=a_iv_i^\top`$.** The tilt is along $`a_i`$, with parameter $`s_i=v_i^\top\gamma`$ (Lemma A.5). Draw $`w_i=a_i^\top\beta_i`$ by inversion with a common uniform, and $`\beta_i`$ given $`w_i`$ with common randomness. By Lemmas A.3 and A.1, $`w_i-\tilde w_i=D_iv_i^\top\Delta\gamma`$ with $`0\le D_i\le a_i^\top(K_i^{\rm lo})^{-1}a_i`$.

**Coupling for other $`A_i`$.** Use a $`W_{2,K_i^{\rm lo}}`$-optimal coupling of $`f_i(\cdot\mid\gamma)`$ and $`f_i(\cdot\mid\tilde\gamma)`$, chosen measurably in $`(\gamma,\tilde\gamma)`$ by Lemma A.4(iii), so that the coupled chain is a Markov chain on pairs. By Lemma A.4(ii), $`E\|\Delta\beta_i\|^2_{K_i^{\rm lo}}\le\|A_i\Delta\gamma\|^2_{(K_i^{\rm lo})^{-1}}`$. The rank-one coupling is an explicit measurable map of a common uniform, and satisfies the same inequality pathwise, by Lemma A.3.

**Block 2** uses common normal noise, so

```math
P_0^{1/2}(\gamma'-\tilde\gamma')=\sum_iP_0^{-1/2}A_i^\top\Delta\beta_i=Bv,
```

with $`v=\bigl((K_i^{\rm lo})^{1/2}\Delta\beta_i\bigr)_i`$ and $`B=\bigl[P_0^{-1/2}A_i^\top(K_i^{\rm lo})^{-1/2}\bigr]_i`$.

Since $`BB^\top=\tilde A(C_{\min})`$, pathwise $`\|Bv\|^2\le\rho_{\rm hi}\|v\|^2`$. Taking expectations,

```math
E\|\gamma'-\tilde\gamma'\|^2_{P_0}\le\rho_{\rm hi}\sum_i\|A_i\Delta\gamma\|^2_{(K_i^{\rm lo})^{-1}}=\rho_{\rm hi}\,\Delta\gamma^\top R_{\rm hi}\Delta\gamma\le\rho_{\rm hi}^2\|\Delta\gamma\|^2_{P_0}.
```

In the all-rank-one case, $`P_0^{1/2}(\gamma'-\tilde\gamma')=P_0^{-1/2}\bigl[\sum_iv_iD_iv_i^\top\bigr]P_0^{-1/2}\,P_0^{1/2}\Delta\gamma`$, with a symmetric matrix between $`0`$ and $`\tilde A(C_{\min})`$. This gives the pathwise statement. $`\square`$

*Proof of Theorem 3.1(2).* Couple the chain with a stationary copy $`\tilde\gamma^{(0)}\sim\pi_\gamma`$, using the coupling of part 1 at each step and common noise in the final $`\gamma`$-update. Let $`\mathcal F`$ be all randomness except the final normal draw.

**(1)** By convexity of TV and Lemma A.9,

```math
\|\mathcal L(\gamma^{(k)})-\pi_\gamma\|_{TV}\le E\,\|\gamma^{(k)}-\tilde\gamma^{(k)}\|_{P_0}/\sqrt{2\pi}.
```

(With common final noise, the difference of the conditional means equals $`\gamma^{(k)}-\tilde\gamma^{(k)}`$.)

**(2)** Iterating part 1, $`E\|\gamma^{(k)}-\tilde\gamma^{(k)}\|_{P_0}\le\rho_{\rm hi}^k\bigl(E\|\gamma^{(0)}-\tilde\gamma^{(0)}\|^2_{P_0}\bigr)^{1/2}`$.

**(3)** By Minkowski's inequality and $`c\in\mathcal C`$, $`\bigl(E\|\gamma^{(0)}-\tilde\gamma^{(0)}\|^2_{P_0}\bigr)^{1/2}\le\|\gamma^{(0)}-c\|_{P_0}+\sqrt{p/(1-\rho_{\rm hi})}`$.

The bounded form uses Jensen's inequality for the concave map $`x\mapsto2\Phi(x/2)-1`$. The joint statement holds because $`\beta^{(k+1)}`$ is drawn from the same conditional in both chains. $`\square`$

*Proof of Theorem 3.1(3).* $`W_1\le W_2`$, part 1, and Lemma A.10. $`\square`$

*Proof of Theorem 3.1(4).* For $`f`$ linear, the autocorrelation lower-bounds $`\rho_\star`$. Summing over the coordinates of $`x=P_0^{1/2}\gamma`$, with $`\tilde d`$ the drift in these coordinates, Lemma A.7(1) and (3) give

```math
\tfrac12E\bigl[(X-X')^\top(\tilde d(X)-\tilde d(X'))\bigr]\ge\rho_{\rm lo}\mathrm{tr}\mathrm{Cov}X .\qquad\square
```

### A.7 Proofs for Section 4 and Appendix F

*Proof of Corollary 4.1.* Part 1: minimize the bound of Theorem 3.1(2) over $`c\in\mathcal C`$. Part 2: take $`c=\gamma^{(0)}`$, so the first term of $`D`$ vanishes. Part 3: solve the bounded form for $`k`$. Lemma A.8 is what shows that the posterior mode, the posterior mean and the segment between them lie in $`\mathcal C`$; the inequalities themselves do not use it. $`\square`$

*Proof of Corollary 4.2.* For each $`i`$, $`(C_{i,\min}+\Psi_i^{-1})^{-1}\preceq\Psi_i`$, so $`\tilde A(C_{\min})\preceq\tilde A(0)`$ and $`\rho_{\rm hi}\le\rho^{\rm G}(0)`$. Since $`\sum_iA_i^\top\Psi_iA_i=\sum_iH_i^\top\Psi_i^{-1}H_i=P_0-\Lambda`$, $`\tilde A(0)=I-P_0^{-1/2}\Lambda P_0^{-1/2}`$, whose largest eigenvalue is $`1-\lambda_{\min}(P_0^{-1/2}\Lambda P_0^{-1/2})`$. $`\square`$

*Proof of Corollary 4.3.* If $`0`$ is the only floor, Assumption LB holds only with $`C_{i,\min}=0`$, and then $`\rho_{\rm hi}=\rho^{\rm G}(0)=1-\lambda_{\min}(P_0^{-1/2}\Lambda P_0^{-1/2})`$ by Corollary 4.2, which tends to $`1`$ as $`\Lambda\to0`$. For the scalar criterion: a floor $`c\ge0`$ must satisfy $`c\le-\ell_i''(\beta_i)`$ for every $`\beta_i`$, since a twice-differentiable function is concave exactly when its second derivative is non-positive; so $`c\le\inf_{\beta_i}(-\ell_i''(\beta_i))=0`$. For vector $`\beta_i`$, $`\inf_{\beta_i}\lambda_{\min}(-\nabla^2\ell_i(\beta_i))=0`$ only forces every floor to be singular, not zero, which is why the corollary is stated in terms of floors. $`\square`$

*Proof of Corollary 4.4.* Fix $`i`$ and write $`M_i=\Psi_i^{1/2}C_{i,\min}\Psi_i^{1/2}\succeq\kappa I`$. Then

```math
\bigl(C_{i,\min}+\Psi_i^{-1}\bigr)^{-1}=\Psi_i^{1/2}(I+M_i)^{-1}\Psi_i^{1/2}\preceq\frac1{1+\kappa}\,\Psi_i .
```

Since $`A_i^\top\Psi_iA_i=H_i^\top\Psi_i^{-1}H_i`$, summing over $`i`$ gives

```math
\sum_iA_i^\top\bigl(C_{i,\min}+\Psi_i^{-1}\bigr)^{-1}A_i\preceq\frac1{1+\kappa}\sum_iH_i^\top\Psi_i^{-1}H_i=\frac1{1+\kappa}\,(P_0-\Lambda).
```

Conjugating by $`P_0^{-1/2}`$, $`\tilde A(C_{\min})\preceq(1+\kappa)^{-1}\bigl(I-P_0^{-1/2}\Lambda P_0^{-1/2}\bigr)`$. Taking the largest eigenvalue, and using the expression for $`\rho^{\rm G}(0)`$ in the proof of Corollary 4.2, gives $`\rho_{\rm hi}\le\rho^{\rm G}(0)/(1+\kappa)`$, and $`\rho^{\rm G}(0)\le1`$ because $`\Lambda\succeq0`$. None of the steps uses $`\Lambda\succ0`$; only $`P_0\succ0`$ is needed for $`\tilde A`$ to be defined. In the scalar case, $`\tilde A(C_{\min})`$ is a weighted average of the numbers $`(1+c_{i,\min}\Psi_i)^{-1}`$ times $`1-\Lambda/P_0`$, which gives the scalar form. $`\square`$

*Proof of Lemma 4.5.* Let $`U=-\log\pi_\gamma`$. Lemma A.2(i) gives $`E[\nabla U(X)^\top(X-c)]=p`$ for **every** $`c`$, not only the mode. Strong convexity gives $`(\nabla U(x)-\nabla U(c))^\top(x-c)\ge\|x-c\|^2_K`$. Hence

```math
E\|X-c\|^2_K\le p-\nabla U(c)^\top(\bar\gamma-c)\le p+G(c)\,\|\bar\gamma-c\|_K\le p+G(c)\,\bigl(E\|X-c\|^2_K\bigr)^{1/2},
```

using Jensen in the last step. Solve the quadratic inequality for $`(E\|X-c\|^2_K)^{1/2}`$. $`\square`$

*Proof of Corollary 4.6.* The proof of Theorem 3.1(2), with $`\bigl(E\|\gamma^{(0)}-\tilde\gamma^{(0)}\|^2_{P_0}\bigr)^{1/2}\le D`$ by Lemma 4.5. $`\square`$

*Proof of Lemma F.1.* Up to a constant, $`-\log\pi(\gamma,\beta)=\tfrac12Q(\gamma,\beta)+\sum_ig_i(\beta_i)+\text{(linear terms)}`$, with

```math
Q(\gamma,\beta)=\gamma^\top\Lambda\gamma+\sum_i(\beta_i-H_i\gamma)^\top\Psi_i^{-1}(\beta_i-H_i\gamma)+\sum_i\beta_i^\top C_{i,\min}\beta_i,\qquad g_i(\beta_i)=-\ell_i(\beta_i)-\tfrac12\beta_i^\top C_{i,\min}\beta_i .
```

Each $`g_i`$ is convex because $`C_{i,\min}`$ is a curvature floor (LB). $`Q`$ is positive definite. If $`\Lambda\succ0`$, $`Q=0`$ forces $`\gamma=0`$ and then every $`\beta_i=0`$. If every $`C_{i,\min}\succ0`$, $`Q=0`$ forces every $`\beta_i=0`$, and then $`\gamma^\top P_0\gamma=0`$, so $`\gamma=0`$. So $`-\log\pi`$ is strongly convex, hence coercive with a unique minimizer. Write $`-\log\pi=q+\sum_ig_i`$ with $`q`$ the differentiable quadratic part. By the sum rule for subdifferentials of a finite convex function and a differentiable convex function, $`0\in\partial(-\log\pi)`$ exactly when $`\nabla_\gamma q=0`$ and $`0\in\nabla_{\beta_i}q+\partial g_i(\beta_i)`$ for each $`i`$. These are the displayed $`\gamma`$-equation, and the statement that $`\hat\beta_i`$ maximizes the strictly concave $`f_i(\cdot\mid\hat\gamma)`$. For ICM: $`-\log\pi`$ is a differentiable strongly convex function plus a block-separable convex function, and for such functions block coordinate descent converges to the minimizer (Tseng 2001). $`\square`$

*Proof of Proposition F.2.*
1. *Gradient at the joint mode.* Joint stationarity in $`\gamma`$ gives $`-\Lambda(\hat\gamma-\mu_\gamma)+\sum_iA_i^\top(\hat\beta_i-H_i\hat\gamma)=0`$, where $`\hat\beta_i`$ is the mode of $`f_i(\cdot\mid\hat\gamma)`$. Subtracting this from the gradient formula above, $`\nabla\log\pi_\gamma(\hat\gamma)=\sum_iA_i^\top\delta_i`$, with $`\delta_i=E[\beta_i\mid\hat\gamma]-\hat\beta_i`$, the mean minus the mode of group $`i`$'s conditional.
2. *Each mean–mode offset.* $`f_i(\cdot\mid\hat\gamma)`$ is $`K_i^{\rm lo}`$-strongly log-concave (Lemma A.5). Lemma A.2 in dimension $`q_i`$ and Jensen give $`\|\delta_i\|_{K_i^{\rm lo}}\le\sqrt{q_i}`$.
3. *Sum over groups.* $`P_0^{-1/2}\nabla\log\pi_\gamma(\hat\gamma)=Bv`$, with $`v_i=(K_i^{\rm lo})^{1/2}\delta_i`$ and $`BB^\top=\tilde A(C_{\min})`$. So $`\|Bv\|^2\le\rho_{\rm hi}\sum_i\|\delta_i\|^2_{K_i^{\rm lo}}`$. $`\square`$

*Proof of Proposition F.3.* Both parts start from $`E\nabla U(X)=0`$. This is the one-dimensional integration by parts in the proof of Lemma A.2(i), with the factor $`(t-c_j)`$ replaced by $`1`$, and it needs only that $`U`$ is finite and convex. Both parts also use $`\nabla U(m)=0`$ and $`E\|h\|^2_{K_{\rm lo}}\le q`$, with $`h=X-m`$, from Lemma A.2(ii).

- (a) $`\nabla U(X)=M(X)h`$ with $`M(X)=\int_0^1\nabla^2U(m+th)\,dt\in[K_{\rm lo},K_{\rm hi}]`$. So $`\bar M\delta=-E[(M(X)-\bar M)h]`$. The matrix $`N=\bar M^{-1/2}(M-\bar M)\bar M^{-1/2}`$ lies between $`\pm\bar M^{-1/2}\Delta_K\bar M^{-1/2}`$, so its spectral norm is at most $`\theta`$. Hence $`\|\delta\|_{\bar M}\le\theta\,E\|h\|_{\bar M}\le\theta\,(c\,E\|h\|^2_{K_{\rm lo}})^{1/2}\le\theta\sqrt{cq}`$, by Lemma A.2.
- (b) $`\nabla U(X)=Ah+R`$ by Taylor's theorem with integral remainder, valid since $`U\in C^3`$, with $`v^\top R=\int_0^1(1-s)\,D^3U(m+sh)[h,h,v]\,ds`$, so $`|v^\top R|\le\tfrac12L\|h\|^2_{K_{\rm lo}}\|v\|_A`$. Then $`A\delta=-ER`$, and $`\|\delta\|_A=\sup_{\|v\|_A\le1}v^\top A\delta\le\tfrac12L\,E\|h\|^2_{K_{\rm lo}}\le\tfrac12Lq`$. $`\square`$


*Proof of Corollaries 4.7 and 4.8.* By the gradient formula after Lemma 4.5 and the definition of $`r`$, $`\nabla\log\pi_\gamma(\hat\gamma)=r+\sum_iA_i^\top\delta_i`$; at the joint mode $`r=0`$, which is step 1 of the proof of Proposition F.2. So $`P_0^{-1/2}(\nabla\log\pi_\gamma(\hat\gamma)-r)=\sum_iB_iv_i`$ with $`B_i=P_0^{-1/2}A_i^\top(K_i^{\rm lo})^{-1/2}`$ and $`v_i=(K_i^{\rm lo})^{1/2}\delta_i`$, so that $`\|v_i\|=\|\delta_i\|_{K_i^{\rm lo}}\le b_i`$. The triangle inequality gives $`\|\sum_iB_iv_i\|\le\sum_i\|B_i\|\,b_i`$. Writing $`\sum_iB_iv_i=Bv`$ with $`BB^\top=\tilde A(C_{\min})`$, as in step 3 of that proof, gives $`\|Bv\|^2\le\rho_{\rm hi}\sum_ib_i^2`$. So $`\|\nabla\log\pi_\gamma(\hat\gamma)\|_{P_0^{-1}}\le\|r\|_{P_0^{-1}}+\bar g`$ by the triangle inequality. With $`K=(1-\rho_{\rm hi})P_0`$, $`G(\hat\gamma)=\|\nabla\log\pi_\gamma(\hat\gamma)\|_{K^{-1}}\le(\|r\|_{P_0^{-1}}+\bar g)/\sqrt{1-\rho_{\rm hi}}`$, and $`t`$ in Lemma 4.5 is increasing in $`G`$. Hence $`\bigl(E\|\hat\gamma-\tilde\gamma\|^2_{P_0}\bigr)^{1/2}\le D`$, and Corollary 4.6 gives the bound. For Corollary 4.8 the argument is the same, with one more admissible choice of $`b_i`$. The admissible choices of $`b_i`$ are valid under the stated hypotheses (see "Use at the ICM point") because $`K_i^{\rm lo}\preceq\bar M`$ in Proposition F.3(a) and $`K_i^{\rm lo}\preceq\nabla^2U(m)`$ in Proposition F.3(b), so each bound in those norms is also a bound in the $`K_i^{\rm lo}`$-norm. $`\square`$

*Proof of Proposition F.4.* $`\hat g-\nabla\log\pi_\gamma(c)=\sum_iA_i^\top(\bar\beta_i-E[\beta_i\mid c])`$, a sum of independent mean-zero terms with $`\mathrm{Cov}(\bar\beta_i)\preceq(K_i^{\rm lo})^{-1}/M`$ (Lemma A.6(1)). So the second moment is $`\sum_i\mathrm{tr}\bigl(P_0^{-1}A_i^\top\mathrm{Cov}(\bar\beta_i)A_i\bigr)\le\mathrm{tr}\tilde A(C_{\min})/M`$. Then apply Markov's inequality. $`\square`$

### A.8 Further starting-value results

This subsection collects two further starting-value results. They are not needed for Procedure 4.9.

**Sharpening Proposition F.2 under UB.** If Assumption UB holds, Cramér–Rao (Lemma A.6(2)) gives $`\mathrm{Cov}\succeq(K_i^{\rm hi})^{-1}`$, so $`\|\delta_i\|^2_{K_i^{\rm lo}}\le q_i-\mathrm{tr}\bigl(K_i^{\rm lo}(K_i^{\rm hi})^{-1}\bigr)`$. That is a modest gain.

**Proposition A.11 (random start).** Let $`\gamma^{(0)}`$ be random, independent of the stationary copy. Then $`E\|\gamma^{(0)}-\tilde\gamma^{(0)}\|^2_{P_0}=E\|\gamma^{(0)}-\bar\gamma\|^2_{P_0}+\mathrm{tr}(P_0\mathrm{Cov}_{\pi_\gamma})`$, and

```math
\bigl\|\mathcal L(\gamma^{(k)})-\pi_\gamma\bigr\|_{TV}\le2\Phi\Bigl(\tfrac12\rho_{\rm hi}^{\,k}\Bigl(E\|\gamma^{(0)}-\bar\gamma\|^2_{P_0}+\frac p{1-\rho_{\rm hi}}-\|\gamma^\star-\bar\gamma\|^2_{P_0}\Bigr)^{1/2}\Bigr)-1 .
```

*Proof.* The cross term vanishes because $`E\tilde\gamma^{(0)}=\bar\gamma`$ and the two starts are independent. By Lemma A.2, $`\mathrm{tr}(K\mathrm{Cov})+\|\gamma^\star-\bar\gamma\|^2_K\le p`$. Then proceed as in Theorem 3.1(2), using the bounded form. $`\square`$

Dropping the last term gives a slightly weaker form, $`E\|\gamma^{(0)}-\bar\gamma\|^2+p/(1-\rho_{\rm hi})`$. That form combines Pythagoras with the covariance bound of Lemma A.2(iii), which is sharper than the Minkowski step of Theorem 3.1(2) for starts outside $`\mathcal C`$. Keeping the last term recovers Corollary 4.1(2) at the mode.

*Remark (pilot chains).* Averaging $`n_p`$ independent pilot chains run for $`k_p`$ sweeps gives a random start with $`E\|\bar X-\bar\gamma\|^2_{P_0}\le(\rho_{\rm hi}^{k_p}D_p)^2+V/n_p`$, where $`D_p`$ is the pilot's starting constant and $`V=(\rho_{\rm hi}^{k_p}D_p+\sqrt{p/(1-\rho_{\rm hi})})^2`$; Proposition A.11 then applies. This is valid, but at best it recovers the constant of a start on the mode–mean segment, at a cost of $`n_pk_p`$ sweeps. It pays only when many main chains share one pilot. For scalar $`\beta_i`$, a Newton step with Lemma 4.5 reaches the same constant deterministically.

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

