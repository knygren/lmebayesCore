# Explicit Convergence Bounds for Two-Block Gibbs Samplers in Hierarchical Models with Log-Concave Likelihoods: Appendix A, part 1: §A.1–A.5 (supporting lemmas; proofs of the lemmas of Section 2)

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

## Appendix A. Supporting lemmas and proofs

The lemmas are ordered so that each uses only earlier ones; the one exception, a forward reference in the proof of Lemma A.3 to the differentiation argument of Lemma A.7, is to a step that uses no other lemma. §A.1 collects general facts about strongly log-concave densities (Definition 2.6). Their hypotheses are in their statements, and they use none of Assumptions LC, LB and UB. §A.2 applies them to the block-1 conditionals, §A.3 to the marginal posterior of $`\gamma`$, and §A.4 gives the two tools that turn a contraction into total-variation and $`L^2`$ statements. §A.5 proves Lemmas 2.8, 2.9, 2.11 and 2.12. §A.6 proves Theorem 3.1, §A.7 proves the results stated in Section 4, and §A.8 collects two further starting-value results, a sharpening of Proposition F.2 under UB and Proposition A.11 on random starts; neither is needed for the run-length procedure. External results are named with exact theorem numbers and their hypotheses are checked; everything else is proved here. Appendix C lists the sources, and Appendix D states them in full.

### A.1 Strongly log-concave densities

**Lemma A.1 (one-dimensional projections).** Let $`X`$ have a $`K`$-strongly log-concave density on $`\mathbb R^d`$, and let $`a\ne0`$. Then $`W=a^\top X`$ has a $`\kappa_a`$-strongly log-concave density on $`\mathbb R`$, with $`\kappa_a=(a^\top K^{-1}a)^{-1}`$. If the density of $`X`$ is $`\propto e^{s\,a^\top x-V(x)}`$, the law of $`W`$ is a one-parameter exponential tilt in $`s`$ of a fixed base law.

*Source.* Saumard and Wellner (2014), Theorem 3.8, attributed there to Brascamp and Lieb (1976), Theorem 4.3 (p. 380), and to Simon (2011), Theorem 13.13. Their hypothesis is $`p\in\mathrm{SLC}_2(0,\Sigma,m+n)`$; their conclusion is that the marginal over the last $`n`$ coordinates lies in $`\mathrm{SLC}_2(0,\Sigma_{11},m)`$. No smoothness is assumed. (A reading of the review flagged an inconsistent dimension label in its statement; the result used here is the standard one, as in Brascamp and Lieb 1976, Theorem 4.3.)

*Proof.* Choose an invertible $`T`$ whose first row is $`a^\top`$. If $`X`$ has density $`g\,\varphi_\Sigma(\cdot-\mu)`$ with $`\Sigma=K^{-1}`$, then $`Y=TX`$ has density $`|\det T|^{-1}g(T^{-1}y)\,\varphi_\Sigma(T^{-1}y-\mu)`$. Since $`\varphi_\Sigma(T^{-1}y-\mu)\propto\varphi_{T\Sigma T^\top}(y-T\mu)`$ and $`g\circ T^{-1}`$ is log-concave, $`Y\in\mathrm{SLC}_2(T\mu,T\Sigma T^\top,d)`$. By the cited theorem, after centering, the first-coordinate marginal is in $`\mathrm{SLC}_2\bigl((T\mu)_1,(T\Sigma T^\top)_{11},1\bigr)`$, and $`(T\Sigma T^\top)_{11}=a^\top K^{-1}a`$. For the tilt: $`s\,a^\top x=s\,w`$, so integrating out the other coordinates leaves $`e^{sw}`$ times a function of $`w`$ that does not depend on $`s`$. $`\square`$

**Lemma A.2 (second moments about any point; covariance bound).** Let $`X`$ have a $`K`$-strongly log-concave density $`e^{-U}`$ on $`\mathbb R^d`$ with mean $`\bar x`$, and let $`U`$ be locally Lipschitz (true for every finite convex function). Then:

(i) $`E\bigl[\partial U(X)^\top(X-c)\bigr]=d`$ for every $`c\in\mathbb R^d`$, where $`\partial U`$ is the a.e. gradient;

(ii) if $`x^\star`$ is a minimizer of $`U`$ (the mode), then $`E\|X-x^\star\|_K^2\le d`$;

(iii) $`\mathrm{Cov}(X)\preceq K^{-1}`$.

*Proof.*

- (i) Fix a coordinate $`j`$ and the other coordinates $`x_{-j}`$. The map $`t\mapsto e^{-U}`$ along the line is locally Lipschitz, hence absolutely continuous, with derivative $`-\partial_jU\,e^{-U}`$ almost everywhere. One-dimensional integration by parts on $`[-R,R]`$ gives $`\int_{-R}^R(t-c_j)\,\partial_jU\,e^{-U}dt=\int_{-R}^Re^{-U}dt-\bigl[(t-c_j)e^{-U}\bigr]_{-R}^R`$. Strong convexity gives $`U(x)\ge U(x^\star)+\tfrac12\|x-x^\star\|_K^2`$, so the boundary term tends to $`0`$, and dominated convergence applies. The integrand is bounded below by an integrable function, since $`(x-c)^\top\partial U(x)\ge(x-c)^\top\partial U(c)+\|x-c\|^2_K`$ by monotonicity of $`\partial U-K\,\cdot`$. Integrate over $`x_{-j}`$ by Fubini, sum over $`j`$, and normalize.
- (ii) Since $`U-\tfrac12\|\cdot\|^2_K`$ is convex, its subdifferential is monotone, which gives $`(g_x-g_y)^\top(x-y)\ge\|x-y\|_K^2`$ for subgradients $`g_x\in\partial U(x)`$, $`g_y\in\partial U(y)`$. At the mode, $`0\in\partial U(x^\star)`$, so $`\partial U(x)^\top(x-x^\star)\ge\|x-x^\star\|^2_K`$ for almost every $`x`$. Take expectations and use (i) with $`c=x^\star`$.
- (iii) For $`a\ne0`$, $`W=a^\top X`$ is $`\kappa_a`$-strongly log-concave on $`\mathbb R`$ by Lemma A.1. Apply (ii) with $`d=1`$ to $`W`$ and its mode $`w^\star`$: $`\mathrm{Var}(W)\le E(W-w^\star)^2\le1/\kappa_a=a^\top K^{-1}a`$. $`\square`$

*Remark.* Part (iii) is the linear-test-function case of the Brascamp–Lieb variance inequality (Brascamp and Lieb 1976, Theorem 4.1; stated with $`C^2`$, strictly convex potentials in Saumard and Wellner 2014, Proposition 10.1(a), and in Bobkov and Ledoux 2000, Proposition 2.1). The proof above avoids the $`C^2`$ hypothesis of those statements. It needs only a convex potential, which matters for piecewise-quadratic likelihoods, whose potentials are only $`C^{1,1}`$, and for likelihoods with kinks, allowed under Assumption LC.

**Lemma A.3 (quantile Lipschitz bound).** Let $`g_s\propto e^{sw-U(w)}`$ on $`\mathbb R`$, with $`U-\tfrac\kappa2w^2`$ convex, $`\kappa>0`$, and let $`w_u(s)`$ be its $`u`$-quantile, $`u\in(0,1)`$. Then $`0\le\partial_sw_u\le1/\kappa`$.

*Proof (ours).* Let $`\mu_s=E_sW`$ and $`G(w)=\int_{-\infty}^w(\mu_s-t)\,g_s(t)\,dt`$. Then $`G\ge0`$, because $`G(\pm\infty)=0`$ and $`G'=(\mu_s-w)g_s`$ changes sign once. Since $`\partial_sg_s=(w-\mu_s)g_s`$, one has $`\partial_sF_s(w)=-G(w)`$, hence $`\partial_sw_u=G(w_u)/g_s(w_u)\ge0`$. Let $`H=g_s/\kappa-G`$. Almost everywhere, $`H'=g_s\,\bigl(w-(U'(w)-s)/\kappa-\mu_s\bigr)`$, and $`w\mapsto w-(U'(w)-s)/\kappa`$ is non-increasing because $`U'-\kappa w`$ is non-decreasing. So $`H'`$ is positive and then negative, with at most one sign change. Since $`H(\pm\infty)=0`$, $`H\ge0`$, that is, $`G\le g_s/\kappa`$. Differentiation in $`s`$ under the integral is justified as in Lemma A.7. $`\square`$

**Lemma A.4 (tilts in $`W_2`$).** Let $`\mu_\theta`$ have density $`\propto e^{\theta^\top x-V(x)}`$ on $`\mathbb R^d`$, with $`V`$ $`K`$-strongly convex. Then for all $`\theta,\theta'`$:

(i) $`\mathrm{KL}(\mu_\theta\|\mu_{\theta'})\le\tfrac12\|\theta-\theta'\|^2_{K^{-1}}`$;

(ii) $`W_{2,K}(\mu_\theta,\mu_{\theta'})\le\|\theta-\theta'\|_{K^{-1}}`$, where $`W_{2,K}`$ is the quadratic Wasserstein distance for the norm $`\|\cdot\|_K`$;

(iii) an optimal coupling attaining $`W_{2,K}`$ exists. If $`\theta`$ and $`\theta'`$ depend measurably on a parameter, an optimal coupling can be chosen measurably in that parameter.

*Proof.*

- (i) Let $`\Lambda_V(\theta)=\log\int e^{\theta^\top x-V}`$. By dominated differentiation, $`\nabla\Lambda_V(\theta)=E_\theta X`$ and $`\nabla^2\Lambda_V(\theta)=\mathrm{Cov}_\theta X\preceq K^{-1}`$, by Lemma A.2(iii). Directly, $`\mathrm{KL}(\mu_\theta\|\mu_{\theta'})=\Lambda_V(\theta')-\Lambda_V(\theta)-\nabla\Lambda_V(\theta)^\top(\theta'-\theta)`$, a Bregman divergence. By Taylor's theorem with integral remainder it is at most $`\tfrac12\|\theta'-\theta\|^2_{K^{-1}}`$.
- (ii) *Source:* Bobkov and Ledoux (2000), Proposition 4.2. On a finite-dimensional normed space $`(E,\|\cdot\|)`$, for $`\mu=e^{-V}dx`$ with $`V`$ convex satisfying their condition (3.6) with exponent $`p=2`$ and constant $`c>0`$, every $`\nu\ll\mu`$ with finite second moment satisfies $`W_2^2(\nu,\mu)\le\tfrac2c\,D(\nu\|\mu)`$. No $`C^2`$ assumption is required. *Verification:* with $`\|\cdot\|=\|\cdot\|_K`$ and $`t+s=1`$, $`K`$-strong convexity gives $`tV(x)+sV(y)-V(tx+sy)\ge\tfrac{ts}2\|x-y\|_K^2=\tfrac12(s-s^2)\|x-y\|^2_K`$. That is condition (3.6) with $`p=2`$ and $`c=1`$. The potential of $`\mu_{\theta'}`$ is $`V-\theta'^\top x`$ plus a constant, still $`K`$-strongly convex. Take $`\nu=\mu_\theta`$ and combine with (i).
- (iii) *Source:* Villani (2009), Theorem 4.1 (existence of an optimal coupling, for Polish spaces and a lower semicontinuous cost bounded below) and Corollary 5.22 (measurable selection of optimal plans, for a continuous cost bounded below and a measurable map $`\omega\mapsto(\mu_\omega,\nu_\omega)`$). The cost $`\|x-y\|^2_K`$ is continuous and non-negative, $`\mathbb R^d`$ is Polish, and $`\theta\mapsto\mu_\theta`$ is continuous in total variation by dominated convergence, hence measurable. $`\square`$

### A.2 The block-1 conditionals

**Lemma A.5 (tilt representation).** With $`V_i(\beta_i)=-\ell_i(\beta_i)+\tfrac12\beta_i^\top\Psi_i^{-1}\beta_i`$,

```math
f_i(\beta_i\mid\gamma)\propto\exp\{\theta_i^\top\beta_i-V_i(\beta_i)\},\qquad\theta_i=A_i\gamma,
```

Under Assumption LC, $`V_i`$ is $`\Psi_i^{-1}`$-strongly convex. Under LC and LB, it is $`K_i^{\rm lo}`$-strongly convex. Under UB in addition, $`\nabla V_i`$ is globally Lipschitz and $`\nabla^2V_i\preceq K_i^{\rm hi}`$ almost everywhere (Lemma 2.8).

*Proof.* Expand $`-\tfrac12(\beta_i-H_i\gamma)^\top\Psi_i^{-1}(\beta_i-H_i\gamma)`$ and drop terms free of $`\beta_i`$. For the curvature statements, $`V_i(\beta_i)-\tfrac12\beta_i^\top\Psi_i^{-1}\beta_i=-\ell_i(\beta_i)`$ is convex by LC, and $`V_i(\beta_i)-\tfrac12\beta_i^\top K_i^{\rm lo}\beta_i=-\bigl(\ell_i(\beta_i)+\tfrac12\beta_i^\top C_{i,\min}\beta_i\bigr)`$ is convex because $`C_{i,\min}`$ is a curvature floor (LB, Definition 2.7). This is strong convexity in the sense of Definition 2.6. Under UB, $`V_i(\beta_i)-\tfrac12\beta_i^\top K_i^{\rm hi}\beta_i=-\bigl(\ell_i(\beta_i)+\tfrac12\beta_i^\top C_{i,\max}\beta_i\bigr)`$ is concave, and Lemma 2.8 gives the Lipschitz gradient and the a.e. Hessian bound. $`\square`$

**Lemma A.6 (covariance sandwich).** For every $`\gamma`$:

1. under Assumptions LC and LB, $`\mathrm{Cov}(\beta_i\mid\gamma)\preceq(K_i^{\rm lo})^{-1}`$;
2. under Assumptions LC, LB and UB, $`\mathrm{Cov}(\beta_i\mid\gamma)\succeq(K_i^{\rm hi})^{-1}`$.

*Proof.* *Part 1:* Lemma A.5 and Lemma A.2(iii). *Part 2 (Cramér–Rao for the location family, proved here):* write $`U(\beta_i)=V_i(\beta_i)-\theta_i^\top\beta_i`$, and let $`X\sim f_i(\cdot\mid\gamma)`$. By UB and Lemma 2.8, $`\nabla U`$ is globally Lipschitz and $`\nabla^2U\preceq K_i^{\rm hi}`$ a.e. Let $`S=\nabla U(X)`$.

1. By Lemma A.2(i) applied coordinatewise (the same one-dimensional integration by parts with $`(t-c_j)`$ replaced by $`t`$ and $`e_k`$), $`E[S]=0`$ and $`E[(X-\mu)S^\top]=I`$.
2. The same argument applied to $`\partial_kU\,e^{-U}`$ gives $`E[SS^\top]=E[\nabla^2U(X)]\preceq K_i^{\rm hi}`$. This is valid because $`\partial_kU`$ is locally Lipschitz, so $`\partial_kU\,e^{-U}`$ is absolutely continuous on lines, and $`|\nabla U|`$ grows at most linearly, since $`\nabla^2U\preceq K_i^{\rm hi}`$. This step is the one place in Appendix A where UB is used.
3. For any $`u,v`$: $`(u^\top v)^2=\bigl(E[u^\top(X-\mu)\,S^\top v]\bigr)^2\le u^\top\mathrm{Cov}(X)u\cdot v^\top E[SS^\top]v`$. Taking $`v=E[SS^\top]^{-1}u`$ gives $`u^\top E[SS^\top]^{-1}u\le u^\top\mathrm{Cov}(X)u`$.

So $`\mathrm{Cov}(X)\succeq E[SS^\top]^{-1}\succeq(K_i^{\rm hi})^{-1}`$. $`\square`$

### A.3 The marginal posterior of the population parameter

**Lemma A.7 (drift and curvature of $`\pi_\gamma`$).** Let $`d(\gamma)=E[\gamma'\mid\gamma]`$, $`R(\gamma)=\sum_iA_i^\top\mathrm{Cov}(\beta_i\mid\gamma)A_i`$ and $`R_{\rm lo/hi}=\sum_iA_i^\top(K_i^{\rm hi/lo})^{-1}A_i`$.

**(1)** Under Assumption LC,

```math
\nabla d=P_0^{-1}R(\gamma),\qquad\nabla\log\pi_\gamma(\gamma)=-\Lambda(\gamma-\mu_\gamma)+\sum_iA_i^\top\bigl(E[\beta_i\mid\gamma]-H_i\gamma\bigr),\qquad-\nabla^2\log\pi_\gamma=P_0-R(\gamma).
```

**(2)** Under LC and LB, $`R(\gamma)\preceq R_{\rm hi}`$, so $`-\nabla^2\log\pi_\gamma\succeq K_\gamma:=P_0-R_{\rm hi}\succeq(1-\rho_{\rm hi})P_0`$.

**(3)** Under LC, LB and UB, also $`R(\gamma)\succeq R_{\rm lo}`$.

*Proof.* Let $`Z_i(\gamma)=\int e^{\ell_i(\beta_i)}\phi_q(\beta_i;H_i\gamma,\Psi_i)\,d\beta_i`$, so that $`\pi_\gamma\propto\phi_p(\gamma;\mu_\gamma,\Lambda^{-1})\prod_iZ_i(\gamma)`$. Since $`\ell_i`$ is concave, $`e^{\ell_i(\beta_i)}\le e^{a+b^\top\beta_i}`$ for some $`a,b`$. So for $`\gamma`$ in a compact set, $`\beta_i\mapsto e^{\ell_i(\beta_i)}\phi_q(\beta_i;H_i\gamma,\Psi_i)`$ and its first two $`\gamma`$-derivatives are dominated by an integrable function of $`\beta_i`$, and differentiation under the integral is justified by dominated convergence. This gives $`\nabla\log Z_i=A_i^\top(E[\beta_i\mid\gamma]-H_i\gamma)`$, a multivariate form of Tweedie's formula (Efron 2011, who attributes it to Robbins 1956), and $`\nabla^2\log Z_i=A_i^\top\mathrm{Cov}(\beta_i\mid\gamma)A_i-H_i^\top\Psi_i^{-1}H_i`$. Summing, and adding the prior, gives the two displayed identities for $`\pi_\gamma`$. For the drift, $`d(\gamma)=P_0^{-1}\bigl(\Lambda\mu_\gamma+\sum_iA_i^\top E[\beta_i\mid\gamma]\bigr)`$; by the same dominated differentiation of the tilt family, $`\nabla_{\theta_i}E_{\theta_i}[\beta_i]=\mathrm{Cov}_{\theta_i}(\beta_i)`$. The bounds on $`R`$ in parts 2 and 3 follow from parts 1 and 2 of Lemma A.6. Finally, $`R_{\rm hi}=P_0^{1/2}\tilde A(C_{\min})P_0^{1/2}\preceq\rho_{\rm hi}P_0`$. $`\square`$

*(Efron states the scalar normal-means form; the identity used here is proved directly above, and the citation is for attribution only.)*

**Lemma A.8 (the mode–mean segment is admissible).** Under Assumptions LC and LB and Condition R, every $`c\in[\gamma^\star,\bar\gamma]`$ belongs to $`\mathcal C`$.

*Proof.* By Lemma A.7(2), $`\pi_\gamma`$ is $`K`$-strongly log-concave with $`K=(1-\rho_{\rm hi})P_0`$. For $`c`$ on the segment, $`\|c-\bar\gamma\|_K\le\|\gamma^\star-\bar\gamma\|_K`$, so

```math
E\|\tilde\gamma-c\|^2_K=\mathrm{tr}(K\mathrm{Cov})+\|c-\bar\gamma\|^2_K\le E\|\tilde\gamma-\gamma^\star\|^2_K\le p,
```

by Lemma A.2(ii). Divide by $`1-\rho_{\rm hi}`$. $`\square`$

### A.4 From contraction to total variation and the L² rate

**Lemma A.9 (Gaussian smoothing).**

```math
\bigl\|\mathcal N(\mu,P_0^{-1})-\mathcal N(\tilde\mu,P_0^{-1})\bigr\|_{TV}=2\Phi\bigl(\tfrac12\|\mu-\tilde\mu\|_{P_0}\bigr)-1\le\frac{\|\mu-\tilde\mu\|_{P_0}}{\sqrt{2\pi}} .
```

Moreover, total variation is jointly convex: for Markov kernels $`P_z,Q_z`$ and a probability $`\lambda`$, $`\bigl\|\int P_z\,\lambda(dz)-\int Q_z\,\lambda(dz)\bigr\|_{TV}\le\int\|P_z-Q_z\|_{TV}\,\lambda(dz)`$.

*Proof.* TV is invariant under the bijection $`x\mapsto P_0^{1/2}(x-\tilde\mu)`$, which maps the pair to $`\mathcal N(\Delta,I)`$ and $`\mathcal N(0,I)`$ with $`\|\Delta\|=\|\mu-\tilde\mu\|_{P_0}`$. Rotating so that $`\Delta=\|\Delta\|e_1`$, both laws share the same factor in the other coordinates. So the TV equals that of $`\mathcal N(\|\Delta\|,1)`$ and $`\mathcal N(0,1)`$, whose densities cross once at $`\|\Delta\|/2`$, giving $`\Phi(\|\Delta\|/2)-\Phi(-\|\Delta\|/2)`$. The inequality is $`\Phi(x/2)-\Phi(-x/2)\le x\,\varphi(0)`$. Convexity: for any set $`B`$, $`|\int(P_z(B)-Q_z(B))\lambda(dz)|\le\int\sup_B|P_z(B)-Q_z(B)|\,\lambda(dz)`$, and the supremum over $`B`$ is measurable in $`z`$ (for kernels on a countably generated space). $`\square`$

**Lemma A.10 (spectral bound from contraction).** Suppose that for all $`x,y`$, $`W_1\bigl(K(x,\cdot),K(y,\cdot)\bigr)\le\rho\,\|x-y\|_{P_0}`$ with $`\rho<1`$. Then the spectral radius $`\rho_\star`$ of $`K`$ on $`L^2(\pi_\gamma)`$ restricted to mean-zero functions satisfies $`\rho_\star\le\rho`$.

*Source.* Ollivier (2009), Proposition 29, as numbered in arXiv:math/0701886v4. That statement: for a metric space with random walk $`(X,d,m)`$ and invariant distribution $`\nu`$, if the coarse Ricci curvature is at least $`\kappa>0`$ and the average spread $`\sigma<\infty`$, and $`\nu`$ is reversible (or $`X`$ is finite), then the spectral radius of the averaging operator on $`L^2(X,\nu)/\{\mathrm{const}\}`$ is at most $`1-\kappa`$. Ollivier's standing assumptions (his Definitions 1–3) are: $`(X,d)`$ Polish, $`x\mapsto m_x`$ measurable, each $`m_x`$ with finite first moment, and $`\kappa(x,y)=1-W_1(m_x,m_y)/d(x,y)`$. The average spread is $`\sigma=\|\sigma(x)\|_{L^2(\nu)}`$, with $`\sigma(x)^2=\tfrac12\iint d(y,z)^2\,dm_x(y)\,dm_x(z)`$ (his Definition 18).

*Verification.* Take $`X=\mathbb R^p`$, $`d(x,y)=\|x-y\|_{P_0}`$, $`m_x=K(x,\cdot)`$ and $`\nu=\pi_\gamma`$.

- $`\mathbb R^p`$ is Polish, and $`x\mapsto K(x,\cdot)`$ is measurable.
- $`K(x,\cdot)`$ has finite moments of all orders, since it is a Gaussian mixture with bounded mean shift.
- The hypothesis gives $`\kappa\ge1-\rho>0`$.
- $`\sigma(x)^2=\mathrm{tr}\bigl(P_0\mathrm{Cov}(\gamma'\mid\gamma=x)\bigr)`$. Since $`\mathrm{Cov}(\gamma'\mid\gamma=x)=P_0^{-1}+P_0^{-1}R(x)P_0^{-1}\preceq P_0^{-1}(1+\rho_{\rm hi})`$, by Lemma A.7(2), we have $`\sigma(x)^2\le p\,(1+\rho_{\rm hi})`$ and $`\sigma<\infty`$.
- Reversibility: write $`T:L^2(\pi_\beta)\to L^2(\pi_\gamma)`$, $`(Tf)(\gamma)=E[f(\beta)\mid\gamma]`$. Then $`K=TT^*`$, where $`(T^*g)(\beta)=E[g(\gamma)\mid\beta]`$. So $`K`$ is self-adjoint, hence $`\pi_\gamma`$ is reversible, and $`\langle g,Kg\rangle=\|T^*g\|^2\ge0`$, so the spectrum is non-negative. These are standard facts for two-block samplers (Liu, Wong and Kong 1994).

*(The numbering in the published version, J. Funct. Anal., DOI 10.1016/j.jfa.2008.11.001, has not been checked here and may differ.)* $`\square`$

### A.5 Proofs of Lemmas 2.8, 2.9, 2.11 and 2.12

*Proof of Lemma 2.8.* Let $`f=-\ell_i`$ and $`q(\beta_i)=\tfrac12\beta_i^\top C_{i,\max}\beta_i`$, so that $`f`$ and $`h=q-f`$ are convex.

1. *Differentiability.* Fix $`x`$ and take subgradients $`g\in\partial f(x)`$ and $`u\in\partial h(x)`$. Adding the two subgradient inequalities gives $`q(y)\ge q(x)+(g+u)^\top(y-x)`$ for all $`y`$, so $`g+u=\nabla q(x)`$, because $`q`$ is differentiable. The inequality for $`h`$ then reads $`f(y)\le f(x)+g^\top(y-x)+\tfrac12\|y-x\|^2_{C_{i,\max}}`$. With $`f(y)\ge f(x)+g^\top(y-x)`$, this shows that $`f`$ is differentiable at $`x`$, with $`\nabla f(x)=g`$.
2. *Lipschitz gradient.* A differentiable convex function on $`\mathbb R^q`$ is continuously differentiable (Rockafellar 1970, Corollary 25.5.1). Step 1 gives the bound $`0\le f(y)-f(x)-\nabla f(x)^\top(y-x)\le\tfrac L2\|y-x\|^2`$ with $`L=\lambda_{\max}(C_{i,\max})`$. For convex $`C^1`$ functions this bound is equivalent to $`\|\nabla f(x)-\nabla f(y)\|\le L\|x-y\|`$ (Nesterov 2004, Theorem 2.1.5).
3. *Hessian bound.* By Rademacher's theorem, $`\nabla f`$ is differentiable almost everywhere. At such points, convexity of $`h`$ gives $`\nabla^2f\preceq C_{i,\max}`$. $`\square`$

*Proof of Lemma 2.9.* $`C_i^Q\succeq0`$, since the Hessian of a concave function is negative semidefinite wherever it exists. For (1), $`\ell_i^\omega`$ is finite and concave as a convex combination of concave functions, and $`\ell_i^\omega(\beta_i)+\tfrac12\beta_i^\top C^\omega_{i,\min}\beta_i=(1-\omega)\bigl(\ell_i(\beta_i)+\tfrac12\beta_i^\top C_{i,\min}\beta_i\bigr)+\omega\bigl(T_{m_i}(\beta_i)+\tfrac12\beta_i^\top C_i^Q\beta_i\bigr)`$. The first bracket is concave because $`C_{i,\min}`$ is a floor for $`\ell_i`$, and the second is affine, since the Hessian of $`T_{m_i}`$ is $`-C_i^Q`$. Part (2) is the same identity with $`C_{\max}`$ in place of $`C_{\min}`$ and convex in place of concave. The bound $`\rho_{\rm hi}\le\rho^{\rm G}(\omega C^Q)`$ holds because $`\rho^{\rm G}`$ is non-increasing in the floors, as in the proof of Corollary 4.2. $`\square`$

*Proof of Lemma 2.11.* Let $`S=\sum_iA_i^\top(C_{i,\min}+\Psi_i^{-1})^{-1}A_i`$, so that $`\tilde A(C_{\min})=P_0^{-1/2}SP_0^{-1/2}`$ is symmetric and positive semidefinite, and $`\rho_{\rm hi}<1`$ exactly when $`P_0-S\succ0`$. Since $`A_i^\top\Psi_iA_i=H_i^\top\Psi_i^{-1}H_i`$,

```math
P_0-S=\Lambda+\sum_iA_i^\top\bigl[\Psi_i-(C_{i,\min}+\Psi_i^{-1})^{-1}\bigr]A_i .
```

With $`M_i=\Psi_i^{1/2}C_{i,\min}\Psi_i^{1/2}`$, the bracket is $`\Psi_i^{1/2}\bigl[I-(I+M_i)^{-1}\bigr]\Psi_i^{1/2}=\Psi_i^{1/2}M_i(I+M_i)^{-1}\Psi_i^{1/2}\succeq0`$. So $`P_0-S\succeq0`$, which gives $`\rho_{\rm hi}\le1`$, and for $`v\in\mathbb R^p`$, with $`w_i=\Psi_i^{-1/2}H_iv`$,

```math
v^\top(P_0-S)v=v^\top\Lambda v+\sum_iw_i^\top M_i(I+M_i)^{-1}w_i .
```

Every term is non-negative. The first vanishes exactly when $`\Lambda v=0`$, since $`\Lambda\succeq0`$. The $`i`$-th term vanishes exactly when $`M_iw_i=0`$, since $`M_i(I+M_i)^{-1}`$ is positive semidefinite with the same kernel as $`M_i`$; and $`M_iw_i=\Psi_i^{1/2}C_{i,\min}H_iv`$, so this is $`C_{i,\min}H_iv=0`$. Hence $`P_0-S\succ0`$ exactly when no $`v\ne0`$ lies in $`\ker\Lambda`$ and in every $`\ker(C_{i,\min}H_i)`$. For case (1), $`\ker\Lambda=\{0\}`$. For case (2), $`\ker(C_{i,\min}H_i)=\ker H_i`$, and $`\ker\Lambda\cap\bigcap_i\ker H_i=\ker P_0=\{0\}`$ because $`P_0\succ0`$. The bounds quoted in (1) and (2) are Corollaries 4.2 and 4.4. $`\square`$

*Proof of Lemma 2.13.* *Part (1).* Fix $`\Lambda\succeq0`$. Up to a constant,
```math
F(\gamma,\beta)=-\log\pi(\gamma,\beta)=\tfrac12(\gamma-\mu_\gamma)^\top\Lambda(\gamma-\mu_\gamma)+\tfrac12\sum_i(\beta_i-H_i\gamma)^\top\Psi_i^{-1}(\beta_i-H_i\gamma)-\sum_i\ell_i(\beta_i),
```
which is convex and finite by LC. Every term is bounded below, since $`\Lambda\succeq0`$ and each $`\ell_i`$ is bounded above. *Bounded sublevel sets.* Suppose $`F`$ stays bounded along a sequence $`(\gamma_n,\beta_n)`$. Then every term stays bounded. For $`i\in\mathcal G`$, $`-\ell_i(\beta_{i,n})`$ bounded forces $`\beta_{i,n}`$ bounded, because $`\ell_i\to-\infty`$ at infinity. The Gaussian terms then force $`H_i\gamma_n`$ bounded for every $`i\in\mathcal G`$, hence $`\gamma_n`$ bounded by ML. Finally, for $`i\notin\mathcal G`$, $`\beta_{i,n}-H_i\gamma_n`$ is bounded, so $`\beta_{i,n}`$ is bounded. So the sublevel sets of $`F`$ are bounded. A convex function with bounded sublevel sets grows at least linearly at infinity, so $`e^{-F}`$ is integrable and the posterior is proper; and $`F`$, being continuous, attains its minimum, which is a joint mode. *Uniqueness.* If $`F`$ were affine along a segment in direction $`(u,v)\ne0`$, each convex term would be affine along it. The Gaussian terms force $`u^\top\Lambda u=0`$ and $`v_i=H_iu`$ for every $`i`$. Strict concavity of $`\ell_i`$ for $`i\in\mathcal G`$, from ML(a), forces $`v_i=0`$ for $`i\in\mathcal G`$, so $`H_iu=0`$ for every $`i\in\mathcal G`$, so $`u=0`$ by ML, and then every $`v_i=H_iu=0`$, a contradiction. So $`F`$ is strictly convex and its minimizer is unique. Write $`F_\Lambda`$ for $`F`$ with prior precision $`\Lambda`$; the argument used only $`\Lambda\succeq0`$, so it holds for every such $`\Lambda`$. The minimizer is a point of $`\mathbb R^p\times\mathbb R^{Jq}`$, so every component of the joint mode is finite, including those of groups outside $`\mathcal G`$.

*Part (2).* Let $`x=(\gamma,\beta)`$, let $`x_\Lambda`$ minimize $`F_\Lambda`$, and note $`F_\Lambda=F_0+\tfrac12(\gamma-\mu_\gamma)^\top\Lambda(\gamma-\mu_\gamma)\ge F_0`$. Then $`F_0(x_\Lambda)\le F_\Lambda(x_\Lambda)\le F_\Lambda(x_0)=F_0(x_0)+\tfrac12(\hat\gamma_0-\mu_\gamma)^\top\Lambda(\hat\gamma_0-\mu_\gamma)`$, and the last term tends to $`0`$. So for $`\Lambda`$ near $`0`$ the points $`x_\Lambda`$ lie in the bounded sublevel set $`\{F_0\le F_0(x_0)+1\}`$, and every limit point $`x^\ast`$ satisfies $`F_0(x^\ast)\le F_0(x_0)`$ by continuity of $`F_0`$. By uniqueness, $`x^\ast=x_0`$; so $`x_\Lambda\to x_0`$. Continuity of $`\nabla^2\ell_i`$ gives $`C_i^Q(\Lambda)\to C_i^Q(0)`$, and the smallest eigenvalue is continuous, which gives $`\kappa_Q(\Lambda)\to\kappa_Q(0)`$.

*Part (3).* By Lemma 2.9, $`\ell_i^\omega`$ has the floor $`C^\omega_{i,\min}=(1-\omega)\cdot0+\omega C_i^Q(\Lambda)`$, positive definite for $`i\in\mathcal G`$ by ML(a). In the proof of Lemma 2.11, $`P_0-S=\Lambda+\sum_iA_i^\top\Psi_i^{1/2}M_i(I+M_i)^{-1}\Psi_i^{1/2}A_i`$ with $`M_i=\Psi_i^{1/2}C^\omega_{i,\min}\Psi_i^{1/2}`$. Every term is positive semidefinite. For $`i\in\mathcal G`$, $`M_i\succeq\omega\kappa_{\mathcal G}I`$, and $`m\mapsto m/(1+m)`$ is increasing, so $`M_i(I+M_i)^{-1}\succeq c\,I`$ with $`c=\omega\kappa_{\mathcal G}/(1+\omega\kappa_{\mathcal G})`$, and the $`i`$-th term is at least $`c\,A_i^\top\Psi_iA_i=c\,H_i^\top\Psi_i^{-1}H_i`$. Dropping the other groups, $`P_0-S\succeq\Lambda+c\sum_{i\in\mathcal G}H_i^\top\Psi_i^{-1}H_i`$, which is positive definite by ML(b). Since $`\rho_{\rm hi}=\lambda_{\max}(\tilde A)=1-\lambda_{\min}\bigl(P_0^{-1/2}(P_0-S)P_0^{-1/2}\bigr)`$, this gives the displayed bound, which is below one, so Condition R holds. *Joint mode.* The ridge-modified likelihoods are concave and bounded above, and $`\ell_i^\omega`$ is strongly concave for $`i\in\mathcal G`$, so the argument of part (1), applied to the ridge model with the same set $`\mathcal G`$, shows that its joint posterior has a unique mode, which is its unique stationary point. At $`(\hat\gamma_\Lambda,\hat\beta_\Lambda)`$ the $`\gamma`$-equation is the same for both models, since it does not involve the likelihood, and $`\nabla\ell_i^\omega(\hat\beta_{\Lambda,i})=\nabla\ell_i(\hat\beta_{\Lambda,i})`$, because $`T_{m_i}`$ has the gradient of $`\ell_i`$ at $`m_i`$. So $`(\hat\gamma_\Lambda,\hat\beta_\Lambda)`$ is stationary for the ridge model, hence its joint mode. *Uniformity and the strong-LB case.* The uniform bound near $`\Lambda=0`$ follows from part (2) and continuity of $`\lambda_{\min}`$. If every $`C_i^Q(\Lambda)\succ0`$, the floors are all positive definite, which is strong LB, and Corollary 4.4 applies with $`\kappa\ge\omega\kappa_Q(\Lambda)`$. $`\square`$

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

