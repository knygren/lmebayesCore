# Explicit Convergence Bounds for Two-Block Gibbs Samplers in Hierarchical Models with Log-Concave Likelihoods

*This file holds Sections 1–8. The paper is split across the files below; references such as "Appendix A.6" point to the file containing that appendix.*

- [`Gibbs_Convergence_LogConcave_Hierarchical_v2_Main.md`](Gibbs_Convergence_LogConcave_Hierarchical_v2_Main.md): Sections 1–8
- [`Gibbs_Convergence_LogConcave_Hierarchical_v2_AppA1_Lemmas.md`](Gibbs_Convergence_LogConcave_Hierarchical_v2_AppA1_Lemmas.md): Appendix A, part 1: §A.1–A.5 (supporting lemmas; proofs of the lemmas of Section 2)
- [`Gibbs_Convergence_LogConcave_Hierarchical_v2_AppA2_Proofs.md`](Gibbs_Convergence_LogConcave_Hierarchical_v2_AppA2_Proofs.md): Appendix A, part 2: §A.6–A.8 (proofs of Theorem 3.1 and of the results of Section 4)
- [`Gibbs_Convergence_LogConcave_Hierarchical_v2_AppB_Lineage.md`](Gibbs_Convergence_LogConcave_Hierarchical_v2_AppB_Lineage.md): Appendix B (assumptions behind each result; lineage charts)
- [`Gibbs_Convergence_LogConcave_Hierarchical_v2_AppCD_Sources.md`](Gibbs_Convergence_LogConcave_Hierarchical_v2_AppCD_Sources.md): Appendices C and D (sources and statements of cited results)
- [`Gibbs_Convergence_LogConcave_Hierarchical_v2_Legacy.md`](Gibbs_Convergence_LogConcave_Hierarchical_v2_Legacy.md): Legacy redundant material


*Draft.*

---

## Abstract

We consider the two-block Gibbs sampler for hierarchical models with a Gaussian population layer and log-concave group likelihoods, as in hierarchical generalized linear models. We assume that each group's log-likelihood is concave, with curvature bounded below by a matrix $`C_{i,\min}`$, which may be zero. The sampler's convergence can then be compared with that of the Gaussian hierarchical model whose group likelihoods are Gaussian with precisions $`C_{i,\min}`$. We prove three results.

1. A coupling contracts at the exact rate $`\rho^{\rm G}(C_{\min})`$ of that Gaussian model.
2. The total-variation distance to stationarity is bounded explicitly at that rate, from any start, with a simplified form for starts between the posterior mode and mean.
3. The $`L^2`$ geometric rate is at most $`\rho^{\rm G}(C_{\min})`$.

None of these needs an upper bound on the curvature, or any differentiability of the likelihood, so they cover Poisson likelihoods and likelihoods with kinks. If, in addition, the curvature is bounded above by $`C_{i,\max}`$, the $`L^2`$ rate is also bounded below, by a rate quantity of the Gaussian model with precisions $`C_{i,\max}`$.

The rate is below one for any proper prior on the population parameter. For common GLMs the global curvature floor is zero, and the rate then degrades toward one as the prior weakens. A ridge modification, mixing each log-likelihood with its quadratic approximation at weight $`\omega`$, restores a floor that does not depend on the prior. We bound the total-variation distance between the true and modified posteriors (linear in $`\omega`$ to first order), which gives an end-to-end bound for the distance between the modified sampler's output and the true posterior.

The comparison is between **rates**, not between distances. The total-variation bound is weaker than the exact Gaussian analysis of Nygren (2020), and a comparison of actual distances with the Gaussian sampler remains open.

---

## 1. Introduction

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

---

## 2. Model, sampler and assumptions

### 2.1 Model

For $`\gamma\in\mathbb R^p`$ and groups $`i=1,\dots,J`$ with $`\beta_i\in\mathbb R^q`$:

```math
\gamma\sim\mathcal N_p(\mu_\gamma,\Lambda^{-1}),\qquad\beta_i\mid\gamma\sim\mathcal N_q(H_i\gamma,\Psi_i),\qquad p(y_i\mid\beta_i)=e^{\ell_i(\beta_i)},
```

with $`H_i\in\mathbb R^{q\times p}`$, $`\Psi_i\succ0`$ and $`\Lambda\succeq0`$. Write

```math
A_i=\Psi_i^{-1}H_i,\qquad P_0=\Lambda+\sum_iH_i^\top\Psi_i^{-1}H_i,
```

and assume $`P_0\succ0`$. When $`\Lambda`$ is singular the prior on $`\gamma`$ is improper, and $`\mathcal N_p(\mu_\gamma,\Lambda^{-1})`$ stands for the density proportional to $`\exp\{-\tfrac12(\gamma-\mu_\gamma)^\top\Lambda(\gamma-\mu_\gamma)\}`$.

**Assumptions on the population layer.** Two conditions on the population layer recur below. Each of them implies $`P_0\succ0`$.

**Assumption PP (proper prior).** $`\Lambda\succ0`$.

**Assumption FD (full-rank population design).** $`\sum_iH_i^\top\Psi_i^{-1}H_i\succ0`$. Equivalently, the stacked matrix $`H=(H_1^\top,\dots,H_J^\top)^\top\in\mathbb R^{Jq\times p}`$ has full column rank $`p`$: since $`v^\top\sum_iH_i^\top\Psi_i^{-1}H_iv=\sum_i\|\Psi_i^{-1/2}H_iv\|^2`$, it vanishes only if $`H_iv=0`$ for every $`i`$.

**Assumption ML (identified groups that determine the population parameters).** Let $`\mathcal G\subseteq\{1,\dots,J\}`$ be the **identified groups**: those whose log-likelihood $`\ell_i`$ has a unique, finite maximizer $`\tilde\beta_i`$, the conditional maximum likelihood estimate of $`\beta_i`$. Assume:

**(a)** each $`\ell_i`$ with $`i\in\mathcal G`$ is twice continuously differentiable with $`-\nabla^2\ell_i(\beta_i)\succ0`$ for every $`\beta_i`$;

**(b)** the population design restricted to the identified groups has full rank:
```math
\sum_{i\in\mathcal G}H_i^\top\Psi_i^{-1}H_i\succ0 .
```

Part (b) says that the identified groups alone determine $`\gamma`$: the conditional mode of $`\gamma`$ given their estimates, $`\tilde\gamma_{\mathcal G}=\bigl(\sum_{i\in\mathcal G}H_i^\top\Psi_i^{-1}H_i\bigr)^{-1}\sum_{i\in\mathcal G}H_i^\top\Psi_i^{-1}\tilde\beta_i`$ under a flat prior, exists and is unique. Equivalently, the stacked matrix of the $`H_i`$ with $`i\in\mathcal G`$ has full column rank $`p`$. ML implies FD. For a concave $`\ell_i`$, a unique finite maximizer exists exactly when $`\ell_i(\beta_i)\to-\infty`$ as $`\|\beta_i\|\to\infty`$. For a GLM, a group is identified when its within-group design $`(x_{ij})_j`$ has full rank $`q`$ and the data do not push the estimate to infinity: no separation for the logit model, and not all counts zero for the Poisson model. Part (a) then holds automatically for that group, since $`-\nabla^2\ell_i(\beta_i)=\sum_jw_{ij}(\beta_i)x_{ij}x_{ij}^\top`$ with positive weights. Groups outside $`\mathcal G`$ need no condition.

PP needs nothing about the design, and with it every result of the paper is available. FD is what allows a flat or improper prior: combined with strong LB (§2.5, remark 2), for example through a proper ridge model, it keeps the posterior proper and the rate below one when $`\Lambda=0`$ (Lemmas 2.11 and 4.7). ML is the flat-prior route for the original model: it makes the posterior proper and the joint mode exist, and the ridge centred at that mode then keeps the rate below one (Lemma 2.13). FD concerns the population design $`H_i`$, which maps $`\gamma`$ to the mean of $`\beta_i`$. It is distinct from the within-group design $`x_{ij}`$, whose full rank is what makes the ridge curvature $`C_i^Q`$ positive definite for a GLM (Lemma 2.11).

**Notation for group effects.** $`\beta=(\beta_1,\dots,\beta_J)`$ denotes the collection of all group effects. A function with subscript $`i`$, such as $`\ell_i`$ or $`f_i(\cdot\mid\gamma)`$, is a function of group $`i`$'s effect $`\beta_i\in\mathbb R^q`$ alone, and its argument is written $`\beta_i`$. Each $`\ell_i(\beta_i)=\log p(y_i\mid\beta_i)`$ depends on group $`i`$'s own data $`y_i`$, for example $`\sum_j\log p(y_{ij}\mid x_{ij}^\top\beta_i)`$ in a GLM, which is why the curvature bounds below carry the index $`i`$.

**What $`P_0`$ is.** $`P_0`$ is the precision of $`\gamma`$ **given all the group effects**: the precision of the block-2 conditional. It is neither the prior precision $`\Lambda`$ nor the posterior precision of $`\gamma`$, and it does not depend on the data.

### 2.2 Ridge-modified model

The sampler is defined for a family of models indexed by a ridge weight $`\omega`$. The ridge mixes each group log-likelihood with a quadratic approximation of itself. Its purpose is to give the sampler a curvature floor that does not depend on the prior (Lemma 2.9 and Corollary 4.4); its cost, the distance from the true posterior, is treated in §5.

**Definition 2.1 (ridge-modified model).** Fix $`\omega\in[0,1]`$ and reference points $`m_i\in\mathbb R^q`$ at which $`\ell_i`$ is twice differentiable. Let

```math
T_{m_i}(\beta_i)=\ell_i(m_i)+\nabla\ell_i(m_i)^\top(\beta_i-m_i)-\tfrac12(\beta_i-m_i)^\top C_i^Q(\beta_i-m_i),\qquad C_i^Q=-\nabla^2\ell_i(m_i),
```

be the second-order Taylor polynomial of $`\ell_i`$ at $`m_i`$, and let

```math
\ell_i^\omega(\beta_i)=(1-\omega)\,\ell_i(\beta_i)+\omega\,T_{m_i}(\beta_i).
```

The **ridge-modified model** is the model of §2.1 with each $`\ell_i`$ replaced by $`\ell_i^\omega`$. Its joint and marginal posteriors are

```math
\pi^\omega(\gamma,\beta)\propto\phi_p(\gamma;\mu_\gamma,\Lambda^{-1})\prod_i\phi_q(\beta_i;H_i\gamma,\Psi_i)\,e^{\ell_i^\omega(\beta_i)},\qquad\pi^\omega_\gamma(\gamma)=\int\pi^\omega(\gamma,\beta)\,d\beta .
```

*Remarks.*

1. **The original model is the case $`\omega=0`$.** Then $`\ell_i^0=\ell_i`$, the reference points play no role, and $`\pi^0=\pi`$ is the true posterior.
2. **$`\ell_i^\omega`$ is a working log-likelihood, not a model for the data.** It is used only to build the sampler. The distance between $`\pi^\omega_\gamma`$ and the true marginal posterior $`\pi_\gamma`$ is treated in §5.
3. **The reference points are fixed before sampling.** Natural deterministic choices are the $`\beta`$-components of the joint mode of the original model, which exists under PP or ML (Lemma 2.13), as computed by iterated conditional modes; this is the mode-centred ridge model of Definition 2.12, or the conditional modes given $`H_i\gamma^\star`$; with the first choice, the joint mode of the original model is also that of the ridge model (§4.3). When $`\ell_i`$ is concave (Assumption LC, §2.5), $`C_i^Q\succeq0`$; points where $`\ell_i`$ is twice differentiable exist almost everywhere, by Aleksandrov's theorem (Evans and Gariepy 2015, §6.4).
4. **The ridge preserves the score at the reference points.** Since $`\nabla T_{m_i}(m_i)=\nabla\ell_i(m_i)`$, the gradient of $`\ell_i^\omega`$ at $`m_i`$ is that of $`\ell_i`$.

### 2.3 Samplers and total-variation distances

Fix $`\omega\in[0,1]`$ and the reference points of Definition 2.1. One iteration of the two-block Gibbs sampler for $`\pi^\omega`$, the **ridge sampler**, from $`\gamma`$:

1. **(Block 1)** draw $`\beta_i\sim f_i^\omega(\beta_i\mid\gamma)\propto e^{\ell_i^\omega(\beta_i)}\phi_q(\beta_i;H_i\gamma,\Psi_i)`$, independently over $`i`$;
2. **(Block 2)** draw $`\gamma'\sim\mathcal N_p\bigl(P_0^{-1}(\Lambda\mu_\gamma+\sum_iA_i^\top\beta_i),\ P_0^{-1}\bigr)`$.

Block 2 does not involve the likelihood, so it is the same for every $`\omega`$. With $`\omega=0`$ this is the ordinary sampler for the true posterior. If each $`\ell_i`$ is concave, so is each $`\ell_i^\omega`$, and block 1 can be drawn exactly by likelihood-subgradient accept–reject (Nygren and Nygren 2006).

$`K^\omega`$ denotes the kernel of the $`\gamma`$-chain of the ridge sampler. Its stationary law is the marginal posterior $`\pi^\omega_\gamma`$ of the ridge-modified model, and $`K^\omega`$ is reversible with respect to $`\pi^\omega_\gamma`$, with non-negative spectrum (Liu, Wong and Kong 1994). $`\mathcal L^\omega(\gamma^{(k)})`$ is the law of $`\gamma^{(k)}`$ after $`k`$ iterations of the ridge sampler from a fixed start $`\gamma^{(0)}`$.

**Definition 2.2 (total variation).** For probability measures $`\mu,\nu`$ on the same space,

```math
\|\mu-\nu\|_{TV}=\sup_B|\mu(B)-\nu(B)|=\tfrac12\int|f-g|\,d\lambda,
```

where the supremum is over measurable sets and $`f`$, $`g`$ are densities of $`\mu`$, $`\nu`$ with respect to any common dominating measure $`\lambda`$. It lies in $`[0,1]`$, and it bounds the error of every probability, and of every expectation of a function with values in $`[0,1]`$, when $`\nu`$ is used in place of $`\mu`$.

**Three total-variation distances.** The aim is to know how far the output of the ridge sampler is from the **true** marginal posterior $`\pi_\gamma=\pi^0_\gamma`$. That distance splits into two parts, each studied separately.

**(1) Convergence of the ridge sampler to its own stationary law.**

```math
d_k^\omega=\bigl\|\mathcal L^\omega(\gamma^{(k)})-\pi^\omega_\gamma\bigr\|_{TV}.
```

This is a property of the Markov chain only. It is bounded in Sections 3 and 4 (Theorem 3.1(2), Corollaries 4.1 and 4.6), and it decreases geometrically in $`k`$.

**(2) Distance between the ridge-modified and the true posterior.**

```math
b^\omega=\bigl\|\pi^\omega_\gamma-\pi_\gamma\bigr\|_{TV}.
```

This is a property of the two models only, with no sampling involved. It is bounded in §5 (Propositions 5.1 and 5.2), and it is about linear in $`\omega`$ for small $`\omega`$.

**(3) Distance between the ridge sampler's output and the true posterior.**

```math
\bigl\|\mathcal L^\omega(\gamma^{(k)})-\pi_\gamma\bigr\|_{TV}\le d_k^\omega+b^\omega,
```

by the triangle inequality for total variation (Theorem 5.3).

**Why the split matters: choosing $`\omega`$ and the run length before sampling.** The bounds on the first distance are designed to be computed before any sampling. They depend only on the model, the prior and the starting point, and they decrease geometrically in $`k`$ at a known rate. So they determine in advance how many iterations make $`d_k^\omega`$ smaller than a chosen tolerance, without convergence diagnostics.

For the original model, $`\omega=0`$, the second distance is zero and the first and third coincide. But the rate then depends on the prior alone whenever the likelihood's global curvature floor is zero, as it is for the logit and Poisson families (Corollaries 4.2 and 4.3). With a weak prior on $`\gamma`$, that rate is close to one, and the number of iterations the bound requires can be extremely large.

The ridge changes this. A positive $`\omega`$ gives the sampler a positive-definite curvature floor that does not depend on the prior (Lemma 2.9), and with it a rate bounded away from one however weak the prior (Corollary 4.4), so $`d_k^\omega`$ can be made small in a modest number of iterations. The price is the second distance, $`b^\omega`$, which grows with $`\omega`$, roughly linearly when $`\omega`$ is small. The key to generating near samples from the true posterior is therefore to choose $`\omega`$ so that the sum $`d_k^\omega+b^\omega`$ is small for a reasonable number of iterations:

- **$`\omega`$ small enough** that the bias $`b^\omega`$ is below the tolerance;
- **$`\omega`$ large enough** that $`d_k^\omega`$ falls below the tolerance within an affordable run length.

The two choices are made together. The run-length side is fully computable before sampling, from the bounds of Section 4. The bias side is less settled: the bounds of §5 involve moments of the ridge's log-likelihood difference under the true posterior, which have to be approximated in practice, and bounds that avoid them are an open problem (§8). Section 7 gives a simulated illustration.

All three distances are stated for the $`\gamma`$-chain, the block-2 output. For the first distance this is enough for the whole sampler. The next block-1 draw $`\beta^{(k+1)}`$ is generated from $`\gamma^{(k)}`$ by the same conditional $`\prod_if^\omega_i(\cdot\mid\gamma)`$ that links $`\pi^\omega_\gamma`$ to the joint posterior $`\pi^\omega`$. So the joint law of $`(\gamma^{(k)},\beta^{(k+1)})`$ is at distance exactly $`d_k^\omega`$ from $`\pi^\omega`$, and the law of $`\beta^{(k+1)}`$ is at no greater distance from the $`\beta`$-marginal of $`\pi^\omega`$. For the second and third distances, the conditionals of $`\beta`$ differ between the two models. The joint distance $`\|\pi^\omega-\pi\|_{TV}`$, which is at least $`b^\omega`$, is bounded separately in §5.2.

**Convention for §2.4–§4.** The rest of §2 and Sections 3 and 4 concern the first distance only, for one fixed $`\omega`$. They are written for a generic group log-likelihood $`\ell_i`$, with conditionals $`f_i(\cdot\mid\gamma)`$, kernel $`K`$, stationary law $`\pi_\gamma`$ and law $`\mathcal L(\gamma^{(k)})`$ after $`k`$ steps. They apply to the ridge sampler by reading $`\ell_i^\omega`$, $`f_i^\omega`$, $`K^\omega`$, $`\pi^\omega_\gamma`$ and $`\mathcal L^\omega(\gamma^{(k)})`$ throughout. Lemma 2.9 shows that the assumptions of §2.5 carry over, with a larger curvature floor. Section 5 is where the true and modified posteriors appear together, and there they are written $`\pi`$ and $`\pi^\omega`$.

### 2.4 Norms, couplings and rates

**Notation.** For a symmetric $`M\succ0`$, $`\|v\|_M=(v^\top Mv)^{1/2}`$. $`\preceq`$ is the Loewner order. $`\varphi`$ and $`\Phi`$ are the standard normal density and distribution function. $`\mathcal L(X)`$ is the law of a random variable $`X`$.

**Definition 2.3 (the $`P_0`$-norm and other distances).**

**(1) The $`P_0`$-norm.** $`\|v\|_{P_0}=(v^\top P_0v)^{1/2}`$ for $`v\in\mathbb R^p`$. All distances between values of $`\gamma`$ are measured in this norm. Since the block-2 conditional has covariance $`P_0^{-1}`$, a $`P_0`$-distance of one is one standard deviation of the block-2 noise.

**(2) Kullback–Leibler divergence.** $`\mathrm{KL}(\mu\|\nu)=\int\log(d\mu/d\nu)\,d\mu`$ if $`\mu\ll\nu`$, and $`+\infty`$ otherwise.

**(3) Wasserstein distances.** For $`r\in\{1,2\}`$ and a norm $`\|\cdot\|_M`$,

```math
W_{r,M}(\mu,\nu)=\inf\Bigl\{\bigl(E\|X-Y\|_M^r\bigr)^{1/r}:\ (X,Y)\text{ a coupling of }\mu\text{ and }\nu\Bigr\}.
```

$`W_1`$ without a subscript uses $`\|\cdot\|_{P_0}`$. Since $`(E\|Z\|)^2\le E\|Z\|^2`$, $`W_{1,M}\le W_{2,M}`$.

**Definition 2.4 (couplings).**

1. A **coupling** of probability measures $`\mu`$ and $`\nu`$ is a pair of random variables $`(X,Y)`$ on a common probability space with $`X\sim\mu`$ and $`Y\sim\nu`$; equivalently, a joint law with marginals $`\mu`$ and $`\nu`$. Couplings always exist (take $`X`$ and $`Y`$ independent), and a coupling that attains the infimum in Definition 2.2(4) is **optimal**.
2. A **Markovian coupling** of the $`\gamma`$-chain is a Markov kernel $`\bar K`$ on pairs such that, for every $`(x,y)`$, $`\bar K((x,y),\cdot)`$ is a coupling of $`K(x,\cdot)`$ and $`K(y,\cdot)`$. A chain $`(\gamma^{(k)},\tilde\gamma^{(k)})`$ run with $`\bar K`$ has each coordinate distributed as the $`\gamma`$-chain. In this paper the coupling is built from one iteration of the sampler: block 1 is coupled group by group, and block 2 uses the same normal noise in both copies.
3. A **stationary copy** is the second coordinate started at $`\tilde\gamma^{(0)}\sim\pi_\gamma`$, independently of $`\gamma^{(0)}`$. Since $`\pi_\gamma`$ is invariant for $`K`$, $`\tilde\gamma^{(k)}\sim\pi_\gamma`$ for every $`k`$, even though $`\pi_\gamma`$ is not known in closed form.

**Definition 2.5 ($`L^2`$ rate).** Let $`L^2_0(\pi_\gamma)`$ be the square-integrable functions with $`E_{\pi_\gamma}f=0`$, and $`(Kf)(\gamma)=E[f(\gamma')\mid\gamma]`$. The **$`L^2`$ rate** is the spectral radius of $`K`$ on $`L^2_0(\pi_\gamma)`$:

```math
\rho_\star=\sup_{f\in L^2_0(\pi_\gamma),\,f\ne0}\frac{\|Kf\|_{L^2(\pi_\gamma)}}{\|f\|_{L^2(\pi_\gamma)}}.
```

Because $`K`$ is self-adjoint with non-negative spectrum (§2.3), $`\rho_\star`$ is also the largest lag-one autocorrelation of any $`f(\gamma)`$ under stationarity, and $`\|K^kf\|\le\rho_\star^k\|f\|`$.

**Definition 2.6 (strong log-concavity).** For a symmetric $`K\succ0`$, a density $`e^{-U}`$ on $`\mathbb R^d`$ is **$`K`$-strongly log-concave** if $`U`$ is convex and $`x\mapsto U(x)-\tfrac12\|x\|_K^2`$ is convex. No differentiability is required. In the notation of Saumard and Wellner (2014, Definition 2.9), these are exactly the densities $`p=g\,\varphi_{\Sigma}(\cdot-\mu)`$ with $`g`$ log-concave and $`\Sigma=K^{-1}`$, the class $`\mathrm{SLC}_2(\mu,\Sigma,d)`$. If $`U`$ has a locally Lipschitz gradient, $`K`$-strong log-concavity is equivalent to $`\nabla^2U\succeq K`$ almost everywhere, since the a.e. Hessian of a $`C^{1,1}_{\rm loc}`$ function is its distributional Hessian.

### 2.5 Assumptions

There are three main assumptions, LC, LB and UB, and one optional smoothness condition, TD, all on the group log-likelihoods $`\ell_i`$. TD goes beyond the other three and is used in a single result. The population layer is Gaussian throughout.

**Assumption LC (log-concave likelihood).** Each $`\ell_i:\mathbb R^q\to\mathbb R`$ is finite and concave. No differentiability is assumed.

**Definition 2.7 (curvature floor and ceiling).** A symmetric matrix $`C\succeq0`$ is a **curvature floor** for $`\ell_i`$ if

```math
\beta_i\mapsto\ell_i(\beta_i)+\tfrac12\beta_i^\top C\beta_i\qquad\text{is concave on }\mathbb R^q,
```

and a **curvature ceiling** for $`\ell_i`$ if the same function is convex on $`\mathbb R^q`$. When $`\ell_i`$ has a locally Lipschitz gradient, as every likelihood in §6 does, these mean $`-\nabla^2\ell_i(\beta_i)\succeq C`$, respectively $`-\nabla^2\ell_i(\beta_i)\preceq C`$, for almost every $`\beta_i`$, since the a.e. Hessian of such a function is its distributional Hessian (Definition 2.6). So a floor is a matrix the curvature of $`-\ell_i`$ never drops below, and a ceiling is one it never exceeds.

*Properties.* Any symmetric $`0\preceq C'\preceq C`$ is a floor if $`C`$ is, and any $`C'\succeq C`$ is a ceiling if $`C`$ is. Under Assumption LC, $`C=0`$ is always a floor. For scalar $`\beta_i`$ and twice-differentiable $`\ell_i`$, the largest floor is $`c_{i,\min}=\inf_{\beta_i}\bigl(-\ell_i''(\beta_i)\bigr)`$ and the smallest ceiling is $`\sup_{\beta_i}\bigl(-\ell_i''(\beta_i)\bigr)`$. For vector $`\beta_i`$ the Loewner order is only partial, and there need not be a largest floor; one valid choice is $`\inf_{\beta_i}\lambda_{\min}\bigl(-\nabla^2\ell_i(\beta_i)\bigr)\,I_q`$.

**Assumption LB (lower curvature bound).** For each $`i`$, $`C_{i,\min}`$ is a curvature floor for $`\ell_i`$ (Definition 2.7).

**Assumption UB (upper curvature bound).** For each $`i`$, $`C_{i,\max}`$ is a curvature ceiling for $`\ell_i`$ (Definition 2.7), with finite entries and $`C_{i,\max}\succeq C_{i,\min}`$.

**Assumption TD (bounded third derivative; optional).** For each $`i`$, $`\ell_i`$ is three times continuously differentiable on $`\mathbb R^q`$, and

```math
T_i=\sup_{\beta_i\in\mathbb R^q}\ \sup_{\|u\|=\|v\|=1}\bigl|D^3\ell_i(\beta_i)[u,u,v]\bigr|<\infty ,
```

with Euclidean norms.

All results hold for every valid choice of the floors and ceilings. They are sharpest for the largest floors and the smallest ceilings: the upper rate bound $`\rho_{\rm hi}`$ of §2.6 decreases as the floors increase, and the lower rate bound $`\rho_{\rm lo}`$ increases as the ceilings decrease.

*Remarks.*

1. **LC is the substantive assumption.** It makes each block-1 conditional log-concave. Since $`e^{\ell_i}`$ is bounded by the exponential of an affine function, it also makes every conditional and the posterior proper. LC allows kinks, as in Laplace-type or check-loss likelihoods; Theorem 3.1(1)–(3) cover these.
2. **LB is a choice of floor, not an extra restriction.** Under LC, Assumption LB always holds with $`C_{i,\min}=0`$. Taking a positive floor is a quantitative strengthening; we call LB with every $`C_{i,\min}\succ0`$ **strong LB**. It holds for some likelihoods (Gaussian ones, and the ridge-modified likelihoods of Lemma 2.9 when every $`C_i^Q\succ0`$) and not for others (logit and Poisson have global floor $`0`$). LB is stated without derivatives, and the proofs use it only through strong log-concavity (Lemma A.5), which needs none. For a concave $`\ell_i`$ with kinks, the almost-everywhere Hessian bound also implies LB, since kinks only add curvature of the right sign. This follows from Aleksandrov's theorem and the measure-valued Hessian of convex functions (Evans and Gariepy 2015, §6.3–6.4). It is not used in the proofs.
3. **UB is optional.** It is used only for the lower bound on the rate and for a few sharpenings, listed in Appendix B.1. It fails for the Poisson likelihood, whose curvature $`n_ie^{\beta_i}`$ is unbounded. When UB is not assumed, set $`C_{i,\max}=\infty`$ formally, so that $`(K_i^{\rm hi})^{-1}=0`$ in what follows.
4. **UB must be stated without derivatives.** An almost-everywhere bound $`-\nabla^2\ell_i\preceq C_{i,\max}`$ cannot see kinks, and it is too weak for the results that use UB. For example, take $`q=1`$ and $`\ell_i(\beta_i)=-|\beta_i|`$. Then $`\ell_i''=0`$ except at $`0`$, so the a.e. bound holds with $`C_{i,\max}=0`$, and Lemma A.6(2) would claim $`\mathrm{Var}(\beta_i\mid\gamma)\ge\Psi_i`$, which is false. Take $`H_i\gamma=0`$, so that the conditional is $`\propto e^{-U}`$ with $`U(\beta_i)=|\beta_i|+\beta_i^2/(2\Psi_i)`$, symmetric about $`0`$. Lemma A.2(i) with $`c=0`$ gives $`E[U'(\beta_i)\beta_i]=1`$, that is, $`E|\beta_i|+E\beta_i^2/\Psi_i=1`$. So $`\mathrm{Var}(\beta_i\mid\gamma)=\Psi_i(1-E|\beta_i|)<\Psi_i`$. By contrast, $`-|\beta_i|`$ has no finite curvature ceiling in the sense of Definition 2.7.
5. **Floors for the ridge-modified likelihood are available in closed form.** For the ridge sampler, the assumptions are applied to $`\ell_i^\omega`$ (convention in §2.3). Under LC, $`\ell_i^\omega`$ has the curvature floor $`C^\omega_{i,\min}=(1-\omega)C_{i,\min}+\omega C_i^Q\succeq\omega C_i^Q`$, where $`C_i^Q=-\nabla^2\ell_i(m_i)`$ is the curvature at the reference point of Definition 2.1 and $`C_{i,\min}`$ is any floor for $`\ell_i`$ itself (Lemma 2.9). For logit and Poisson, whose own floor is $`0`$, this is $`C^\omega_{i,\min}=\omega C_i^Q`$. So the floor in Assumption LB is tied directly to the matrix $`C_i^Q`$ of the ridge construction, scaled by $`\omega`$. The full $`C_i^Q`$ is a floor only when $`\omega=1`$: it is the curvature at one point, and for $`\omega<1`$ the term $`(1-\omega)\ell_i`$ can be flatter elsewhere. If $`\ell_i`$ also has a ceiling $`C_{i,\max}`$, then $`(1-\omega)C_{i,\max}+\omega C_i^Q`$ is a ceiling for $`\ell_i^\omega`$.
6. **TD is a condition on derivatives beyond LC, LB and UB.** It is used only in Proposition 4.9(b), and hence in one of the admissible choices in Corollaries 4.10 and 4.11; no other result uses it. TD and UB are independent: neither implies the other. The logit likelihood satisfies TD, with $`T_i=n_i/(6\sqrt3)`$ for scalar $`\beta_i`$, since $`|\ell_i'''|=n_i|w(\beta_i)(1-2p(\beta_i))|\le n_i/(6\sqrt3)`$; the ridge multiplies this by $`1-\omega`$, because $`T_{m_i}`$ is quadratic. The Poisson likelihood does not satisfy TD, since $`\ell_i'''=-n_ie^{\beta_i}`$ is unbounded.

**Lemma 2.8 (smoothness from UB).** Under LC and UB, each $`\ell_i`$ is differentiable, $`\nabla\ell_i`$ is globally Lipschitz with constant $`\lambda_{\max}(C_{i,\max})`$, and $`-\nabla^2\ell_i\preceq C_{i,\max}`$ almost everywhere. The proof is in §A.5.

**Lemma 2.9 (curvature bounds for the ridge-modified likelihood).** Let $`\omega\in[0,1]`$, and let $`\ell_i^\omega`$, $`T_{m_i}`$ and $`C_i^Q`$ be as in Definition 2.1. Suppose $`\ell_i`$ satisfies Assumption LC and has a curvature floor $`C_{i,\min}`$ (possibly $`0`$). Then:

**(1)** $`\ell_i^\omega`$ satisfies LC and has the curvature floor $`C^\omega_{i,\min}=(1-\omega)C_{i,\min}+\omega C_i^Q\succeq\omega C_i^Q`$;

**(2)** if $`C_{i,\max}`$ is a curvature ceiling for $`\ell_i`$, then $`C^\omega_{i,\max}=(1-\omega)C_{i,\max}+\omega C_i^Q`$ is a curvature ceiling for $`\ell_i^\omega`$.

So Theorem 3.1(1)–(3) apply to the ridge sampler with $`\rho_{\rm hi}\le\rho^{\rm G}(\omega C^Q)`$, whether or not $`\ell_i`$ has a finite ceiling. The proof is in §A.5.

In words: LB says that each group's likelihood carries at least the information of a Gaussian observation with precision $`C_{i,\min}`$, and UB that it carries at most that of one with precision $`C_{i,\max}`$.

Appendix B.1 lists, for every result, which of the three assumptions it uses.

### 2.6 Rate quantities and the admissible set

**Definition 2.10 (Gaussian rate quantities).** For a collection $`C=(C_i)`$ of positive semidefinite matrices, let

```math
\tilde A(C)=P_0^{-1/2}\Bigl[\sum_iA_i^\top\bigl(C_i+\Psi_i^{-1}\bigr)^{-1}A_i\Bigr]P_0^{-1/2},\qquad\rho^{\rm G}(C)=\lambda_{\max}\bigl(\tilde A(C)\bigr).
```

$`\rho^{\rm G}(C)`$ is the exact $`L^2`$ convergence rate of the two-block sampler in the **Gaussian** hierarchical model with group likelihoods $`\mathcal N(\beta_i;\cdot,C_i^{-1})`$, that is, group-likelihood precision $`C_i`$. With $`C_{\min}`$ from Assumption LB, write

```math
\rho_{\rm hi}=\rho^{\rm G}(C_{\min}),\qquad K_i^{\rm lo}=C_{i,\min}+\Psi_i^{-1}.
```

With $`C_{\max}`$ from Assumption UB, when it is assumed, write

```math
\rho_{\rm lo}=\lambda_{\min}\bigl(\tilde A(C_{\max})\bigr),\qquad K_i^{\rm hi}=C_{i,\max}+\Psi_i^{-1}.
```

Without UB, $`\rho_{\rm lo}=0`$ and $`(K_i^{\rm hi})^{-1}=0`$ by the convention of Remark 3 in §2.5.
For scalar $`\gamma`$ and $`\beta_i`$,

```math
\rho_{\rm hi}=\frac1{P_0}\sum_i\frac{H_i^2}{\Psi_i(1+c_{i,\min}\Psi_i)}.
```

**Condition R (rate below one).** $`\rho_{\rm hi}<1`$.

Under LC and LB, $`\rho_{\rm hi}\le1`$ always, so Condition R excludes only the boundary case. Every bound below that contains the factor $`1/(1-\rho_{\rm hi})`$, or the matrix $`(1-\rho_{\rm hi})P_0`$, needs it; without it those bounds are vacuous. Condition R is stated in terms of $`\rho_{\rm hi}`$ because that is how the proofs use it. The next lemma says which models satisfy it.

**Lemma 2.11 (when Condition R holds).** Suppose Assumptions LC and LB hold. Then Condition R holds if and only if

```math
\ker\Lambda\ \cap\ \bigcap_i\ker\bigl(C_{i,\min}H_i\bigr)=\{0\},
```

that is, every direction $`v`$ of $`\gamma`$ is informed either by the prior ($`\Lambda v\ne0`$) or by at least one group whose curvature floor is positive in the corresponding direction ($`C_{i,\min}H_iv\ne0`$). In particular, Condition R holds in each of the following cases:

**(1) Proper prior (Assumption PP).** $`\Lambda\succ0`$, with any floors, including $`0`$. Then $`\rho_{\rm hi}\le\rho^{\rm G}(0)=1-\lambda_{\min}(P_0^{-1/2}\Lambda P_0^{-1/2})`$ (Corollary 4.2).

**(2) Strong LB: positive-definite floors.** Every $`C_{i,\min}\succ0`$, with any prior for which $`P_0\succ0`$; in particular with a flat prior, $`\Lambda=0`$, under Assumption FD. This is Assumption LB in its strong form (§2.5, remark 2). The standard way to obtain it is a proper ridge model: for the ridge-modified likelihood it holds whenever $`\omega>0`$ and every $`C_i^Q\succ0`$, since then $`C^\omega_{i,\min}\succeq\omega C_i^Q\succ0`$ (Lemma 2.9). Then $`\rho_{\rm hi}\le1/(1+\kappa)`$ with $`\kappa`$ as in Corollary 4.4.

**(3) Prior and floors jointly.** Neither of the above, but the displayed condition holds: for example, a prior that is proper only in some directions of $`\gamma`$, with positive floors informing the others.

The proof is in §A.5. Cases (1) and (2) are the ones used in practice. In the notation of §2.1, case (1) is Assumption PP, and case (2) with a flat prior is strong LB with Assumption FD. For a GLM, $`C_i^Q=\sum_jw_{ij}x_{ij}x_{ij}^\top`$ with positive weights $`w_{ij}`$, so $`C_i^Q\succ0`$ exactly when group $`i`$'s within-group design $`(x_{ij})_j`$ has full rank $`q`$.

**Definition 2.12 (mode-centred ridge model).** Fix $`\Lambda\succeq0`$, and suppose the posterior of the original model with prior precision $`\Lambda`$ is proper and has a unique joint mode $`(\hat\gamma_\Lambda,\hat\beta_\Lambda)`$. For $`\omega\in[0,1]`$, the **mode-centred ridge model** is the ridge-modified model of Definition 2.1 with reference points $`m_i=\hat\beta_{\Lambda,i}`$, the group components of the joint mode. Its reference curvatures are $`C_i^Q(\Lambda)=-\nabla^2\ell_i(\hat\beta_{\Lambda,i})`$, and we write
```math
\kappa_Q(\Lambda)=\min_i\lambda_{\min}\bigl(\Psi_i^{1/2}C_i^Q(\Lambda)\Psi_i^{1/2}\bigr).
```
The reference points are deterministic functions of the data and the prior, computed before sampling, for example by iterated conditional modes. With $`\omega=0`$ the model is the original one.

**Lemma 2.13 (existence of the mode-centred ridge model, including the flat-prior limit).** Suppose Assumptions LC and ML hold, that each $`\ell_i`$ is twice continuously differentiable, and that each $`\ell_i`$ is bounded above (as every log-likelihood of discrete data is, being the log of a probability). For a GLM, ML means: enough identified groups, with a conditional MLE, to determine the population parameters. Then:

**(1) Existence for every prior, including the flat one.** For every $`\Lambda\succeq0`$, including $`\Lambda=0`$, the posterior of the original model is proper and has a unique joint mode $`(\hat\gamma_\Lambda,\hat\beta_\Lambda)`$. Every component is finite, including $`\hat\beta_{\Lambda,i}`$ for groups outside $`\mathcal G`$, whose own likelihood has no finite maximizer: the Gaussian term $`\phi_q(\beta_i;H_i\gamma,\Psi_i)`$ holds them at a finite point. So the mode-centred ridge model of Definition 2.12 is well defined for every $`\Lambda\succeq0`$ and every $`\omega\in[0,1]`$.

**(2) Continuity as the prior vanishes.** As $`\Lambda\to0`$ through positive semidefinite matrices, $`(\hat\gamma_\Lambda,\hat\beta_\Lambda)\to(\hat\gamma_0,\hat\beta_0)`$, the joint mode under the flat prior, and $`C_i^Q(\Lambda)\to C_i^Q(0)`$ for every $`i`$. So the mode-centred ridge model under a weak prior converges to the mode-centred ridge model under the flat prior.

**(3) A rate bounded away from one.** Let $`\kappa_{\mathcal G}(\Lambda)=\min_{i\in\mathcal G}\lambda_{\min}\bigl(\Psi_i^{1/2}C_i^Q(\Lambda)\Psi_i^{1/2}\bigr)`$, which is positive by ML(a). For every $`\omega\in(0,1]`$, the mode-centred ridge model has curvature floors $`C^\omega_{i,\min}\succeq\omega C_i^Q(\Lambda)`$, positive definite for $`i\in\mathcal G`$, and it satisfies Condition R, with
```math
\rho_{\rm hi}\le1-\lambda_{\min}\Bigl(P_0^{-1/2}\Bigl[\Lambda+\frac{\omega\kappa_{\mathcal G}(\Lambda)}{1+\omega\kappa_{\mathcal G}(\Lambda)}\sum_{i\in\mathcal G}H_i^\top\Psi_i^{-1}H_i\Bigr]P_0^{-1/2}\Bigr)<1 .
```
$`(\hat\gamma_\Lambda,\hat\beta_\Lambda)`$ is also its joint mode. By part (2), $`\kappa_{\mathcal G}(\Lambda)\ge\tfrac12\kappa_{\mathcal G}(0)>0`$ for $`\Lambda`$ near $`0`$, so the bound stays below one uniformly as the prior vanishes. Outside $`\mathcal G`$, the ridge component is positive definite as well whenever the group's curvature is: for a GLM, $`C_i^Q(\Lambda)=\sum_jw_{ij}(\hat\beta_{\Lambda,i})x_{ij}x_{ij}^\top`$ is evaluated at the finite point $`\hat\beta_{\Lambda,i}`$, so it is positive definite exactly when group $`i`$'s within-group design has full rank, even if the group's own MLE does not exist (separation in a binomial model, or all counts zero in a Poisson model). If every group has $`C_i^Q(\Lambda)\succ0`$, for a GLM whenever every within-group design has full rank, the model satisfies strong LB, and Corollary 4.4 gives the simpler bound $`\rho_{\rm hi}\le1/(1+\omega\kappa_Q(\Lambda))`$.

So with a weak or flat prior, ML gives a mode-centred ridge sampler whose run length stays finite as $`\Lambda\to0`$ (Theorem 3.1 and Section 4), started at a point both models share, and whose bias is measured against a proper true posterior (Section 5). In summary, ML guarantees two things. The joint mode exists, with every group's component finite, identified or not. And every identified group's ridge component $`\omega C_i^Q`$ is positive definite, which alone keeps the rate below one; the other groups add positive-definite ridge components whenever their within-group designs have full rank, whatever their data. The proof is in §A.5.

**Definition 2.14 (admissible reference set; under LC, LB and Condition R).** With $`\bar\gamma`$ and $`\gamma^\star`$ the mean and mode of $`\pi_\gamma`$,

```math
\mathcal C=\Bigl\{c\in\mathbb R^p:\ E_{\pi_\gamma}\|\tilde\gamma-c\|^2_{P_0}\le\frac p{1-\rho_{\rm hi}}\Bigr\}=\Bigl\{c:\ \|c-\bar\gamma\|^2_{P_0}\le\frac p{1-\rho_{\rm hi}}-\mathrm{tr}\bigl(P_0\mathrm{Cov}_{\pi_\gamma}\bigr)\Bigr\}.
```

It is a closed ellipsoid in the $`P_0`$-metric, centered at the posterior mean, and it contains the segment $`[\gamma^\star,\bar\gamma]`$ (Lemma A.8).


---

## 3. Main theorem

**Theorem 3.1.** Suppose Assumptions LC and LB hold. Then part (1) holds. If, in addition, Condition R holds, parts (2) and (3) hold. If Assumption UB also holds, part (4) holds.

**(1) Contraction.** There is a Markovian coupling (Definition 2.4) of one iteration from $`\gamma`$ and from $`\tilde\gamma`$ with

```math
E\|\gamma'-\tilde\gamma'\|^2_{P_0}\le\rho_{\rm hi}^2\,\|\gamma-\tilde\gamma\|^2_{P_0}\qquad\text{for all }\gamma,\tilde\gamma .
```

If every $`A_i`$ has rank one, which is automatic when $`p=1`$ or $`q=1`$, the contraction holds pathwise: $`\|\gamma'-\tilde\gamma'\|_{P_0}\le\rho_{\rm hi}\|\gamma-\tilde\gamma\|_{P_0}`$.

**(2) Total variation (needs Condition R).** For every fixed start $`\gamma^{(0)}`$, every $`k\ge1`$ and every $`c\in\mathcal C`$ (Definition 2.14),

```math
\bigl\|\mathcal L(\gamma^{(k)})-\pi_\gamma\bigr\|_{TV}\le\frac{\rho_{\rm hi}^{\,k}}{\sqrt{2\pi}}\,D,\qquad D=\|\gamma^{(0)}-c\|_{P_0}+\sqrt{\frac p{1-\rho_{\rm hi}}} .
```

The same bound holds for the joint law of $`(\gamma^{(k)},\beta^{(k+1)})`$. In bounded form, the right side may be replaced by $`2\Phi\bigl(\tfrac12\rho_{\rm hi}^kD\bigr)-1`$.

**(3) Upper bound on the $`L^2`$ rate (needs Condition R).** $`\rho_\star\le\rho_{\rm hi}`$ (Definition 2.5).


**(4) Lower bound on the $`L^2`$ rate (needs UB).** $`\rho_\star\ge\rho_{\rm lo}`$, so that $`\rho_{\rm lo}\le\rho_\star\le\rho_{\rm hi}`$.

Since LB always holds with $`C_{i,\min}=0`$ under LC, part (1) applies to every model satisfying LC, and parts (2) and (3) to every such model satisfying Assumption PP, with $`\rho_{\rm hi}\le\rho^{\rm G}(0)<1`$ (Corollary 4.2). Without Condition R, part (3) is trivially true and the bound in part (2) is infinite. Part (4) is the only part that uses an upper bound on the curvature. Appendix B.2 shows, for each part, which lemmas and assumptions it rests on.

*Proof.* See Appendix A.6. $`\square`$

**Roadmap of the proof of parts (1) and (2).** Part (2), the total-variation bound, is the main result: it is what turns into a run length (Corollary 4.1). Its proof rests on part (1), and the chart below shows both. An arrow from A to B means that the proof of B uses A. The boxes group the lemmas by the subsection of Appendix A that contains them. Charts for all four parts are in Appendix B.2.

```mermaid
flowchart TD
  CR["Condition R<br/>ρ_hi < 1"]:::asm
  subgraph AS["Assumptions (§2.5)"]
    LC["LC<br/>log-concave likelihood"]:::asm
    LB["LB<br/>curvature floor"]:::asm
  end
  subgraph EX["External results (Appendix D)"]
    SW["Saumard–Wellner (2014)<br/>Theorem 3.8"]:::ext
    BL["Bobkov–Ledoux (2000)<br/>Proposition 4.2"]:::ext
    VI["Villani (2009)<br/>Theorem 4.1, Corollary 5.22"]:::ext
  end
  subgraph S1["§A.1 Strongly log-concave densities"]
    L1["Lemma A.1<br/>one-dimensional projections"]
    L2["Lemma A.2<br/>moments; Cov ⪯ K⁻¹"]
    L3["Lemma A.3<br/>quantile Lipschitz bound"]
    L4["Lemma A.4<br/>tilts in W₂"]
  end
  subgraph S2["§A.2 Block-1 conditionals"]
    L5["Lemma A.5<br/>tilt representation"]
    L6["Lemma A.6(1)<br/>Cov upper bound"]
  end
  subgraph S3["§A.3 Marginal posterior of γ"]
    L7a["Lemma A.7(1)<br/>Tweedie identities"]
    L7b["Lemma A.7(2)<br/>curvature floor of π_γ"]
    L8["Lemma A.8<br/>mode–mean segment in 𝒞"]
  end
  subgraph S4["§A.4 From contraction to total variation"]
    L9["Lemma A.9<br/>Gaussian smoothing; convexity of TV"]
  end
  D11["Definition 2.14<br/>admissible set 𝒞"]
  T1["Theorem 3.1(1)<br/>contraction at rate ρ_hi"]:::thm
  T2["Theorem 3.1(2)<br/>total-variation bound"]:::thm
  LC --> L5
  LB --> L5
  SW --> L1
  L1 --> L2
  L2 --> L4
  BL --> L4
  VI --> L4
  L5 --> T1
  L1 -->|rank-one coupling| T1
  L3 -->|rank-one coupling| T1
  L4 -->|general coupling| T1
  T1 -->|iterate k steps| T2
  L9 -->|last Gaussian step| T2
  D11 -->|initial distance| T2
  LC --> L7a
  L5 --> L6
  L2 --> L6
  L7a --> L7b
  L6 --> L7b
  L7b --> L8
  L2 --> L8
  L8 -.->|mode and mean lie in 𝒞| T2
  CR --> T2
  classDef asm fill:#FAECE7,stroke:#993C1D,color:#712B13
  classDef ext fill:#F1EFE8,stroke:#5F5E5A,color:#444441
  classDef thm fill:#EEEDFE,stroke:#534AB7,color:#3C3489
```

The proof has five components, each carried out in one place.

**(1) Each block-1 conditional is a tilt of a strongly log-concave base (§A.2).** Lemma A.5 writes $`f_i(\beta_i\mid\gamma)\propto\exp\{\theta_i^\top\beta_i-V_i(\beta_i)\}`$ with $`\theta_i=A_i\gamma`$, and LB makes $`V_i`$ strongly convex with parameter $`K_i^{\rm lo}=C_{i,\min}+\Psi_i^{-1}`$. This is the only place the assumptions enter.

**(2) A tilt moves the conditional by at most the Gaussian amount (§A.1).** When $`\gamma`$ moves, $`\theta_i`$ moves linearly, and the conditional moves by at most $`(K_i^{\rm lo})^{-1}`$ per unit of tilt. For rank-one $`A_i`$ this is a quantile bound (Lemmas A.1 and A.3); in general it is a $`W_2`$ bound with a measurable optimal coupling (Lemma A.4, from Lemma A.2 and the cited transport results).

**(3) One iteration contracts at rate $`\rho_{\rm hi}`$ (§A.6, part (1)).** Block 2 is Gaussian with a mean linear in the $`\beta_i`$, so coupling it with common noise passes the block-1 displacement through the matrix whose largest eigenvalue defines $`\rho_{\rm hi}`$. A weighted Cauchy–Schwarz step gives $`E\|\Delta\gamma'\|^2_{P_0}\le\rho_{\rm hi}^2\|\Delta\gamma\|^2_{P_0}`$ for every pair of states.

**(4) Contraction becomes total variation through the last Gaussian step (§A.4 and §A.6, part (2)).** The chain is coupled with a stationary copy, and the contraction is iterated $`k`$ times. Given everything before the final block-2 draw, both copies are normal with covariance $`P_0^{-1}`$, so their total-variation distance is an explicit function of the distance between their means (Lemma A.9).

**(5) The initial distance to a stationary draw is bounded without knowing $`\pi_\gamma`$ (§A.3).** The admissible set $`\mathcal C`$ (Definition 2.14) is defined by the expected squared distance to a stationary draw. Lemma A.8 shows that the posterior mode, the mean and the segment between them lie in it, using the curvature floor of $`\pi_\gamma`$ (Lemma A.7(2)).

---

## 4. Corollaries

Each result below states its hypotheses. Assumptions LC and LB are used throughout. Condition R (§2.6) is needed wherever $`1-\rho_{\rm hi}`$ appears; by Lemma 2.11 it holds under a proper prior, under strong LB (for example a proper ridge model), or under a joint condition on both. Two conditions beyond these are each used in one branch: UB in Proposition 4.9(a) and Corollary 4.11, and TD in Proposition 4.9(b). Lemma 4.7 adds Assumption PP, strong LB with FD, or ML (Lemma 2.13), to guarantee that the joint mode exists.

### 4.1 Starts in the admissible set

**Corollary 4.1 (start in the admissible set; run length).** Suppose Assumptions LC and LB and Condition R hold.

**(1)** For any start, the bound of Theorem 3.1(2) holds with $`\|\gamma^{(0)}-c\|_{P_0}`$ replaced by $`\mathrm{dist}_{P_0}(\gamma^{(0)},\mathcal C)`$.

**(2)** If $`\gamma^{(0)}\in\mathcal C`$, in particular if $`\gamma^{(0)}`$ is the posterior mode, the posterior mean, or any point between them,

```math
\bigl\|\mathcal L(\gamma^{(k)})-\pi_\gamma\bigr\|_{TV}\le\rho_{\rm hi}^{\,k}\sqrt{\frac p{2\pi(1-\rho_{\rm hi})}}\qquad(k\ge1).
```

**(3)** From such a start, the TV distance is at most $`\tau`$ once

```math
k\ge\max\Bigl\{1,\Bigl\lceil\frac{\log\bigl(\sqrt{p/(1-\rho_{\rm hi})}/z_\tau\bigr)}{\log(1/\rho_{\rm hi})}\Bigr\rceil\Bigr\},\qquad z_\tau=2\Phi^{-1}\Bigl(\frac{1+\tau}2\Bigr).
```

*Proof.* See Appendix A.7. $`\square`$

*Remark.* The bound's value is the same for every start in $`\mathcal C`$. This reflects the worst-case spread $`p/(1-\rho_{\rm hi})`$ used in the bound, not the chain. The sharper quantity $`E\|\gamma^{(0)}-\tilde\gamma\|_{P_0}`$ distinguishes starts: it is smaller at the posterior mean than at the mode when $`\pi_\gamma`$ is skewed.

**What establishes part 2 at the posterior mode and mean.** Parts 1 and 3 are immediate: part 1 minimizes the bound of Theorem 3.1(2) over $`c\in\mathcal C`$, and part 3 solves the bounded form for $`k`$. Part 2 is also immediate once $`\gamma^{(0)}\in\mathcal C`$: take $`c=\gamma^{(0)}`$. The substantive step is showing that the posterior mode $`\gamma^\star`$, the mean $`\bar\gamma`$ and the segment between them lie in $`\mathcal C`$, which is Lemma A.8. The chart shows what that lemma rests on.

```mermaid
flowchart TD
  CR["Condition R<br/>ρ_hi < 1"]:::asm
  LC["Assumption LC<br/>log-concave likelihood"]:::asm
  LB["Assumption LB<br/>curvature floor"]:::asm
  SW["Saumard–Wellner (2014)<br/>Theorem 3.8"]:::ext
  L1["Lemma A.1<br/>one-dimensional projections"]
  L2i["Lemma A.2(i)<br/>integration by parts"]
  L2ii["Lemma A.2(ii)<br/>second moment about the mode ≤ dimension"]
  L2iii["Lemma A.2(iii)<br/>Cov ⪯ K⁻¹"]
  L5["Lemma A.5<br/>block-1 conditionals are tilts"]
  L6["Lemma A.6(1)<br/>Cov(β_i | γ) ⪯ (K_i^lo)⁻¹"]
  L7a["Lemma A.7(1)<br/>−∇² log π_γ = P₀ − R(γ)"]
  L7b["Lemma A.7(2)<br/>π_γ is (1−ρ_hi)P₀-strongly log-concave"]
  L8["Lemma A.8<br/>mode, mean and segment lie in 𝒞"]
  D11["Definition 2.14<br/>admissible set 𝒞"]
  T2["Theorem 3.1(2)<br/>with c = γ⁽⁰⁾"]:::thm
  C41["Corollary 4.1(2)<br/>start at the mode or mean"]:::thm
  LC --> L5
  LB --> L5
  SW --> L1
  L1 --> L2iii
  L2i --> L2ii
  L2ii --> L2iii
  L5 --> L6
  L2iii --> L6
  LC --> L7a
  L7a --> L7b
  L6 --> L7b
  L7b --> L8
  L2ii -->|applied to π_γ| L8
  D11 --> L8
  L8 --> C41
  T2 --> C41
  CR --> L8
  classDef asm fill:#FAECE7,stroke:#993C1D,color:#712B13
  classDef ext fill:#F1EFE8,stroke:#5F5E5A,color:#444441
  classDef thm fill:#EEEDFE,stroke:#534AB7,color:#3C3489
```

The argument in Lemma A.8 has two steps. First, the curvature floor of each block-1 conditional (Lemmas A.5 and A.6(1)) passes to the marginal posterior of $`\gamma`$: by Lemma A.7, $`\pi_\gamma`$ is $`K`$-strongly log-concave with $`K=(1-\rho_{\rm hi})P_0`$. Second, for any $`K`$-strongly log-concave law the expected squared $`K`$-distance to a draw is at most the dimension $`p`$ when measured from the mode (Lemma A.2(ii)), and it is smaller still from the mean and from any point between them, by the bias–variance decomposition. Dividing by $`1-\rho_{\rm hi}`$ turns the $`K`$-norm into the $`P_0`$-norm and gives exactly the condition $`E\|\tilde\gamma-c\|^2_{P_0}\le p/(1-\rho_{\rm hi})`$ that defines $`\mathcal C`$.

### 4.2 How the rate depends on the prior

**Corollary 4.2 (proper priors give a rate below one; LC only).** Suppose Assumption LC holds, and LB with any floors (possibly $`0`$). Since $`C_{i,\min}\succeq0`$,

```math
\rho_{\rm hi}\le\rho^{\rm G}(0)=1-\lambda_{\min}\bigl(P_0^{-1/2}\Lambda P_0^{-1/2}\bigr),
```

which is strictly below $`1`$ whenever $`\Lambda\succ0`$, for every hierarchical model with log-concave group likelihoods. For scalar $`\gamma`$, $`\rho^{\rm G}(0)=1-\Lambda/P_0`$.

*Proof.* See Appendix A.7. $`\square`$

**Corollary 4.3 (zero curvature floor; LC only).** Suppose Assumption LC holds and $`0`$ is the only curvature floor for each $`\ell_i`$. For scalar $`\beta_i`$ and twice-differentiable $`\ell_i`$ this holds exactly when $`\inf_{\beta_i}\bigl(-\ell_i''(\beta_i)\bigr)=0`$, as for the logit and Poisson likelihoods. Then Theorem 3.1 gives only the prior-only rate $`\rho_{\rm hi}=\rho^{\rm G}(0)`$, which is close to $`1`$ when the prior on $`\gamma`$ is weak.

*Proof.* See Appendix A.7. $`\square`$

**Corollary 4.4 (strong LB gives a rate below one for any prior).** Suppose Assumption LC holds, and LB with each $`C_{i,\min}`$ positive definite, and let

```math
\kappa=\min_i\lambda_{\min}\bigl(\Psi_i^{1/2}C_{i,\min}\Psi_i^{1/2}\bigr)>0 .
```

Then, for every $`\Lambda\succeq0`$ with $`P_0\succ0`$,

```math
\rho_{\rm hi}\le\frac{\rho^{\rm G}(0)}{1+\kappa}\le\frac1{1+\kappa}<1 .
```

The bound $`1/(1+\kappa)`$ does not involve $`\Lambda`$, so $`\rho_{\rm hi}`$ stays below one, uniformly, as the prior precision tends to zero. This includes the flat prior $`\Lambda=0`$ under Assumption FD, which makes $`P_0\succ0`$ without the prior. For scalar $`\gamma`$ and $`\beta_i`$ it reads $`\rho_{\rm hi}\le\max_i(1+c_{i,\min}\Psi_i)^{-1}`$.

*Proof.* See Appendix A.7. $`\square`$

The contrast with Corollary 4.3 is the point of the ridge. With floor $`0`$, the rate is governed by the prior and tends to one as the prior weakens. With a positive-definite floor, the likelihood alone keeps the rate away from one. For the ridge-modified likelihood, Remark 5 of §2.5 gives the floor $`C^\omega_{i,\min}\succeq\omega C_i^Q`$. So when each $`C_i^Q\succ0`$, Corollary 4.4 applies with $`\kappa\ge\omega\min_i\lambda_{\min}(\Psi_i^{1/2}C_i^Q\Psi_i^{1/2})`$, for every prior, however weak.

**Remark (small $`\omega`$, scalar case).** For scalar $`\gamma`$ and $`\beta_i`$, expanding $`(1+\omega c_i^Q\Psi_i)^{-1}\approx1-\omega c_i^Q\Psi_i`$ in the scalar formula of Definition 2.10 gives

```math
1-\rho^{\rm G}(\omega C^Q)\approx\frac{\Lambda+\omega\sum_iH_i^2c_i^Q}{P_0}.
```

The ridge acts like adding prior precision equal to a fraction $`\omega`$ of the data's information about $`\gamma`$, evaluated at the reference points. Unlike $`\Lambda`$, it does not vanish when the prior becomes flat.

### 4.3 Starting values without the marginal mode

The marginal mode $`\gamma^\star`$ of $`\pi_\gamma`$ requires integrating out the $`\beta_i`$. The joint mode $`(\hat\gamma,\hat\beta)`$ is easier, since iterated conditional modes (ICM) need only one-dimensional or $`q`$-dimensional optimizations. This subsection bounds the starting constant from $`\hat\gamma`$, or from any other computed point. Write $`K=(1-\rho_{\rm hi})P_0`$, so that $`-\nabla^2\log\pi_\gamma\succeq K`$ (Lemma A.7(2)), and note $`\|v\|^2_{P_0}=\|v\|^2_K/(1-\rho_{\rm hi})`$.

**Lemma 4.5 (gradient certificate).** Suppose Assumptions LC and LB and Condition R hold, and let $`K=(1-\rho_{\rm hi})P_0`$, which is then positive definite. For any point $`c\in\mathbb R^p`$, let $`G(c)=\|\nabla\log\pi_\gamma(c)\|_{K^{-1}}`$. Then

```math
E_{\pi_\gamma}\|\tilde\gamma-c\|^2_K\ \le\ t(c)^2,\qquad t(c)=\frac{G(c)+\sqrt{G(c)^2+4p}}2 .
```

At the mode $`G=0`$ and this is Lemma A.2. In general $`t(c)\le\sqrt p+G(c)`$.

*Proof.* See Appendix A.7. $`\square`$

The gradient is computable from conditional means alone (Tweedie):

```math
\nabla\log\pi_\gamma(c)=-\Lambda(c-\mu_\gamma)+\sum_iA_i^\top\bigl(E[\beta_i\mid c]-H_ic\bigr).
```

For scalar $`\beta_i`$ these are $`J`$ one-dimensional integrals.

**Corollary 4.6 (start at any computed point).** Suppose Assumptions LC and LB and Condition R hold. For a fixed start $`\gamma^{(0)}`$ and $`k\ge1`$,

```math
\bigl\|\mathcal L(\gamma^{(k)})-\pi_\gamma\bigr\|_{TV}\le2\Phi\bigl(\tfrac12\rho_{\rm hi}^{\,k}D\bigr)-1,\qquad D=\frac{t(\gamma^{(0)})}{\sqrt{1-\rho_{\rm hi}}}.
```

*Proof.* See Appendix A.7. $`\square`$

No joint mode, ICM tolerance or reference point $`c\in\mathcal C`$ is needed: the certificate is evaluated at whatever point is used. Taking one or two Newton steps on $`\log\pi_\gamma`$ from $`\hat\gamma`$ drives $`G`$ toward $`0`$, so that $`D\to\sqrt{p/(1-\rho_{\rm hi})}`$, the constant for a start on the mode–mean segment. Each step uses $`E[\beta_i\mid c]`$ and $`\mathrm{Cov}(\beta_i\mid c)`$.

**Lemma 4.7 (the joint mode).** Suppose Assumptions LC and LB hold, and either Assumption PP holds, or LB holds in its strong form (every $`C_{i,\min}\succ0`$) and $`P_0\succ0`$, which with a flat prior is Assumption FD. Then the joint posterior $`\pi(\gamma,\beta)`$ is strongly log-concave and has a unique mode $`(\hat\gamma,\hat\beta)`$. It is characterized by two conditions: each $`\hat\beta_i`$ is the mode of $`f_i(\cdot\mid\hat\gamma)`$, and

```math
-\Lambda(\hat\gamma-\mu_\gamma)+\sum_iA_i^\top(\hat\beta_i-H_i\hat\gamma)=0 .
```

Iterated conditional modes (ICM), which maximizes alternately over $`\gamma`$ and over each $`\beta_i`$, converges to it.

Under Assumption ML instead, with any $`\Lambda\succeq0`$, the joint mode of the original model exists by Lemma 2.13, and it is unique when $`\ell_i`$ is strictly concave for $`i\in\mathcal G`$; the joint posterior need not then be strongly log-concave. ICM still converges to it, because the sublevel sets of $`-\log\pi`$ are bounded (proof of Lemma 2.13) and the result of Tseng (2001) cited in the proof requires only that and the smooth-plus-separable structure.

*Proof.* See Appendix A.7. $`\square`$

In practice ICM stops at a tolerance. Corollaries 4.10 and 4.11 below do not need the exact joint mode: they hold at the point ICM returns, provided the last step is a $`\beta`$-step, so that each $`\hat\beta_i`$ is the exact conditional mode, and they pay for inexactness through the computed residual $`r`$.

**Proposition 4.8 (a priori bound at the joint mode).** Suppose Assumptions LC and LB and Condition R hold, and the joint mode $`(\hat\gamma,\hat\beta)`$ of the posterior exists, as it does under the condition of Lemma 4.7. Then

```math
\|\nabla\log\pi_\gamma(\hat\gamma)\|^2_{P_0^{-1}}\le\rho_{\rm hi}\sum_iq_i,\qquad\text{so}\qquad G(\hat\gamma)\le\sqrt{\frac{\rho_{\rm hi}\sum_iq_i}{1-\rho_{\rm hi}}} .
```

*Proof.* See Appendix A.7. $`\square`$

*Remarks on Proposition 4.8.*

1. **The bound is valid but conservative.** Step 2 of its proof (Appendix A.7) is nearly sharp in the worst case: a half-Gaussian attains $`\|\delta\|_K=\sqrt{2/\pi}`$ in one dimension. But that is a density with unbounded skewness. For GLM conditionals the offset is driven by the skewness; to first order, $`\|\delta_i\|_{K}\approx|\varepsilon_i|/2`$ (formal). The a priori bound therefore overstates the gradient by an order of magnitude or more, and through $`D\approx\|g\|_{P_0^{-1}}/(1-\rho_{\rm hi})`$ that error is multiplied by $`1/(1-\rho_{\rm hi})`$.
2. **Its $`J`$-dependence is real.** When the groups' skews have the same sign, $`\hat\gamma-\gamma^\star`$ is of order one in absolute terms, while the posterior s.d. of $`\gamma`$ shrinks like $`J^{-1/2}`$. So in posterior units the joint mode does drift away from the marginal mode as $`J`$ grows. The cost is only logarithmic in the run length.

**Remark (the ridge sampler and the joint mode).** This is the mode-centred ridge model of Definition 2.12, and the remark is part (3) of Lemma 2.13. Since $`\nabla T_{m_i}(m_i)=\nabla\ell_i(m_i)`$, the ridge leaves the log-likelihood gradient unchanged at the centre. If the centres are the $`\beta`$-components of the joint mode of the original model, that point is also the joint mode of the modified model: the $`\gamma`$-equation does not involve the likelihood, and the $`\beta_i`$-equations are unchanged because the gradients agree at the centres. So the ICM point and Proposition 4.8 carry over to the ridge sampler. With the gradient certificate (Lemma 4.5) this requirement is not needed, but the conditional means must then be computed under the modified model.

The bound of Proposition 4.8 uses only strong log-concavity of each group's conditional, so it allows the worst case, a half-Gaussian, in every group. The next result sharpens the per-group offsets using the shape of the conditional: the range of its curvature, or a bound on its third derivative. It still needs no integrals, and it is the recommended a priori route in Procedure 4.13.

**Proposition 4.9 (sharper a priori offsets).** Let $`f`$ be a density on $`\mathbb R^q`$ with potential $`U`$, mode $`m`$ and mean $`\mu`$, and let $`\delta=\mu-m`$. Suppose $`f`$ is $`K_{\rm lo}`$-strongly log-concave (Definition 2.6). The two parts need different additional hypotheses on $`U`$.

(a) *Curvature-ratio bound.* Suppose also that $`U`$ is differentiable with locally Lipschitz gradient and $`\nabla^2U\preceq K_{\rm hi}`$ almost everywhere, for a finite symmetric $`K_{\rm hi}`$. Let $`\bar M=\tfrac12(K_{\rm lo}+K_{\rm hi})`$ and $`\Delta_K=\tfrac12(K_{\rm hi}-K_{\rm lo})`$. Then

```math
\|\delta\|_{\bar M}\le\theta\sqrt{c\,q},\qquad\theta=\lambda_{\max}\bigl(\bar M^{-1/2}\Delta_K\bar M^{-1/2}\bigr),\quad c=\lambda_{\max}\bigl(K_{\rm lo}^{-1/2}\bar MK_{\rm lo}^{-1/2}\bigr).
```

For $`q=1`$ this reads $`\sqrt{\kappa_{\rm lo}}\,|\delta|\le(\kappa_{\rm hi}-\kappa_{\rm lo})/(\kappa_{\rm hi}+\kappa_{\rm lo})`$. The offset vanishes as the curvature range closes, as it must for Gaussians.

(b) *Third-derivative bound.* Suppose instead that $`U\in C^3`$. No upper bound on $`\nabla^2U`$ is needed. Let $`A=\nabla^2U(m)`$, and let $`L`$ satisfy $`|D^3U(y)[u,u,v]|\le L\,\|u\|^2_{K_{\rm lo}}\|v\|_A`$ for all $`y,u,v`$. Then $`\|\delta\|_A\le Lq/2`$. For $`q=1`$, with $`L_3=\sup|U'''|`$ and $`a=U''(m)`$,

```math
|\delta|\le\frac{L_3}{2\,a\,\kappa_{\rm lo}} .
```

*Proof.* See Appendix A.7. $`\square`$

*Which assumptions supply these hypotheses.* Proposition 4.9 is stated for a generic density, so its hypotheses are conditions on $`f`$, not on the model. For group $`i`$'s conditional $`f_i(\cdot\mid\hat\gamma)`$ they are supplied as follows: strong log-concavity with $`K_{\rm lo}=K_i^{\rm lo}`$ by LC and LB (Lemma A.5); the extra hypotheses of part (a) by UB (Lemma 2.8); those of part (b) by TD. UB is not needed for part (b), and TD is not needed for part (a).

*Use at the ICM point.* Apply Proposition 4.9 to each conditional $`f_i(\cdot\mid\hat\gamma)`$. Its potential is $`U_i(\beta_i)=-\ell_i(\beta_i)+\tfrac12\beta_i^\top\Psi_i^{-1}\beta_i-\theta_i^\top\beta_i`$, its mode is $`\hat\beta_i`$, and it is $`K_i^{\rm lo}`$-strongly log-concave by Lemma A.5, under LC and LB.

- *Part (a) needs Assumption UB.* Lemma 2.8 then supplies the locally Lipschitz gradient and the bound $`\nabla^2U_i\preceq K_i^{\rm hi}`$. Write $`\theta_i`$ and $`c_i`$ for the constants of part (a) with $`K_{\rm lo}=K_i^{\rm lo}`$ and $`K_{\rm hi}=K_i^{\rm hi}`$.
- *Part (b) needs Assumption TD, and not UB.* Under TD, $`U_i\in C^3`$ with $`D^3U_i=-D^3\ell_i`$. With $`A_i=\nabla^2U_i(\hat\beta_i)=-\nabla^2\ell_i(\hat\beta_i)+\Psi_i^{-1}`$, the hypothesis of part (b) holds with $`L_i=\sup_y\sup_{u,v\ne0}|D^3\ell_i(y)[u,u,v]|/(\|u\|^2_{K_i^{\rm lo}}\|v\|_{A_i})`$, and $`L_i\le T_i/\bigl(\lambda_{\min}(K_i^{\rm lo})\lambda_{\min}(A_i)^{1/2}\bigr)<\infty`$. $`L_i`$ depends on the start only through $`A_i`$, which is computed at the ICM point.
- *Norms.* Since $`K_i^{\rm lo}\preceq\bar M`$ and $`K_i^{\rm lo}\preceq A_i`$, either part also bounds $`\|\delta_i\|_{K_i^{\rm lo}}`$, the norm used to aggregate over groups in Corollaries 4.10 and 4.11.
- *When neither UB nor TD holds,* as for the Poisson likelihood, use Proposition 4.8, or the exact gradient with Lemma 4.5.

Everything is evaluated at the ICM point, with no integrals.

**Corollary 4.10 (total-variation bound from a priori offsets, without UB).** Suppose Assumptions LC and LB and Condition R hold. Assumption UB is not needed. Let $`\hat\gamma`$ be any point, for example the last $`\gamma`$-iterate of ICM, and let $`\hat\beta_i`$ be the mode of $`f_i(\cdot\mid\hat\gamma)`$ for each $`i`$. Let

```math
r=-\Lambda(\hat\gamma-\mu_\gamma)+\sum_iA_i^\top(\hat\beta_i-H_i\hat\gamma),
```

the residual of the $`\gamma`$-equation of the joint mode, which is $`0`$ when $`(\hat\gamma,\hat\beta)`$ is the joint mode (Lemma 4.7). For each group let $`\delta_i=E[\beta_i\mid\hat\gamma]-\hat\beta_i`$, and let $`b_i\ge\|\delta_i\|_{K_i^{\rm lo}}`$ be one of the following, or the smallest of those whose hypotheses hold:

- $`b_i=\sqrt q`$, from step 2 of the proof of Proposition 4.8: needs only LC and LB;
- $`b_i=L_iq/2`$, from Proposition 4.9(b): needs Assumption TD in addition.

The constant $`L_i`$ is defined under "Use at the ICM point". Let

```math
\bar g=\min\Bigl\{\Bigl(\rho_{\rm hi}\sum_ib_i^2\Bigr)^{1/2},\ \sum_i\bigl\|P_0^{-1/2}A_i^\top(K_i^{\rm lo})^{-1/2}\bigr\|\,b_i\Bigr\},
```

with $`\|\cdot\|`$ the spectral norm. Then $`\|\nabla\log\pi_\gamma(\hat\gamma)\|_{P_0^{-1}}\le\|r\|_{P_0^{-1}}+\bar g`$, and for the chain started at $`\gamma^{(0)}=\hat\gamma`$ and every $`k\ge1`$,

```math
\bigl\|\mathcal L(\gamma^{(k)})-\pi_\gamma\bigr\|_{TV}\le2\Phi\bigl(\tfrac12\rho_{\rm hi}^{\,k}D\bigr)-1,\qquad D=\frac{G+\sqrt{G^2+4p}}{2\sqrt{1-\rho_{\rm hi}}},\quad G=\frac{\|r\|_{P_0^{-1}}+\bar g}{\sqrt{1-\rho_{\rm hi}}} .
```

*Proof.* See Appendix A.7. $`\square`$

**Lineage of Corollary 4.10.** Solid coral boxes are the hypotheses of the corollary: LC, LB and Condition R. Dashed coral boxes are needed only for the branch they feed. TD is needed only for the choice of $`b_i`$ from Proposition 4.9(b); without it, $`b_i=\sqrt q`$ from Proposition 4.8 is always available. The condition of Lemma 4.7 only guarantees that ICM reaches the joint mode, where $`r=0`$; without it, the corollary still holds at whatever point ICM returns, with the computed residual $`r`$. UB does not appear.

```mermaid
flowchart TD
  LC["Assumption LC<br/>log-concave likelihood"]:::asm
  LB["Assumption LB<br/>curvature floor C_i,min"]:::asm
  CR["Condition R<br/>ρ_hi < 1"]:::asm
  TD["Assumption TD<br/>bounded third derivative"]:::opt
  JM["PP, strong LB with FD, or ML<br/>(proper prior; positive floors and full-rank design; enough groups with an MLE)"]:::opt
  LA5["Lemma A.5<br/>conditionals K_i^lo-strongly log-concave"]
  P48["Proposition 4.8, step 2<br/>b_i = √q"]
  P49b["Proposition 4.9(b)<br/>b_i from the third derivative"]
  L47["Lemma 4.7<br/>joint mode exists; ICM converges"]
  RR["Residual r of the γ-equation<br/>r = 0 at the joint mode"]
  GI["Gradient identity<br/>∇ log π_γ(γ̂) = r + Σ A_iᵀ δ_i"]
  AG["Aggregation over groups<br/>‖g‖ ≤ ‖r‖ + ḡ"]
  L45["Lemma 4.5<br/>gradient certificate"]
  L7["Lemma A.7(2)<br/>curvature floor of π_γ"]
  T2["Theorem 3.1(2)<br/>total-variation bound"]
  BI["Per-group offsets at the start<br/>‖δ_i‖ ≤ b_i, with b_i = √q or from TD"]
  C410["Corollary 4.10, without UB<br/>TV ≤ 2Φ(½ ρ_hi^k D) − 1"]:::thm
  LC --> LA5
  LB --> LA5
  LA5 --> P48
  LA5 --> P49b
  TD --> P49b
  P48 --> BI
  P49b --> BI
  JM --> L47
  LC --> L47
  L47 -->|ICM output| RR
  BI --> GI
  RR --> GI
  GI --> AG
  AG -->|"G = (‖r‖ + ḡ) / √(1 − ρ_hi)"| L45
  LC --> L7
  LB --> L7
  L7 --> L45
  CR --> L45
  T2 --> C410
  L45 -->|starting constant D| C410
  classDef asm fill:#FAECE7,stroke:#993C1D,color:#712B13
  classDef opt fill:#FAECE7,stroke:#993C1D,color:#712B13,stroke-dasharray: 4 3
  classDef thm fill:#EEEDFE,stroke:#534AB7,color:#3C3489
```

**Corollary 4.11 (total-variation bound from a priori offsets, with UB).** Suppose, in addition to the hypotheses of Corollary 4.10, that Assumption UB holds. Then the conclusion of Corollary 4.10 holds with the further admissible choice
- $`b_i=\theta_i\sqrt{c_iq}`$, from Proposition 4.9(a),

with $`\theta_i`$ and $`c_i`$ defined under "Use at the ICM point", so that each $`b_i`$ may be the smallest of the three bounds whose hypotheses hold.

*Proof.* See Appendix A.7. $`\square`$

**Lineage of Corollary 4.11.** The chain is that of Corollary 4.10 with one more branch. UB, now a hypothesis (solid), gives the Lipschitz gradient and the curvature ceiling through Lemma 2.8, which Proposition 4.9(a) needs alongside the strong log-concavity of Lemma A.5. The new choice of $`b_i`$ joins the per-group offsets, and everything after that step is unchanged.

```mermaid
flowchart TD
  LC["Assumption LC<br/>log-concave likelihood"]:::asm
  LB["Assumption LB<br/>curvature floor C_i,min"]:::asm
  CR["Condition R<br/>ρ_hi < 1"]:::asm
  TD["Assumption TD<br/>bounded third derivative"]:::opt
  JM["PP, strong LB with FD, or ML<br/>(proper prior; positive floors and full-rank design; enough groups with an MLE)"]:::opt
  LA5["Lemma A.5<br/>conditionals K_i^lo-strongly log-concave"]
  P48["Proposition 4.8, step 2<br/>b_i = √q"]
  P49b["Proposition 4.9(b)<br/>b_i from the third derivative"]
  L47["Lemma 4.7<br/>joint mode exists; ICM converges"]
  RR["Residual r of the γ-equation<br/>r = 0 at the joint mode"]
  GI["Gradient identity<br/>∇ log π_γ(γ̂) = r + Σ A_iᵀ δ_i"]
  AG["Aggregation over groups<br/>‖g‖ ≤ ‖r‖ + ḡ"]
  L45["Lemma 4.5<br/>gradient certificate"]
  L7["Lemma A.7(2)<br/>curvature floor of π_γ"]
  T2["Theorem 3.1(2)<br/>total-variation bound"]
  UB["Assumption UB<br/>curvature ceiling C_i,max"]:::asm
  L28["Lemma 2.8<br/>Lipschitz gradient from UB"]
  P49a["Proposition 4.9(a)<br/>b_i from the curvature range"]
  BI["Per-group offsets at the start<br/>‖δ_i‖ ≤ b_i, smallest of the three bounds"]
  C411["Corollary 4.11, with UB<br/>TV ≤ 2Φ(½ ρ_hi^k D) − 1"]:::thm
  LC --> LA5
  LB --> LA5
  LA5 --> P48
  LA5 --> P49b
  TD --> P49b
  P48 --> BI
  P49b --> BI
  JM --> L47
  LC --> L47
  L47 -->|ICM output| RR
  BI --> GI
  RR --> GI
  GI --> AG
  AG -->|"G = (‖r‖ + ḡ) / √(1 − ρ_hi)"| L45
  LC --> L7
  LB --> L7
  L7 --> L45
  CR --> L45
  T2 --> C411
  L45 -->|starting constant D| C411
  UB --> L28
  L28 --> P49a
  LA5 --> P49a
  P49a --> BI
  classDef asm fill:#FAECE7,stroke:#993C1D,color:#712B13
  classDef opt fill:#FAECE7,stroke:#993C1D,color:#712B13,stroke-dasharray: 4 3
  classDef thm fill:#EEEDFE,stroke:#534AB7,color:#3C3489
```


*Logit constants* (ridge weight $`\omega`$, centred at $`\hat\beta_i`$, scalar $`\beta_i`$):

- $`\kappa_{\rm lo}=\omega c_i^Q+\Psi_i^{-1}`$;
- $`\kappa_{\rm hi}=(1-\omega)n_i/4+\omega c_i^Q+\Psi_i^{-1}`$;
- $`a_i=n_iw(\hat\beta_i)+\Psi_i^{-1}`$;
- $`L_3=(1-\omega)\,n_i\sup_p|w(1-2p)|=(1-\omega)\,n_i/(6\sqrt3)`$.

*What remains loose.*

1. In (b), $`E h^2\le1/\kappa_{\rm lo}`$ uses the global floor, which for small $`\omega`$ is close to the prior precision alone. The actual curvature near the mode is about twice that in the example.
2. The aggregation ignores signs, so there is no cancellation between groups.
3. The factor $`1/(1-\rho_{\rm hi})`$ from the global floor of $`\pi_\gamma`$ multiplies whatever gradient bound is used. Only the exact gradient (Lemma 4.5) avoids paying it on a loose bound.

**Check** (`start_values/apriori_bounds.py`; same model, data and ridge as the check after Procedure 4.13, $`\omega=0.01`$, $`\tau=0.01`$). Per-group offsets in $`\sqrt{\kappa_{\rm lo}}`$ units: actual maximum $`0.039`$; Cursor's bound $`1`$; ratio bound (a) $`0.38`$; third-derivative bound (b) $`0.074`$–$`0.085`$.

| a priori gradient bound at the ICM point | $`H_i`$ on $`[-1,1]`$: $`\Vert g\Vert `$ bound | $`D`$ | iterations | $`H_i\equiv1`$: iterations |
|---|---|---|---|---|
| Proposition 4.8 (Cursor: offsets $`\le1`$, Cauchy–Schwarz) | 4.445 | 373.6 | 803 | 823 |
| (a) ratio bound, Cauchy–Schwarz | 1.687 | 142.3 | 722 | 741 |
| (b) third-derivative bound, Cauchy–Schwarz | 0.347 | 31.8 | 597 | 613 |
| (b) third-derivative bound, triangle inequality | 0.301 | 28.3 | 587 | 613 |
| exact gradient (quadrature, not a priori) | 0.047 | 11.4 | 511 | 529 |


Appendix A.8 has a modest further sharpening of Proposition 4.8 under UB, and Proposition A.11 on random starts, including averages of pilot chains.

**Proposition 4.12 (Monte Carlo certificate, for vector $`\beta_i`$).** Suppose Assumptions LC and LB and Condition R hold. At a fixed point $`c`$, draw $`M`$ independent exact samples from each $`f_i(\cdot\mid c)`$, with no chain and no burn-in, let $`\bar\beta_i`$ be their averages, and set $`\hat g=-\Lambda(c-\mu_\gamma)+\sum_iA_i^\top(\bar\beta_i-H_ic)`$. Then

```math
E\|\hat g-\nabla\log\pi_\gamma(c)\|^2_{P_0^{-1}}\le\frac{\mathrm{tr}\tilde A(C_{\min})}M\le\frac{p\,\rho_{\rm hi}}M,
```

independently of $`J`$. Hence, with probability at least $`1-\alpha`$ over the draws,

```math
G(c)\le\frac{\|\hat g\|_{P_0^{-1}}+\sqrt{p\rho_{\rm hi}/(\alpha M)}}{\sqrt{1-\rho_{\rm hi}}} .
```

*Proof.* See Appendix A.7. $`\square`$

**Procedure 4.13 (run length without the posterior mean or mode).** This procedure assumes LC, LB and Condition R. Step 2 uses UB or TD only in the branch that names it.

**(1) Start.** Compute the joint mode by iterated conditional modes, ending with a $`\beta`$-step so that each $`\hat\beta_i`$ is the exact mode of $`f_i(\cdot\mid\hat\gamma)`$. This is deterministic and cheap: one-dimensional or $`q`$-dimensional optimizations. Under the condition of Lemma 4.7, ICM converges to the joint mode. Record the residual $`r`$ of Corollary 4.10.

**(2) Certificate at the start.** Bound the gradient of $`\log\pi_\gamma`$ at the start,

```math
g=\nabla\log\pi_\gamma(\hat\gamma)=-\Lambda(\hat\gamma-\mu_\gamma)+\sum_iA_i^\top\bigl(E[\beta_i\mid\hat\gamma]-H_i\hat\gamma\bigr).
```

- *Default, no integrals:* bound $`\|g\|_{P_0^{-1}}`$ by $`\|r\|_{P_0^{-1}}+\bar g`$, with the per-group offsets of Proposition 4.9. Use part (b) when Assumption TD holds (Corollary 4.10), and also part (a) when Assumption UB holds (Corollary 4.11); take the smaller bound for each group. Logit satisfies both; Poisson satisfies neither. For vector $`\beta_i`$, the constant $`L`$ of part (b) is computed from group $`i`$'s design and a bound on the third derivative of the likelihood's cumulant function.
- *Fallback, no integrals:* when neither part applies, as for the Poisson likelihood, use $`b_i=\sqrt q`$ in Corollary 4.10, which reproduces Proposition 4.8.
- *Exact gradient, when the conditional means are available:* in closed form, as for piecewise-quadratic likelihoods, or by quadrature for scalar $`\beta_i`$, inflating $`\|g\|`$ by the quadrature error bound. Monte Carlo with exact block-1 draws (Proposition 4.12) is a further option for vector $`\beta_i`$. The exact gradient gives the smallest constant, but it is not needed for a valid run length.
- *Optional:* one Newton step, $`\hat\gamma\leftarrow\hat\gamma+\bigl(P_0-\sum_iA_i^\top\mathrm{Cov}(\beta_i\mid\hat\gamma)A_i\bigr)^{-1}g`$, which needs the conditional means and variances. Then recompute $`g`$ at the new point.

**(3) Starting constant.** With $`\|g\|_{P_0^{-1}}`$ replaced by $`\|r\|_{P_0^{-1}}+\bar g`$ when the exact gradient is not computed (then $`D`$ is that of Corollary 4.10 or 4.11), set

```math
G=\frac{\|g\|_{P_0^{-1}}}{\sqrt{1-\rho_{\rm hi}}},\qquad D=\frac{G+\sqrt{G^2+4p}}{2\sqrt{1-\rho_{\rm hi}}} .
```

**(4) Run length.** Run for

```math
k=\max\Bigl\{1,\Bigl\lceil\frac{\log(D/z_\tau)}{\log(1/\rho_{\rm hi})}\Bigr\rceil\Bigr\},\qquad z_\tau=2\Phi^{-1}\Bigl(\frac{1+\tau}2\Bigr),
```

started at $`\hat\gamma`$. Then $`\|\mathcal L(\gamma^{(k)})-\pi_\gamma\|_{TV}\le\tau`$ (Corollary 4.6).

Neither $`\bar\gamma`$ nor $`\gamma^\star`$ is ever computed. The quantity the run length needs is $`E\|\tilde\gamma-\hat\gamma\|^2_{P_0}`$, the expected squared distance from the start to a posterior draw, and Lemma 4.5 bounds it from the gradient at the start alone. As a by-product, $`\|\hat\gamma-\bar\gamma\|_{P_0}\le D`$ by Jensen. For the ridge-modified model, $`\rho_{\rm hi}`$ is replaced by $`\rho^{\rm G}(\omega C^Q)`$ and the conditional expectations are taken under the modified conditionals.

**Check** (`start_values/icm_check.py`). Logit, $`J=20`$, $`n_i=10`$, $`\Psi_i=0.5`$, $`\Lambda=0.01`$, the simulated $`y_i`$ of §7. Ridge with $`\omega=0.01`$, centred at the ICM point (Definition 2.1 and the remark after Proposition 4.8), so the ICM point is the joint mode of the modified model. $`\pi_\gamma`$, its mode and mean, and the exact gradient are computed by quadrature. $`\rho_{\rm hi}=0.9881`$, $`\sqrt{p/(1-\rho_{\rm hi})}=9.16`$, $`\tau=0.01`$.

| starting constant $`D`$ | $`H_i`$ on $`[-1,1]`$: $`D`$ | iterations | $`H_i\equiv1`$: $`D`$ | iterations |
|---|---|---|---|---|
| ICM point, Prop. 4.8 a priori gradient, via the mode–mean triangle inequality and Prop. A.11 | 382.6 | 805 | 391.5 | 826 |
| ICM point, Prop. 4.8 a priori gradient, Lemma 4.5 | 373.6 | 803 | 382.3 | 823 |
| ICM point, **exact** gradient, Lemma 4.5 | 11.4 | 511 | 12.2 | 529 |
| one marginal Newton step from ICM, Lemma 4.5 | 9.165 | 493 | 9.271 | 506 |
| start on the mode–mean segment (Corollary 4.1) | 9.164 | 493 | 9.270 | 506 |
| actual $`\sqrt{E\Vert \tilde\gamma-\hat\gamma\Vert ^2_{P_0}}`$ (not a bound) | 1.39 | — | 1.39 | — |

The exact gradient at the ICM point has $`\|g\|_{P_0^{-1}}=0.047`$ (and $`0.060`$ for $`H_i\equiv1`$), against the a priori bound $`4.45`$. The gap between the actual starting distance $`1.39`$ and the best available constant $`9.16`$ comes from the global curvature floor in Theorem 3.1, not from the start.

---

## 5. Distance to the true posterior

This section bounds the second and third distances of §2.3. These compare the ridge posterior with the true posterior $`\pi`$, which must therefore be proper: under Assumption PP, or under ML with any prior (Lemma 2.13). Only Assumption LC is used for the original likelihoods, together with the moment conditions stated in each result. No curvature bound on $`\ell_i`$ is needed, because the modified model gets its floor from the ridge.

Let $`d_i=T_{m_i}-\ell_i`$ and $`S(\beta)=\sum_id_i(\beta_i)`$. Then exactly

```math
\pi^\omega(\gamma,\beta)\propto\pi(\gamma,\beta)\,e^{\omega S(\beta)},\qquad\pi^\omega_\gamma(\gamma)\propto\pi_\gamma(\gamma)\,E_\pi[e^{\omega S}\mid\gamma].
```

**Proposition 5.1 (first-order characterization).** If $`E_\pi e^{\omega_0S}<\infty`$ for some $`\omega_0>0`$, then as $`\omega\to0`$

```math
\|\pi-\pi^\omega\|_{TV}=\tfrac\omega2E_\pi|S-E_\pi S|+O(\omega^2),\qquad\|\pi_\gamma-\pi^\omega_\gamma\|_{TV}=\tfrac\omega2E_\pi\bigl|E_\pi[S\mid\gamma]-E_\pi S\bigr|+O(\omega^2).
```

*Proof.* Expand $`e^{\omega S}/E_\pi e^{\omega S}`$ to first order in $`L^1(\pi)`$. $`\square`$

**Proposition 5.2 (rigorous bounds).** Let $`\Lambda_S(\omega)=\log E_\pi e^{\omega(S-E_\pi S)}`$. Then $`\|\pi_\gamma-\pi^\omega_\gamma\|_{TV}\le\|\pi-\pi^\omega\|_{TV}`$, and:

(a) *In general,*

```math
\|\pi-\pi^\omega\|_{TV}\le\frac\omega2\Bigl(\mathrm{Var}_\pi S+(\Lambda_S(\omega)/\omega)^2\Bigr)^{1/2}\Bigl(1+E_\pi e^{2\omega(S-E_\pi S)}\Bigr)^{1/2}.
```

(b) *If $`S\le M`$,* with $`\Delta=M-E_\pi S`$,

```math
\|\pi-\pi^\omega\|_{TV}\le\frac\omega2e^{\omega\Delta}\Bigl(E_\pi|S-E_\pi S|+\frac\omega2e^{\omega\Delta}\mathrm{Var}_\pi S\Bigr).
```

*Proof.* Write the distance as $`\tfrac12E_\pi|e^{\omega(S-c)}-1|`$ with $`c=\omega^{-1}\log E_\pi e^{\omega S}\ge E_\pi S`$. Use $`|e^x-1|\le|x|e^{x^+}`$, then Cauchy–Schwarz for (a). For (b), use $`\omega(S-c)\le\omega\Delta`$ and $`e^x\le1+x+\tfrac12x^2e^{x^+}`$. $`\square`$

**Theorem 5.3 (end-to-end bound; LC only).** Suppose the $`\ell_i`$ satisfy Assumption LC, that the true posterior is proper (for example under PP, or under ML by Lemma 2.13), and that $`\rho^{\rm G}(\omega C^Q)<1`$, which holds when $`\Lambda\succ0`$ or every $`C_i^Q\succ0`$ (Corollaries 4.2 and 4.4); this is Condition R for the modified model. For the sampler targeting $`\pi^\omega`$, with exact block-1 draws and a start in the admissible set of the modified model,

```math
\bigl\|\mathcal L^\omega(\gamma^{(k)})-\pi_\gamma\bigr\|_{TV}\le\rho^{\rm G}(\omega C^Q)^{\,k}\sqrt{\frac p{2\pi\bigl(1-\rho^{\rm G}(\omega C^Q)\bigr)}}+\|\pi_\gamma-\pi^\omega_\gamma\|_{TV}.
```

*Proof.* Triangle inequality, Corollary 4.1 for the modified model (which satisfies LC and LB by Lemma 2.9), and Proposition 5.2. $`\square`$

The first term decreases in $`\omega`$ and the second increases, about linearly. This is a bound on the distance to the **true** posterior, given the bias term.

*Remark (reweighting).* Since $`\pi\propto\pi^\omega e^{-\omega S}`$, draws from the modified sampler can be reweighted by $`e^{-\omega S}`$ to estimate true-posterior expectations.

---

## 6. Families

### 6.1 Binomial logit

$`\ell_i(\beta_i)=y_i\beta_i-n_i\log(1+e^{\beta_i})`$ and $`-\ell_i''(\beta_i)=n_iw(\beta_i)\in(0,n_i/4]`$, with $`w=p(1-p)`$.

**Assumptions satisfied:** LC; LB with $`C_{i,\min}=0`$ only; UB with $`C_{i,\max}=n_i/4`$; TD with $`T_i=n_i/(6\sqrt3)`$.

- **Global floor $`0`$:** Corollary 4.3 applies.
- **Upper bound $`n_i/4`$** (Böhning): by Theorem 3.1(4), $`\rho_\star\ge\rho_{\rm lo}=\lambda_{\min}(\tilde A(n/4))`$. For scalar $`\gamma`$ this is $`\rho^{\rm G}(n/4)`$: no logit hierarchical model mixes faster than the Gaussian model with group precisions $`n_i/4`$.
- **$`d_i=T_{m_i}-\ell_i`$ is bounded above.** The tangent quadratic exceeds $`\ell_i`$ only on a bounded interval, and $`d_i\to-\infty`$ quadratically. So Proposition 5.2(b) applies, with $`M`$ computed by one-dimensional maximization.

### 6.2 Poisson

$`\ell_i(\beta_i)=y_i\beta_i-n_ie^{\beta_i}`$ and $`-\ell_i''(\beta_i)=n_ie^{\beta_i}\in(0,\infty)`$.

**Assumptions satisfied:** LC; LB with $`C_{i,\min}=0`$ only. UB and TD fail.

- **Everything except Theorem 3.1(4) applies.** The contraction, the total-variation bound, $`\rho_\star\le\rho_{\rm hi}`$, the starting-value results of §4.3 and the ridge results of §5 hold. With the ridge, the modified Poisson model has floor $`\omega C^Q`$ by Lemma 2.9, and still no upper bound.
- **What is lost without UB:** the lower bound on the rate, Theorem 3.1(4); the Cramér–Rao bound, Lemma A.6(2); and the curvature-ratio offsets, Proposition 4.9(a), together with the UB sharpening of Proposition 4.8 in Appendix A.8. Proposition 4.9(b) is also unavailable, since Assumption TD fails: the third derivative $`-n_ie^{\beta_i}`$ is unbounded. At the ICM point, use Proposition 4.8 or the exact gradient (Lemma 4.5).
- **$`d_i`$ is unbounded above** ($`d_i(\beta_i)\to+\infty`$ as $`\beta_i\to+\infty`$), but $`E_\pi e^{2\omega S}<\infty`$ for $`\omega<\tfrac12`$. So Propositions 5.1 and 5.2(a) apply.

---

## 7. Example

**Setting.** Logit, $`J=20`$ groups, $`n_i=10`$, $`H_i`$ evenly spaced on $`[-1,1]`$, $`\Psi_i=0.5`$, $`\Lambda=0.01`$, so $`P_0=14.75`$. The counts are simulated from $`\gamma=0.6`$, $`\beta_i=0.6H_i+e_i`$, $`e_i\sim\mathcal N(0,0.5)`$, $`y_i\sim\mathrm{Bin}(10,\mathrm{expit}\beta_i)`$, with NumPy seed 3:

```math
y=(10,3,4,2,5,4,1,5,1,9,6,3,6,7,3,5,8,5,7,7).
```

Ridge reference points $`m_i`$ are the modes of $`\beta_i`$ given $`\eta_i=0.445H_i`$, with $`c_i^Q=10\,w(m_i)\in[1.96,2.50]`$. Starts are in $`\mathcal C`$, and $`\tau=0.01`$.

| model | rate, $`\Lambda=0.01`$ | iterations | rate, $`\Lambda=0`$ | iterations | $`\Vert \pi_\gamma-\pi^\omega_\gamma\Vert _{TV}`$ (exact, quadrature) |
|---|---|---|---|---|---|
| true logit ($`C_{\min}=0`$) | 0.9993 | 10,813 | 1 | none | 0 |
| ridge $`\omega=0.01`$ | 0.98810 | 494 | 0.98877 | 526 | $`3.1\times10^{-4}`$ |
| ridge $`\omega=0.05`$ | 0.94565 | 93 | 0.94629 | 94 | $`1.6\times10^{-3}`$ |
| ridge $`\omega=0.10`$ | 0.8975 | 45 | 0.8981 | 45 | $`3.1\times10^{-3}`$ |

The first-order prediction of Proposition 5.1 matches the exact marginal distances to within 1.3%. Scripts: `positioning_rule/ridge_rate.py` and `positioning_rule/ridge_tv.py`.

---

## 8. Discussion and open problems

**(1) Comparison of distances.** The natural strengthening of Theorem 3.1 is

```math
\|\mathcal L(\gamma^{(k)})-\pi_\gamma\|_{TV}\le\|\mathcal L^{\rm G}(\gamma^{(k)})-\pi^{\rm G}_\gamma\|_{TV}
```

for the Gaussian model with precisions $`C_{\min}`$ and a matched start. It would let the exact Gaussian formulas of Nygren (2020) be used directly for log-concave likelihoods. It is not established.

**(2) $`a^{2k}`$ decay from the center.** The coupling bound loses the variance-deficit structure that gives $`a^{2k}`$ decay in the Gaussian case.

**(3) Local floors.** For GLMs the curvature is positive wherever the posterior mass is but tends to $`0`$ in the tails. A theorem using a floor over a region of high posterior probability, with explicit control of excursions, would avoid both the prior-only rate and the ridge bias. Piecewise-quadratic approximations of the likelihood (a companion line of work) are one device for this.

**(4) Directional rates** for $`p\ge2`$ without commuting rate matrices.

**(5) Random variance components** $`\Psi_i`$ and $`\Lambda`$.

**(6) Tighter bias bounds** for the ridge, without true-posterior moments of $`S`$.


---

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

