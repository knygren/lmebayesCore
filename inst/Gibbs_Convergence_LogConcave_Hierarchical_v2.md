# Explicit Convergence Bounds for Two-Block Gibbs Samplers in Hierarchical Models with Log-Concave Likelihoods

*Draft.*

---

## Abstract

We study the two-block Gibbs sampler for hierarchical models with a Gaussian population layer and log-concave group likelihoods, a class that includes hierarchical generalized linear models. The group-effect block is drawn exactly by likelihood-subgradient accept–reject sampling, which makes the two-block scheme available for these models. The goal is to fix, before sampling, a starting value and a number of iterations that guarantee a prescribed total-variation distance from the posterior. Assuming only that each group log-likelihood is concave with curvature bounded below, we construct a coupling of the population-parameter chain that contracts at the rate of a Gaussian hierarchical model with the same structure, and convert the contraction into an explicit total-variation bound through the Gaussian population update. No upper curvature bound or differentiability is required. The bound depends on the start only through the expected distance to a posterior draw, which we bound from the gradient of the log marginal posterior at the start, or a priori from quantities available after iterated conditional modes. For common models the curvature floor is zero, and the rate then tends to one as the prior weakens. A ridge modification centred at the joint posterior mode restores a floor that does not depend on the prior: we show that this mode-centred ridge model exists, and keeps the rate bounded away from one, even under a flat prior, provided enough groups have conditional maximum likelihood estimates that determine the population parameters. Bounds on the distance between the ridge-modified and true posteriors give end-to-end guarantees.

---

## 1. Introduction

Hierarchical generalized linear models are routinely fitted by Gibbs sampling, alternating between the group-level effects and the population parameters. How long to run the sampler is usually decided after the fact, from convergence diagnostics. For software that fits such models automatically, it is preferable to decide in advance: to choose a starting value and a number of iterations, deterministically and before any sampling, that guarantee the output is within a prescribed total-variation distance of the posterior. This paper provides such guarantees for the two-block Gibbs sampler when the group likelihoods are log-concave and the population layer is Gaussian.

The two-block structure is what makes the guarantees possible, and it rests on being able to draw each group's effects exactly from their full conditional. Given the population parameters, the group effects are conditionally independent, each with a log-concave but non-conjugate density, and the population parameters given the group effects are Gaussian. Most general-purpose software does not exploit this structure for non-Gaussian likelihoods: it updates the group effects by Metropolis steps within Gibbs, or samples all parameters jointly by Hamiltonian Monte Carlo, and neither produces exact conditional draws. Likelihood-subgradient accept–reject sampling (Nygren and Nygren 2006) does: it generates independent, exact draws from log-concave densities of this kind, so both blocks can be updated exactly. All results in this paper are for this exact two-block sampler. The coupling arguments use the exact conditional laws of both blocks, and in particular the exactly Gaussian population update, which is where the total-variation bound comes from.

General tools for explicit convergence bounds, such as drift and minorization conditions (Rosenthal 1995), apply to this sampler but give constants that are hard to make sharp. For Gaussian hierarchical models the distance from stationarity can be computed exactly (Nygren 2020), but that calculation does not extend to non-Gaussian likelihoods. Our approach uses two structural facts that hold for every log-concave group likelihood. First, each group-effect conditional is an exponential tilt, linear in the population parameter $`\gamma`$, of a strongly log-concave base, whose curvature is at least the likelihood's curvature floor plus the prior precision of the group effect. Second, the population update is exactly Gaussian. The first fact gives a coupling of two copies of the $`\gamma`$-chain that contracts at a rate $`\rho_{\rm hi}`$, the convergence rate of the Gaussian hierarchical model whose group likelihoods have precisions equal to the curvature floors. The second turns contraction into total variation through a one-shot coupling at the last step (Roberts and Rosenthal 2002; Madras and Sezer 2010). No small set or minorization condition is needed.

**Contributions.**

**(1) A total-variation bound with explicit constants (Theorem 3.1).** From any fixed start, the distance from the posterior after $`k`$ iterations is at most a multiple of $`\rho_{\rm hi}^k`$. The multiple depends on the start only through the expected distance to a posterior draw. The assumptions are concavity of each group log-likelihood and a curvature floor; no upper bound on the curvature and no differentiability are needed. The same coupling bounds the $`L^2`$ rate.

**(2) Starting constants computable before sampling (Section 4).** The expected distance from a start to a posterior draw is bounded by a certificate built from the gradient of the log marginal posterior at that start (Lemma 4.5). At the output of iterated conditional modes, the gradient is a sum of per-group differences between conditional means and modes, which we bound a priori, without integrals (Propositions F.2–F.3, Corollaries 4.7–4.8). Together these give a deterministic procedure for the start and the run length (Procedure 4.9).

**(3) Rates bounded away from one under weak priors (Sections 2.6 and 4.2).** The rate $`\rho_{\rm hi}`$ is below one under a proper prior, or under positive-definite curvature floors with any prior (Lemma 2.11). For logit and Poisson likelihoods the floor is zero, so $`\rho_{\rm hi}`$ tends to one as the prior weakens. A ridge modification, mixing each log-likelihood with its second-order Taylor polynomial at weight $`\omega`$, restores a floor that does not depend on the prior. Centred at the joint posterior mode, the ridge-modified model exists for every prior, including the flat one, and keeps the rate uniformly below one as the prior vanishes, provided enough groups have conditional maximum likelihood estimates that determine the population parameters (Lemma 2.13).

**(4) Distance to the true posterior (Section 5).** We bound the total-variation distance between the ridge-modified and true posteriors; to first order it is linear in $`\omega`$. Combined with the convergence bound, this gives an end-to-end bound on the distance between the sampler's output and the true posterior, and a principled way to choose $`\omega`$ and the run length together.

The bounds are not exact distances. They run at the Gaussian rate $`\rho_{\rm hi}`$, which uses a global curvature floor and so can be conservative; the bias bounds of Section 5 involve moments under the true posterior that must be approximated in practice.

Section 2 sets up the model, its ridge modification and the sampler, defines the distances, couplings and rates used throughout, and states the assumptions. Section 3 states the main theorem and gives a roadmap of its proof. Section 4 derives starting values and run lengths, Section 5 treats the distance to the true posterior and the choice of $`\omega`$, Section 6 summarizes which results apply to which families, and Section 7 gives a worked example. The supporting lemmas and all proofs are in Appendix A; Appendix B lists the assumptions behind each result, Appendices C and D give the sources and full statements of the external results used, Appendix E checks the assumptions for the logit, probit, complementary log-log, Poisson and log-link Gamma families, and Appendix F collects the results behind the starting values of §4.3.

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

PP needs nothing about the design, and with it every result of the paper is available. FD is what allows a flat or improper prior: combined with strong LB (§2.5, remark 2), for example through a proper ridge model, it keeps the posterior proper and the rate below one when $`\Lambda=0`$ (Lemmas 2.11 and F.1). ML is the flat-prior route for the original model: it makes the posterior proper and the joint mode exist, and the ridge centred at that mode then keeps the rate below one (Lemma 2.13). FD concerns the population design $`H_i`$, which maps $`\gamma`$ to the mean of $`\beta_i`$. It is distinct from the within-group design $`x_{ij}`$, whose full rank is what makes the ridge curvature $`C_i^Q`$ positive definite for a GLM (Lemma 2.11).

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

The two choices are made together. The run-length side is fully computable before sampling, from the bounds of Section 4. The bias side is less settled: the bounds of §5 involve moments of the ridge's log-likelihood difference under the true posterior, which have to be approximated in practice, and bounds that avoid them are an open problem. Procedure 5.4 gives a practical way to make the two choices together: it estimates the bias curve from one run of the ridge sampler, reweighted towards smaller $`\omega`$, and reuses that run as the final sample whenever its own bias is small enough. Section 7 gives a simulated illustration.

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

and a **curvature ceiling** for $`\ell_i`$ if the same function is convex on $`\mathbb R^q`$. When $`\ell_i`$ has a locally Lipschitz gradient, as every likelihood in Appendix E does, these mean $`-\nabla^2\ell_i(\beta_i)\succeq C`$, respectively $`-\nabla^2\ell_i(\beta_i)\preceq C`$, for almost every $`\beta_i`$, since the a.e. Hessian of such a function is its distributional Hessian (Definition 2.6). So a floor is a matrix the curvature of $`-\ell_i`$ never drops below, and a ceiling is one it never exceeds.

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
6. **TD is a condition on derivatives beyond LC, LB and UB.** It is used only in Proposition F.3(b), and hence in one of the admissible choices in Corollaries 4.7 and 4.8; no other result uses it. TD and UB are independent: neither implies the other. The logit likelihood satisfies TD, with $`T_i=n_i/(6\sqrt3)`$ for scalar $`\beta_i`$, since $`|\ell_i'''|=n_i|w(\beta_i)(1-2p(\beta_i))|\le n_i/(6\sqrt3)`$; the ridge multiplies this by $`1-\omega`$, because $`T_{m_i}`$ is quadratic. The Poisson likelihood does not satisfy TD, since $`\ell_i'''=-n_ie^{\beta_i}`$ is unbounded.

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

Each result below states its hypotheses. Assumptions LC and LB are used throughout. Condition R (§2.6) is needed wherever $`1-\rho_{\rm hi}`$ appears; by Lemma 2.11 it holds under a proper prior, under strong LB (for example a proper ridge model), or under a joint condition on both. Two conditions beyond these are each used in one branch: UB in Proposition F.3(a) and Corollary 4.8, and TD in Proposition F.3(b). Lemma F.1 adds Assumption PP, strong LB with FD, or ML (Lemma 2.13), to guarantee that the joint mode exists.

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

**Starting at the ICM point.** The rest of this subsection bounds $`G`$ at the point returned by iterated conditional modes (ICM), with no integrals. The ingredients are in Appendix F: the joint mode exists and ICM converges to it (Lemma F.1); at the joint mode, the gradient of $`\log\pi_\gamma`$ is a sum over groups of the offsets $`\delta_i=E[\beta_i\mid\hat\gamma]-\hat\beta_i`$ between conditional mean and mode; and each offset is bounded a priori, by $`\sqrt q`$ from strong log-concavity alone (Proposition F.2), or more sharply from the curvature range under UB or from the third derivative under TD (Proposition F.3). In practice ICM stops at a tolerance. Corollaries 4.7 and 4.8 below do not need the exact joint mode: they hold at the point ICM returns, provided the last step is a $`\beta`$-step, so that each $`\hat\beta_i`$ is the exact conditional mode, and they pay for inexactness through the computed residual $`r`$. For the mode-centred ridge model (Definition 2.12), the joint mode of the original model is also that of the modified model (Lemma 2.13), so the same start serves the ridge sampler; the conditionals and rates are then those of the modified model.

**Corollary 4.7 (total-variation bound from a priori offsets, without UB).** Suppose Assumptions LC and LB and Condition R hold. Assumption UB is not needed. Let $`\hat\gamma`$ be any point, for example the last $`\gamma`$-iterate of ICM, and let $`\hat\beta_i`$ be the mode of $`f_i(\cdot\mid\hat\gamma)`$ for each $`i`$. Let

```math
r=-\Lambda(\hat\gamma-\mu_\gamma)+\sum_iA_i^\top(\hat\beta_i-H_i\hat\gamma),
```

the residual of the $`\gamma`$-equation of the joint mode, which is $`0`$ when $`(\hat\gamma,\hat\beta)`$ is the joint mode (Lemma F.1). For each group let $`\delta_i=E[\beta_i\mid\hat\gamma]-\hat\beta_i`$, and let $`b_i\ge\|\delta_i\|_{K_i^{\rm lo}}`$ be one of the following, or the smallest of those whose hypotheses hold:

- $`b_i=\sqrt q`$, from step 2 of the proof of Proposition F.2: needs only LC and LB;
- $`b_i=L_iq/2`$, from Proposition F.3(b): needs Assumption TD in addition.

The constant $`L_i`$ is defined under "Use at the ICM point" in Appendix F.3. Let

```math
\bar g=\min\Bigl\{\Bigl(\rho_{\rm hi}\sum_ib_i^2\Bigr)^{1/2},\ \sum_i\bigl\|P_0^{-1/2}A_i^\top(K_i^{\rm lo})^{-1/2}\bigr\|\,b_i\Bigr\},
```

with $`\|\cdot\|`$ the spectral norm. Then $`\|\nabla\log\pi_\gamma(\hat\gamma)\|_{P_0^{-1}}\le\|r\|_{P_0^{-1}}+\bar g`$, and for the chain started at $`\gamma^{(0)}=\hat\gamma`$ and every $`k\ge1`$,

```math
\bigl\|\mathcal L(\gamma^{(k)})-\pi_\gamma\bigr\|_{TV}\le2\Phi\bigl(\tfrac12\rho_{\rm hi}^{\,k}D\bigr)-1,\qquad D=\frac{G+\sqrt{G^2+4p}}{2\sqrt{1-\rho_{\rm hi}}},\quad G=\frac{\|r\|_{P_0^{-1}}+\bar g}{\sqrt{1-\rho_{\rm hi}}} .
```

*Proof.* See Appendix A.7. $`\square`$

**Corollary 4.8 (total-variation bound from a priori offsets, with UB).** Suppose, in addition to the hypotheses of Corollary 4.7, that Assumption UB holds. Then the conclusion of Corollary 4.7 holds with the further admissible choice
- $`b_i=\theta_i\sqrt{c_iq}`$, from Proposition F.3(a),

with $`\theta_i`$ and $`c_i`$ defined under "Use at the ICM point" in Appendix F.3, so that each $`b_i`$ may be the smallest of the three bounds whose hypotheses hold.

*Proof.* See Appendix A.7. $`\square`$

Lineage charts for Corollaries 4.7 and 4.8, showing which assumptions and lemmas each rests on, are in Appendix B.3.

**Procedure 4.9 (run length without the posterior mean or mode).** This procedure assumes LC, LB and Condition R. Step 2 uses UB or TD only in the branch that names it.

**(1) Start.** Compute the joint mode by iterated conditional modes, ending with a $`\beta`$-step so that each $`\hat\beta_i`$ is the exact mode of $`f_i(\cdot\mid\hat\gamma)`$. This is deterministic and cheap: one-dimensional or $`q`$-dimensional optimizations. Under the condition of Lemma F.1, ICM converges to the joint mode. Record the residual $`r`$ of Corollary 4.7.

**(2) Certificate at the start.** Bound the gradient of $`\log\pi_\gamma`$ at the start,

```math
g=\nabla\log\pi_\gamma(\hat\gamma)=-\Lambda(\hat\gamma-\mu_\gamma)+\sum_iA_i^\top\bigl(E[\beta_i\mid\hat\gamma]-H_i\hat\gamma\bigr).
```

- *Default, no integrals:* bound $`\|g\|_{P_0^{-1}}`$ by $`\|r\|_{P_0^{-1}}+\bar g`$, with the per-group offsets of Proposition F.3. Use part (b) when Assumption TD holds (Corollary 4.7), and also part (a) when Assumption UB holds (Corollary 4.8); take the smaller bound for each group. Logit satisfies both; Poisson satisfies neither. For vector $`\beta_i`$, the constant $`L`$ of part (b) is computed from group $`i`$'s design and a bound on the third derivative of the likelihood's cumulant function.
- *Fallback, no integrals:* when neither part applies, as for the Poisson likelihood, use $`b_i=\sqrt q`$ in Corollary 4.7, which reproduces Proposition F.2.
- *Alternatives that use the conditional means:* the exact gradient, a Monte Carlo certificate and a Newton step give smaller constants but are not needed for a valid run length; see Appendix F.5.

**(3) Starting constant.** With $`\|g\|_{P_0^{-1}}`$ replaced by $`\|r\|_{P_0^{-1}}+\bar g`$ when the exact gradient is not computed (then $`D`$ is that of Corollary 4.7 or 4.8), set

```math
G=\frac{\|g\|_{P_0^{-1}}}{\sqrt{1-\rho_{\rm hi}}},\qquad D=\frac{G+\sqrt{G^2+4p}}{2\sqrt{1-\rho_{\rm hi}}} .
```

**(4) Run length.** Run for

```math
k=\max\Bigl\{1,\Bigl\lceil\frac{\log(D/z_\tau)}{\log(1/\rho_{\rm hi})}\Bigr\rceil\Bigr\},\qquad z_\tau=2\Phi^{-1}\Bigl(\frac{1+\tau}2\Bigr),
```

started at $`\hat\gamma`$. Then $`\|\mathcal L(\gamma^{(k)})-\pi_\gamma\|_{TV}\le\tau`$ (Corollary 4.6).

Neither $`\bar\gamma`$ nor $`\gamma^\star`$ is ever computed. The quantity the run length needs is $`E\|\tilde\gamma-\hat\gamma\|^2_{P_0}`$, the expected squared distance from the start to a posterior draw, and Lemma 4.5 bounds it from the gradient at the start alone. As a by-product, $`\|\hat\gamma-\bar\gamma\|_{P_0}\le D`$ by Jensen. For the ridge-modified model, $`\rho_{\rm hi}`$ is replaced by $`\rho^{\rm G}(\omega C^Q)`$ and the conditional expectations are taken under the modified conditionals.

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

**Choosing $`\omega`$ in practice.** Theorem 5.3 leaves one quantity unknown before sampling: the bias term. Its first-order size, $`\tfrac\omega2E_\pi|S-E_\pi S|`$ (Proposition 5.1), is a true-posterior moment. A Laplace approximation at the joint mode gives a closed form for it, through the third and fourth derivatives of the $`\ell_i`$ and Isserlis' theorem. That approximation is poorest exactly where the ridge matters most: groups with little information, whose conditional posteriors are far from Gaussian. The procedure below instead estimates the bias from one run of the ridge sampler, reused as the final sample whenever possible. Only the run-length side carries a guarantee. The bias side is a Monte Carlo estimate, as in the reweighting remark above.

**Reweighting estimate of the bias curve.** Let $`(\gamma^{(i)},\beta^{(i)})`$, $`i=1,\dots,n`$, be the final states of $`n`$ independent ridge chains at weight $`\omega_1`$, each run for the certified length, and let $`S_i=S(\beta^{(i)})`$. Since $`\pi^\omega\propto\pi^{\omega_1}e^{(\omega-\omega_1)S}`$ for every $`\omega\in[0,1]`$, the self-normalized weights

```math
W_i^{(\omega)}=\frac{e^{(\omega-\omega_1)S_i}}{\sum_{l=1}^ne^{(\omega-\omega_1)S_l}}
```

reweight the sample towards $`\pi^\omega`$, and

```math
\widehat{TV}(\omega)=\tfrac12\sum_{i=1}^n\bigl|W_i^{(\omega)}-W_i^{(0)}\bigr|
```

estimates the joint distance $`\|\pi^\omega-\pi\|_{TV}`$, which bounds $`b^\omega`$ from above (Proposition 5.2). The whole curve on $`[0,\omega_1]`$ comes from one run, with no assumption that it is linear. Reweighting is used only downwards, $`\omega\le\omega_1`$. Upward reweighting puts weight $`e^{(\omega-\omega_1)S}`$ on the right tail of $`S`$, which is bounded for the logit likelihood (§E.1) but not for the Poisson likelihood (§E.2). The reliability of the weights is checked with the Pareto-smoothed importance sampling shape estimate $`\hat k`$ (Vehtari, Simpson, Gelman, Yao and Gabry 2024). Because the chains are independent, a bootstrap over chains gives a standard error for $`\widehat{TV}(\omega)`$.

**Procedure 5.4 (calibrated choice of $`\omega`$).** Fix a sampler tolerance $`\tau_s`$, a bias tolerance $`b`$, a default weight $`\omega_0`$ (for example $`0.01`$), a cost fraction $`f\in(0,1)`$ (for example $`0.1`$) and the number $`n`$ of draws wanted. Write $`k(\omega)`$ for the certified run length of Procedure 4.9 for the ridge model at weight $`\omega`$, started at the ICM point.

**(1) Default cost.** Compute $`k(\omega_0)`$. No sampling is needed.

**(2) Cheap default.** If $`n\,k(\omega_0)`$ sweeps are affordable, run $`n`$ chains at $`\omega_0`$ and stop.

**(3) Calibration weight.** Otherwise find $`\omega_{\rm cal}>\omega_0`$ with $`k(\omega_{\rm cal})\approx f\,k(\omega_0)`$. This needs no sampling either. With the offsets $`b_i=\sqrt q`$ of Corollary 4.7, $`k(\omega)`$ is non-increasing in $`\omega`$: a larger floor $`\omega C^Q`$ (Lemma 2.9) gives a smaller rate, because $`\rho^{\rm G}(C)`$ is non-increasing in $`C`$ in the Loewner order (each block-1 conditional covariance shrinks as $`C`$ grows), and $`G`$, $`D`$ and $`1/\log(1/\rho)`$ all increase with $`\rho`$. So bisection applies. For other offsets, use a grid.

**(4) Calibration run.** Run all $`n`$ chains at $`\omega_{\rm cal}`$ for $`k(\omega_{\rm cal})`$ sweeps from the ICM point, and compute $`\widehat{TV}(\omega)`$ on $`[0,\omega_{\rm cal}]`$. Let $`\omega^\star`$ be the largest $`\omega\le\omega_{\rm cal}`$ whose estimate, plus a margin for Monte Carlo error, is at most $`b`$; for example, require the bootstrap upper confidence limit to be at most $`b`$.

**(5) Final sample.** If $`\omega^\star=\omega_{\rm cal}`$, the calibration run is the final sample. Otherwise discard it and run $`n`$ chains at $`\omega^\star`$ for $`k(\omega^\star)`$ sweeps, again from the ICM point.

In either case, by the triangle inequality as in Theorem 5.3,

```math
\bigl\|\mathcal L^{\omega}(\gamma^{(k(\omega))})-\pi_\gamma\bigr\|_{TV}\le\tau_s+b^{\omega},\qquad \omega\in\{\omega_{\rm cal},\omega^\star\},
```

where the first term is certified and $`b^\omega`$ is estimated to be at most $`b`$. The total cost is $`f\,n\,k(\omega_0)`$ sweeps when the calibration run is accepted, and $`f\,n\,k(\omega_0)+n\,k(\omega^\star)`$ otherwise. So the procedure costs at most a fraction $`f`$ more than the default whenever $`\omega^\star\ge\omega_0`$, and less whenever $`\omega^\star`$ is larger. When the bias tolerance forces $`\omega^\star<\omega_0`$, the final run costs more than the default, and the user should be told so.

*Remarks.* **(i) Margin.** The same draws both estimate the bias and decide whether to keep the run, so accepting at $`\widehat{TV}(\omega_{\rm cal})\le b`$ exactly would favour runs whose estimate happens to come out low. The margin in step (4) guards against this. **(ii) No warm start.** It is tempting to start the final run from the calibration draws, whose law $`\pi^{\omega_{\rm cal}}`$ is close to $`\pi^{\omega^\star}`$. But the run length of Procedure 4.9 assumes the deterministic ICM start, and the distance from $`\pi^{\omega_{\rm cal}}`$ to $`\pi^{\omega^\star}`$ is not known before sampling. Restarting from the ICM point keeps the run length certified. **(iii) Splitting the tolerance.** The sampler tolerance enters $`k(\omega)`$ only through $`\log(1/z_{\tau_s})`$, while the bias is roughly linear in $`\omega`$ (Proposition 5.1) and $`1/\log(1/\rho^{\rm G}(\omega C^Q))`$ grows roughly like $`1/\omega`$ for small $`\omega`$. A small $`\tau_s`$ is therefore cheap and a small $`b`$ is expensive. For a total tolerance $`\tau`$, giving most of it to the bias, for example $`b=0.8\tau`$ and $`\tau_s=0.2\tau`$, usually needs fewer sweeps than an even split. **(iv) Chains.** The bias estimate needs an effective sample size large compared with $`1/b^2`$. If $`\hat k\ge0.7`$, the estimate is not trusted, and the calibration is repeated at a smaller $`\omega_{\rm cal}`$ (a larger $`f`$). **(v) Diagnostics.** The final run reports its own $`\widehat{TV}(\omega)`$ against $`\omega=0`$. A value clearly above $`b`$ indicates that the calibration estimate was optimistic.

Whether the bias can be bounded before sampling, so that Procedure 5.4 needs no calibration run, remains open.

---

## 6. Which results apply to which models

Appendix E checks the assumptions of §2.5 for the families used in practice, in generalized linear form, and computes their curvature floors, ceilings and third-derivative constants. This section summarizes what follows from them. The table is for the ridge likelihood $`\ell_i^\omega`$ with $`\omega\in[0,1)`$; the original model is $`\omega=0`$. For every family, Theorem 3.1(1)–(3), Corollaries 4.1–4.6, Corollary 4.7 with $`b_i=\sqrt q`$, Procedure 4.9, Theorem 5.3 and Procedure 5.4 apply whenever Condition R holds. By Lemma 2.11 it holds under a proper prior (PP) for every $`\omega`$, and with any prior satisfying FD for $`\omega>0`$ when every group design has full rank. The table lists what differs.

| Family and link | Floor of $`\ell_i^\omega`$ | UB | TD | Theorem 3.1(4) (rate lower bound) | Corollary 4.7 with TD offsets | Corollary 4.8 (UB offsets) | Proposition 5.2(b) |
|---|---|---|---|---|---|---|---|
| Gaussian, identity (known variance) | $`C_i`$ (the ridge leaves $`\ell_i`$ unchanged) | yes | yes ($`T_i=0`$) | yes | yes | yes | yes, trivially ($`d_i\equiv0`$) |
| Binomial, logit (§E.1) | $`\omega C_i^Q`$ | yes, $`\tfrac14`$ per trial | yes, $`1/(6\sqrt3)`$ per trial | yes | yes | yes | yes |
| Binomial, probit (§E.3) | $`(1-\omega)C_{i,\min}+\omega C_i^Q`$; $`C_{i,\min}\ne0`$ with grouped trials | yes, $`1`$ per trial | yes, $`\approx0.296`$ per trial | yes | yes | yes | no |
| Binomial, cloglog (§E.4) | $`\omega C_i^Q`$ | no | no | no | no | no | no |
| Poisson, log (§E.2) | $`\omega C_i^Q`$ | no | no | no | no | no | no |
| Gamma, log, known shape (§E.5) | $`\omega C_i^Q`$ | no | no | no | no | no | no |

The UB and TD constants are those of the original likelihood; for $`\ell_i^\omega`$ the ceiling is $`(1-\omega)C_{i,\max}+\omega C_i^Q`$ and the third-derivative constant is $`(1-\omega)T_i`$. For the Gaussian family $`T_{m_i}=\ell_i`$, so $`\ell_i^\omega=\ell_i`$ for every $`\omega`$, and strong LB holds without the ridge whenever the group design has full rank. The practical reading of the table is that, for $`\omega>0`$, every family has a positive-definite floor wherever the group design has full rank, so the rate stays below one however weak the prior; logit and probit models can also use the sharper offsets of Corollary 4.8 and Proposition F.3(b), while cloglog, Poisson and Gamma models use $`b_i=\sqrt q`$ or the exact gradient. For the bias side, every family is covered by Propositions 5.1 and 5.2(a) for $`\omega<\tfrac12`$, and the logit family also by Proposition 5.2(b).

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

## Appendix B. Which results use which assumptions

### B.1 Assumptions behind each result

| result | LC | LB | UB | Condition R | other conditions |
|---|---|---|---|---|---|
| Lemma 2.8 (smoothness from UB) | ✓ | — | ✓ | — | — |
| Lemma 2.13 (existence of the mode-centred ridge model) | ✓ | — | — | (3) gives R for it | ML; $`\ell_i`$ in $`C^2`$ and bounded above |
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
| Corollaries 4.1–4.6, Lemma 4.5, Proposition F.2, Proposition F.4, Proposition A.11 | ✓ | ✓ | — | ✓ (except 4.2–4.4) | — |
| Lemma F.1 (joint mode; ICM converges) | ✓ | ✓ | — | — | PP, or strong LB with FD, or ML (Lemma 2.13) |
| Proposition F.3(a) at the ICM point | ✓ | ✓ | ✓ | — | — |
| Sharpening of Proposition F.2 under UB (Appendix A.8) | ✓ | ✓ | ✓ | ✓ | — |
| Proposition F.3(b) at the ICM point | ✓ | ✓ | — | — | TD |
| Corollary 4.7 | ✓ | ✓ | — | ✓ | TD only for the choice from F.3(b) |
| Corollary 4.8 | ✓ | ✓ | ✓ | ✓ | TD only for the choice from F.3(b) |
| Procedure 4.9 | ✓ | ✓ | only in the branch using F.3(a) | ✓ | TD only in the branch using F.3(b) |
| Propositions 5.1–5.2, Theorem 5.3 | ✓ | — (supplied by the ridge) | — | for Theorem 5.3, for the modified model | moment conditions in each statement |

Lemmas A.1–A.4, A.9 and A.10 and Proposition F.3 as stated are general facts about densities and Markov kernels. Their hypotheses, including the derivative conditions of Proposition F.3, are in their statements, and they use none of the assumptions of §2.5 directly. No result needs smoothness of $`\ell_i`$ beyond what LC, LB and UB give, except Proposition F.3(b) through Assumption TD.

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
  D22["Definition 2.14<br/>admissible set 𝒞"]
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

### B.3 Lineage of Corollaries 4.7 and 4.8

**Lineage of Corollary 4.7.** Solid coral boxes are the hypotheses of the corollary: LC, LB and Condition R. Dashed coral boxes are needed only for the branch they feed. TD is needed only for the choice of $`b_i`$ from Proposition F.3(b); without it, $`b_i=\sqrt q`$ from Proposition F.2 is always available. The condition of Lemma F.1 only guarantees that ICM reaches the joint mode, where $`r=0`$; without it, the corollary still holds at whatever point ICM returns, with the computed residual $`r`$. UB does not appear.

```mermaid
flowchart TD
  LC["Assumption LC<br/>log-concave likelihood"]:::asm
  LB["Assumption LB<br/>curvature floor C_i,min"]:::asm
  CR["Condition R<br/>ρ_hi < 1"]:::asm
  TD["Assumption TD<br/>bounded third derivative"]:::opt
  JM["PP, strong LB with FD, or ML<br/>(proper prior; positive floors and full-rank design; enough groups with an MLE)"]:::opt
  LA5["Lemma A.5<br/>conditionals K_i^lo-strongly log-concave"]
  P48["Proposition F.2, step 2<br/>b_i = √q"]
  P49b["Proposition F.3(b)<br/>b_i from the third derivative"]
  L47["Lemma F.1<br/>joint mode exists; ICM converges"]
  RR["Residual r of the γ-equation<br/>r = 0 at the joint mode"]
  GI["Gradient identity<br/>∇ log π_γ(γ̂) = r + Σ A_iᵀ δ_i"]
  AG["Aggregation over groups<br/>‖g‖ ≤ ‖r‖ + ḡ"]
  L45["Lemma 4.5<br/>gradient certificate"]
  L7["Lemma A.7(2)<br/>curvature floor of π_γ"]
  T2["Theorem 3.1(2)<br/>total-variation bound"]
  BI["Per-group offsets at the start<br/>‖δ_i‖ ≤ b_i, with b_i = √q or from TD"]
  C410["Corollary 4.7, without UB<br/>TV ≤ 2Φ(½ ρ_hi^k D) − 1"]:::thm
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

**Lineage of Corollary 4.8.** The chain is that of Corollary 4.7 with one more branch. UB, now a hypothesis (solid), gives the Lipschitz gradient and the curvature ceiling through Lemma 2.8, which Proposition F.3(a) needs alongside the strong log-concavity of Lemma A.5. The new choice of $`b_i`$ joins the per-group offsets, and everything after that step is unchanged.

```mermaid
flowchart TD
  LC["Assumption LC<br/>log-concave likelihood"]:::asm
  LB["Assumption LB<br/>curvature floor C_i,min"]:::asm
  CR["Condition R<br/>ρ_hi < 1"]:::asm
  TD["Assumption TD<br/>bounded third derivative"]:::opt
  JM["PP, strong LB with FD, or ML<br/>(proper prior; positive floors and full-rank design; enough groups with an MLE)"]:::opt
  LA5["Lemma A.5<br/>conditionals K_i^lo-strongly log-concave"]
  P48["Proposition F.2, step 2<br/>b_i = √q"]
  P49b["Proposition F.3(b)<br/>b_i from the third derivative"]
  L47["Lemma F.1<br/>joint mode exists; ICM converges"]
  RR["Residual r of the γ-equation<br/>r = 0 at the joint mode"]
  GI["Gradient identity<br/>∇ log π_γ(γ̂) = r + Σ A_iᵀ δ_i"]
  AG["Aggregation over groups<br/>‖g‖ ≤ ‖r‖ + ḡ"]
  L45["Lemma 4.5<br/>gradient certificate"]
  L7["Lemma A.7(2)<br/>curvature floor of π_γ"]
  T2["Theorem 3.1(2)<br/>total-variation bound"]
  UB["Assumption UB<br/>curvature ceiling C_i,max"]:::asm
  L28["Lemma 2.8<br/>Lipschitz gradient from UB"]
  P49a["Proposition F.3(a)<br/>b_i from the curvature range"]
  BI["Per-group offsets at the start<br/>‖δ_i‖ ≤ b_i, smallest of the three bounds"]
  C411["Corollary 4.8, with UB<br/>TV ≤ 2Φ(½ ρ_hi^k D) − 1"]:::thm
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

## Appendix E. Families

This appendix checks the assumptions of §2.5 for the families used in practice. By the convention of §2.3, Sections 3 and 4 are applied to the **ridge-modified** likelihoods $`\ell_i^\omega=(1-\omega)\ell_i+\omega T_{m_i}`$, so these are what must satisfy the assumptions. The original model is the case $`\omega=0`$. At $`\omega=1`$, $`\ell_i^1=T_{m_i}`$ is a Gaussian log-likelihood for every family, and every assumption holds; the families differ only for $`\omega\in[0,1)`$.

**From the original likelihood to the ridge likelihood.** For each family it is enough to check the original $`\ell_i`$, because the properties transfer as follows for $`\omega\in[0,1)`$ (Lemma 2.9).

- **LC** holds for $`\ell_i^\omega`$ if it holds for $`\ell_i`$, since $`T_{m_i}`$ is a concave quadratic.
- **Floor.** If $`C_{i,\min}`$ is a floor for $`\ell_i`$, then $`C^\omega_{i,\min}=(1-\omega)C_{i,\min}+\omega C_i^Q`$ is a floor for $`\ell_i^\omega`$.
- **Ceiling.** If $`C_{i,\max}`$ is a ceiling for $`\ell_i`$, then $`C^\omega_{i,\max}=(1-\omega)C_{i,\max}+\omega C_i^Q`$ is a ceiling for $`\ell_i^\omega`$. If $`\ell_i`$ has no finite ceiling, neither has $`\ell_i^\omega`$.
- **Third derivative.** $`D^3\ell_i^\omega=(1-\omega)D^3\ell_i`$, because $`T_{m_i}`$ is quadratic. So TD holds for $`\ell_i^\omega`$ with $`T_i^\omega=(1-\omega)T_i`$ exactly when it holds for $`\ell_i`$.
- **Strong LB.** For $`\omega>0`$, $`C^\omega_{i,\min}\succeq\omega C_i^Q`$. For every family below, the weight $`w_{ij}`$ defined next is positive at every finite linear predictor, so $`C_i^Q\succ0`$ exactly when group $`i`$'s design has full rank $`q`$ (Lemma 2.11). This holds even for groups with separation in a binomial model or with all-zero counts in a Poisson model, because the reference point $`m_i`$ is finite: it is the $`\beta_i`$-component of the joint mode, which exists under PP or ML (Lemma 2.13).

So the ridge supplies the positive floor that most of these families lack, and it neither creates nor removes a ceiling or a bounded third derivative. The ridge gap $`d_i=T_{m_i}-\ell_i`$ of §5 does not depend on $`\omega`$, so its properties are those of the original likelihood.

**Generalized linear form.** Group $`i`$ has observations $`j=1,\dots,n_i`$ with design rows $`x_{ij}\in\mathbb R^q`$, offsets $`o_{ij}`$ and linear predictors $`\eta_{ij}=o_{ij}+x_{ij}^\top\beta_i`$, so that

```math
\ell_i(\beta_i)=\sum_ja_{ij}(\eta_{ij}),\qquad -\nabla^2\ell_i(\beta_i)=\sum_jw_{ij}(\eta_{ij})\,x_{ij}x_{ij}^\top,\quad w_{ij}=-a_{ij}'' ,
```

where $`a_{ij}`$ is the log-likelihood of observation $`j`$ as a function of its linear predictor. Every assumption for $`\ell_i`$ then reduces to a property of the scalar functions $`a_{ij}`$:

- **LC** holds if every $`a_{ij}`$ is finite and concave on $`\mathbb R`$, that is, $`w_{ij}\ge0`$.
- **LB** holds with $`C_{i,\min}=\sum_j\underline w_{ij}x_{ij}x_{ij}^\top`$ whenever $`w_{ij}\ge\underline w_{ij}\ge0`$ for all $`\eta`$; always with $`\underline w_{ij}=0`$. For the logit, complementary log-log, Poisson and Gamma families $`\inf_\eta w_{ij}(\eta)=0`$, so $`0`$ is the only global floor of $`\ell_i`$ (Corollary 4.3), and the floor of $`\ell_i^\omega`$ is $`\omega C_i^Q`$. The exceptions are the Gaussian family and the probit link with grouped trials (§E.3).
- **UB** holds if $`w_{ij}\le\bar w_{ij}<\infty`$ for all $`\eta`$, with ceiling $`C_{i,\max}=\sum_j\bar w_{ij}x_{ij}x_{ij}^\top`$.
- **TD** holds if $`|a_{ij}'''|\le\bar t_{ij}<\infty`$, with $`T_i\le\sum_j\bar t_{ij}\|x_{ij}\|^3`$, since $`|D^3\ell_i[u,u,v]|=|\sum_ja_{ij}'''(x_{ij}^\top u)^2(x_{ij}^\top v)|`$.

For display, the subsections write the scalar case of a group intercept with $`n_i`$ binomial trials or Poisson exposures; the per-observation constants carry over to the general form unchanged.

*Remark (observed and expected curvature).* For a link $`\mu=F(\eta)`$ with variance function $`V`$,

```math
w_{ij}(\eta)=\frac{F'(\eta)^2}{V(\mu)}-(y_{ij}-\mu)\,\frac{d}{d\eta}\Bigl(\frac{F'(\eta)}{V(\mu)}\Bigr).
```

The first term is the expected (Fisher) weight. For a canonical link $`F'=V`$, the second term vanishes, and the two weights coincide: logit, Poisson-log and Gaussian-identity below. For the probit and complementary log-log links and for Gamma regression with the log link they differ, and the second term depends on $`y_{ij}`$. Everything in this paper uses the observed curvature: the floors and ceilings of Definition 2.7, the reference curvature $`C_i^Q=-\nabla^2\ell_i(m_i)`$ of the ridge, and so the floor $`\omega C_i^Q`$ of Lemma 2.9.

*Remark (the exponential moment of §5).* Under LC and Assumption PP, $`E_\pi e^{2\omega S}<\infty`$ for every $`\omega<\tfrac12`$, for every family. Indeed $`e^{2\omega S}\pi\propto e^{(1-2\omega)\ell+2\omega T}\times\text{prior}`$, where each $`T_{m_i}`$ is a concave quadratic and $`(1-2\omega)\ell_i\le(1-2\omega)\bigl(\ell_i(m_i)+g_i^\top(\beta_i-m_i)\bigr)`$ for a supergradient $`g_i`$, so the integrand is bounded by the exponential of an affine function times a proper Gaussian prior. So Propositions 5.1 and 5.2(a) apply to every family below for $`\omega<\tfrac12`$. Proposition 5.2(b) needs more, namely $`S\le M`$, and that holds only when every $`d_i`$ is bounded above.

### E.1 Binomial logit

$`\ell_i(\beta_i)=y_i\beta_i-n_i\log(1+e^{\beta_i})`$ and $`-\ell_i''(\beta_i)=n_iw(\beta_i)\in(0,n_i/4]`$, with $`w=p(1-p)`$.

**Original likelihood:** LC; floor $`0`$ only; ceiling $`C_{i,\max}=n_i/4`$; TD with $`T_i=n_i/(6\sqrt3)`$.

**Ridge likelihood:** floor $`\omega C_i^Q`$; ceiling $`(1-\omega)n_i/4+\omega C_i^Q`$; TD with $`(1-\omega)T_i`$.

- **Rate.** At $`\omega=0`$ the only floor is $`0`$, so Corollary 4.3 applies, and $`\rho_{\rm hi}`$ tends to one as the prior weakens. For $`\omega>0`$ and a full-rank group design the floor is positive definite, and Corollary 4.4 keeps $`\rho_{\rm hi}`$ below one however weak the prior.
- **Lower bound on the rate.** By Theorem 3.1(4), $`\rho_\star\ge\rho_{\rm lo}=\lambda_{\min}(\tilde A(C^\omega_{\max}))`$. At $`\omega=0`$ and for scalar $`\gamma`$ this is $`\rho^{\rm G}(n/4)`$ (Böhning): no logit hierarchical model mixes faster than the Gaussian model with group precisions $`n_i/4`$.
- **Starting values.** UB and TD hold for every $`\omega<1`$, so Corollary 4.7 with either choice of $`b_i`$ and Corollary 4.8 apply.
- **$`d_i=T_{m_i}-\ell_i`$ is bounded above.** The tangent quadratic exceeds $`\ell_i`$ only on a bounded interval, and $`d_i\to-\infty`$ quadratically. So Proposition 5.2(b) applies, with $`M`$ computed by one-dimensional maximization.

### E.2 Poisson

$`\ell_i(\beta_i)=y_i\beta_i-n_ie^{\beta_i}`$ and $`-\ell_i''(\beta_i)=n_ie^{\beta_i}\in(0,\infty)`$.

**Original likelihood:** LC; floor $`0`$ only. UB and TD fail.

**Ridge likelihood:** floor $`\omega C_i^Q`$, positive even when $`y_i=0`$; no ceiling; TD fails.

- **Everything except Theorem 3.1(4) applies.** The contraction, the total-variation bound, $`\rho_\star\le\rho_{\rm hi}`$, the starting-value results of §4.3 and the results of §5 hold, with the rate controlled by the floor $`\omega C^Q`$.
- **What is lost without UB:** the lower bound on the rate, Theorem 3.1(4); the Cramér–Rao bound, Lemma A.6(2); and the curvature-ratio offsets, Proposition F.3(a) and Corollary 4.8, together with the UB sharpening of Proposition F.2 in Appendix A.8. Proposition F.3(b) is also unavailable, since TD fails: the third derivative $`-(1-\omega)n_ie^{\beta_i}`$ is unbounded. At the ICM point, use $`b_i=\sqrt q`$ in Corollary 4.7 or the exact gradient (Lemma 4.5).
- **$`d_i`$ is unbounded above** ($`d_i(\beta_i)\to+\infty`$ as $`\beta_i\to+\infty`$), but $`E_\pi e^{2\omega S}<\infty`$ for $`\omega<\tfrac12`$ (second remark at the start of this appendix). So Propositions 5.1 and 5.2(a) apply.

### E.3 Binomial probit

$`a_{ij}(\eta)=y_{ij}\log\Phi(\eta)+(n_{ij}-y_{ij})\log\Phi(-\eta)`$. With $`\lambda_1=\phi(\eta)/\Phi(\eta)`$ and $`\lambda_0=\phi(\eta)/\Phi(-\eta)`$,

```math
w_{ij}(\eta)=y_{ij}\,\lambda_1(\eta+\lambda_1)+(n_{ij}-y_{ij})\,\lambda_0(\lambda_0-\eta),
```

and each of the two terms per trial lies in $`(0,1)`$. This is the classical bound on the derivative of the inverse Mills ratio (Sampford 1953).

**Original likelihood:** LC; floor $`C_{i,\min}=\sum_j\underline w_{ij}x_{ij}x_{ij}^\top`$ with $`\underline w_{ij}=\inf_\eta w_{ij}(\eta)`$; ceiling with $`\bar w_{ij}=n_{ij}`$; TD with $`\bar t_{ij}=n_{ij}\sup_\eta|s'(\eta)|\approx0.296\,n_{ij}`$, where $`s(\eta)=\lambda_1(\eta+\lambda_1)`$ is the per-trial curvature (computed numerically; the same constant serves the failure term by symmetry).

**Ridge likelihood:** floor $`(1-\omega)C_{i,\min}+\omega C_i^Q`$; ceiling $`(1-\omega)C_{i,\max}+\omega C_i^Q`$; TD with $`(1-\omega)T_i`$.

- **Grouped trials give a positive floor without the ridge.** As $`\eta\to+\infty`$, $`w_{ij}\to n_{ij}-y_{ij}`$, and as $`\eta\to-\infty`$, $`w_{ij}\to y_{ij}`$, because the probit tails are Gaussian. So $`\underline w_{ij}>0`$ whenever $`0<y_{ij}<n_{ij}`$; numerically it is about $`0.471\,n_{ij}`$ when $`y_{ij}=n_{ij}/2`$ and about $`0.096\,n_{ij}`$ when $`y_{ij}=1`$ of $`n_{ij}=10`$. If those observations' design rows span $`\mathbb R^q`$, the floor is positive definite even at $`\omega=0`$, and Corollary 4.4 keeps $`\rho_{\rm hi}`$ below one however weak the prior. For binary data ($`n_{ij}=1`$) every $`\underline w_{ij}=0`$, and the floor is $`\omega C_i^Q`$, as for the logit.
- **The probit link behaves like the logit for every other result except Proposition 5.2(b).** Theorem 3.1(4), Corollary 4.7 with either choice of $`b_i`$, and Corollary 4.8 all apply.
- **The ceiling is four times the logit's per trial** ($`1`$ against $`\tfrac14`$, on the linear-predictor scale). So in Proposition F.3(a) the curvature range is wider, and the offsets are smaller only in groups whose curvature is dominated by the prior.
- **$`d_i`$ need not be bounded above.** In the tail where the failures dominate, $`\ell_i\approx-\tfrac12(n_i-y_i)\beta_i^2`$, while $`T_{m_i}`$ falls like $`-\tfrac12C_i^Q\beta_i^2`$ with $`C_i^Q<n_i`$. If $`n_i-y_i>C_i^Q`$, then $`d_i\to+\infty`$ quadratically. Under UB, $`d_i(m_i+h)\le\tfrac12h^\top(C_{i,\max}-C_i^Q)h`$, so the growth is at most quadratic, but Proposition 5.2(b) does not apply in general. Propositions 5.1 and 5.2(a) apply for $`\omega<\tfrac12`$.
- **Observed and expected curvature differ.** The probit link is not canonical, so the first remark at the start of this appendix applies.

### E.4 Binomial complementary log-log

$`a_{ij}(\eta)=y_{ij}\log\bigl(1-e^{-e^\eta}\bigr)-(n_{ij}-y_{ij})e^\eta`$. With $`u=e^\eta`$ and $`g=u/(e^u-1)`$,

```math
w_{ij}(\eta)=y_{ij}\,g\,(u+g-1)+(n_{ij}-y_{ij})\,u .
```

The success term is bounded, with per-trial maximum $`\approx0.413`$ near $`\eta\approx0.62`$ (computed numerically). The failure term $`(n_{ij}-y_{ij})e^\eta`$ is unbounded.

**Original likelihood:** LC; floor $`0`$ only. UB and TD fail for every group with at least one failure, since the failure term has unbounded second and third derivatives. They hold only for groups with $`y_{ij}=n_{ij}`$ for all $`j`$.

**Ridge likelihood:** floor $`\omega C_i^Q`$; no ceiling and no bounded third derivative in groups with a failure.

- **The complementary log-log link behaves like the Poisson family.** Its failure term is exactly a Poisson log-likelihood in $`\eta`$ with no counts. Everything except Theorem 3.1(4) applies, as in §E.2. At the ICM point, use $`b_i=\sqrt q`$ in Corollary 4.7 (Proposition F.2), or the exact gradient. Corollary 4.8 and Proposition F.3(b) are not available.
- **$`d_i`$ is unbounded above,** growing exponentially as $`\beta_i\to+\infty`$ through the failure term. Propositions 5.1 and 5.2(a) apply for $`\omega<\tfrac12`$; Proposition 5.2(b) does not.
- **Observed and expected curvature differ.** The link is not canonical.

### E.5 Gamma regression with the log link

For $`y_{ij}>0`$ with mean $`\mu_{ij}=e^{\eta_{ij}}`$ and a **known** shape $`\nu`$, $`a_{ij}(\eta)=-\nu\bigl(y_{ij}e^{-\eta}+\eta\bigr)`$ up to a constant, and

```math
w_{ij}(\eta)=\nu\,y_{ij}\,e^{-\eta}\in(0,\infty),\qquad a_{ij}'''(\eta)=-\nu\,y_{ij}\,e^{-\eta}.
```

**Original likelihood:** LC; floor $`0`$ only. UB and TD fail, since the curvature and the third derivative grow without bound as $`\eta\to-\infty`$.

**Ridge likelihood:** floor $`\omega C_i^Q`$; no ceiling; TD fails.

- **Gamma regression with the log link is a mirror image of the Poisson family:** its curvature is unbounded as $`\eta\to-\infty`$ instead of $`+\infty`$. Everything except Theorem 3.1(4) applies, with the same starting-value choices as for Poisson. $`d_i`$ is unbounded above, and Propositions 5.1 and 5.2(a) apply for $`\omega<\tfrac12`$.
- **The shape must be fixed.** With $`\nu`$ known, the model is a hierarchical GLM of the form of §2.1. An unknown shape, like an unknown group covariance $`\Psi_i`$, adds a block that the two-block analysis does not cover.
- **Other Gamma links are outside the scope.** The canonical (inverse) and identity links give log-likelihoods that are finite only on a half-space of $`\eta`$, so they fail Assumption LC as stated, which requires $`\ell_i`$ finite on $`\mathbb R^q`$. The same applies to the identity link for the binomial and Poisson families. Extending LC to extended-valued concave functions would need the admissible region to be handled in the sampler and in the proofs, and is not attempted here.

---

## Appendix F. Starting values at the ICM point

This appendix collects the results behind Corollaries 4.7 and 4.8 and Procedure 4.9: existence of the joint mode and convergence of ICM (F.1), the a priori offset bounds (F.2–F.3), a Monte Carlo certificate (F.4), and the optional gradient routes of Procedure 4.9 with a numerical check (F.5). Their proofs are in Appendix A.7.

### F.1 The joint mode

**Lemma F.1 (the joint mode).** Suppose Assumptions LC and LB hold, and either Assumption PP holds, or LB holds in its strong form (every $`C_{i,\min}\succ0`$) and $`P_0\succ0`$, which with a flat prior is Assumption FD. Then the joint posterior $`\pi(\gamma,\beta)`$ is strongly log-concave and has a unique mode $`(\hat\gamma,\hat\beta)`$. It is characterized by two conditions: each $`\hat\beta_i`$ is the mode of $`f_i(\cdot\mid\hat\gamma)`$, and

```math
-\Lambda(\hat\gamma-\mu_\gamma)+\sum_iA_i^\top(\hat\beta_i-H_i\hat\gamma)=0 .
```

Iterated conditional modes (ICM), which maximizes alternately over $`\gamma`$ and over each $`\beta_i`$, converges to it.

Under Assumption ML instead, with any $`\Lambda\succeq0`$, the joint mode of the original model exists by Lemma 2.13, and it is unique when $`\ell_i`$ is strictly concave for $`i\in\mathcal G`$; the joint posterior need not then be strongly log-concave. ICM still converges to it, because the sublevel sets of $`-\log\pi`$ are bounded (proof of Lemma 2.13) and the result of Tseng (2001) cited in the proof requires only that and the smooth-plus-separable structure.

*Proof.* See Appendix A.7. $`\square`$

### F.2 An a priori bound at the joint mode

**Proposition F.2 (a priori bound at the joint mode).** Suppose Assumptions LC and LB and Condition R hold, and the joint mode $`(\hat\gamma,\hat\beta)`$ of the posterior exists, as it does under the condition of Lemma F.1. Then

```math
\|\nabla\log\pi_\gamma(\hat\gamma)\|^2_{P_0^{-1}}\le\rho_{\rm hi}\sum_iq_i,\qquad\text{so}\qquad G(\hat\gamma)\le\sqrt{\frac{\rho_{\rm hi}\sum_iq_i}{1-\rho_{\rm hi}}} .
```

*Proof.* See Appendix A.7. $`\square`$

*Remarks on Proposition F.2.*

1. **The bound is valid but conservative.** Step 2 of its proof (Appendix A.7) is nearly sharp in the worst case: a half-Gaussian attains $`\|\delta\|_K=\sqrt{2/\pi}`$ in one dimension. But that is a density with unbounded skewness. For GLM conditionals the offset is driven by the skewness; to first order, $`\|\delta_i\|_{K}\approx|\varepsilon_i|/2`$ (formal). The a priori bound therefore overstates the gradient by an order of magnitude or more, and through $`D\approx\|g\|_{P_0^{-1}}/(1-\rho_{\rm hi})`$ that error is multiplied by $`1/(1-\rho_{\rm hi})`$.
2. **Its $`J`$-dependence is real.** When the groups' skews have the same sign, $`\hat\gamma-\gamma^\star`$ is of order one in absolute terms, while the posterior s.d. of $`\gamma`$ shrinks like $`J^{-1/2}`$. So in posterior units the joint mode does drift away from the marginal mode as $`J`$ grows. The cost is only logarithmic in the run length.

**Remark (the ridge sampler and the joint mode).** This is the mode-centred ridge model of Definition 2.12, and the remark is part (3) of Lemma 2.13. Since $`\nabla T_{m_i}(m_i)=\nabla\ell_i(m_i)`$, the ridge leaves the log-likelihood gradient unchanged at the centre. If the centres are the $`\beta`$-components of the joint mode of the original model, that point is also the joint mode of the modified model: the $`\gamma`$-equation does not involve the likelihood, and the $`\beta_i`$-equations are unchanged because the gradients agree at the centres. So the ICM point and Proposition F.2 carry over to the ridge sampler. With the gradient certificate (Lemma 4.5) this requirement is not needed, but the conditional means must then be computed under the modified model.

Appendix A.8 has a modest further sharpening of Proposition F.2 under UB, and Proposition A.11 on random starts, including averages of pilot chains.

### F.3 Sharper a priori offsets

The bound of Proposition F.2 uses only strong log-concavity of each group's conditional, so it allows the worst case, a half-Gaussian, in every group. The next result sharpens the per-group offsets using the shape of the conditional: the range of its curvature, or a bound on its third derivative. It still needs no integrals, and it is the recommended a priori route in Procedure 4.9.

**Proposition F.3 (sharper a priori offsets).** Let $`f`$ be a density on $`\mathbb R^q`$ with potential $`U`$, mode $`m`$ and mean $`\mu`$, and let $`\delta=\mu-m`$. Suppose $`f`$ is $`K_{\rm lo}`$-strongly log-concave (Definition 2.6). The two parts need different additional hypotheses on $`U`$.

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

*Which assumptions supply these hypotheses.* Proposition F.3 is stated for a generic density, so its hypotheses are conditions on $`f`$, not on the model. For group $`i`$'s conditional $`f_i(\cdot\mid\hat\gamma)`$ they are supplied as follows: strong log-concavity with $`K_{\rm lo}=K_i^{\rm lo}`$ by LC and LB (Lemma A.5); the extra hypotheses of part (a) by UB (Lemma 2.8); those of part (b) by TD. UB is not needed for part (b), and TD is not needed for part (a).

*Use at the ICM point.* Apply Proposition F.3 to each conditional $`f_i(\cdot\mid\hat\gamma)`$. Its potential is $`U_i(\beta_i)=-\ell_i(\beta_i)+\tfrac12\beta_i^\top\Psi_i^{-1}\beta_i-\theta_i^\top\beta_i`$, its mode is $`\hat\beta_i`$, and it is $`K_i^{\rm lo}`$-strongly log-concave by Lemma A.5, under LC and LB.

- *Part (a) needs Assumption UB.* Lemma 2.8 then supplies the locally Lipschitz gradient and the bound $`\nabla^2U_i\preceq K_i^{\rm hi}`$. Write $`\theta_i`$ and $`c_i`$ for the constants of part (a) with $`K_{\rm lo}=K_i^{\rm lo}`$ and $`K_{\rm hi}=K_i^{\rm hi}`$.
- *Part (b) needs Assumption TD, and not UB.* Under TD, $`U_i\in C^3`$ with $`D^3U_i=-D^3\ell_i`$. With $`A_i=\nabla^2U_i(\hat\beta_i)=-\nabla^2\ell_i(\hat\beta_i)+\Psi_i^{-1}`$, the hypothesis of part (b) holds with $`L_i=\sup_y\sup_{u,v\ne0}|D^3\ell_i(y)[u,u,v]|/(\|u\|^2_{K_i^{\rm lo}}\|v\|_{A_i})`$, and $`L_i\le T_i/\bigl(\lambda_{\min}(K_i^{\rm lo})\lambda_{\min}(A_i)^{1/2}\bigr)<\infty`$. $`L_i`$ depends on the start only through $`A_i`$, which is computed at the ICM point.
- *Norms.* Since $`K_i^{\rm lo}\preceq\bar M`$ and $`K_i^{\rm lo}\preceq A_i`$, either part also bounds $`\|\delta_i\|_{K_i^{\rm lo}}`$, the norm used to aggregate over groups in Corollaries 4.7 and 4.8.
- *When neither UB nor TD holds,* as for the Poisson likelihood, use Proposition F.2, or the exact gradient with Lemma 4.5.

Everything is evaluated at the ICM point, with no integrals.

*Logit constants* (ridge weight $`\omega`$, centred at $`\hat\beta_i`$, scalar $`\beta_i`$):

- $`\kappa_{\rm lo}=\omega c_i^Q+\Psi_i^{-1}`$;
- $`\kappa_{\rm hi}=(1-\omega)n_i/4+\omega c_i^Q+\Psi_i^{-1}`$;
- $`a_i=n_iw(\hat\beta_i)+\Psi_i^{-1}`$;
- $`L_3=(1-\omega)\,n_i\sup_p|w(1-2p)|=(1-\omega)\,n_i/(6\sqrt3)`$.

*What remains loose.*

1. In (b), $`E h^2\le1/\kappa_{\rm lo}`$ uses the global floor, which for small $`\omega`$ is close to the prior precision alone. The actual curvature near the mode is about twice that in the example.
2. The aggregation ignores signs, so there is no cancellation between groups.
3. The factor $`1/(1-\rho_{\rm hi})`$ from the global floor of $`\pi_\gamma`$ multiplies whatever gradient bound is used. Only the exact gradient (Lemma 4.5) avoids paying it on a loose bound.

**Check** (`start_values/apriori_bounds.py`; same model, data and ridge as the check in Appendix F.5, $`\omega=0.01`$, $`\tau=0.01`$). Per-group offsets in $`\sqrt{\kappa_{\rm lo}}`$ units: actual maximum $`0.039`$; the bound $`1`$ of Proposition F.2; ratio bound (a) $`0.38`$; third-derivative bound (b) $`0.074`$–$`0.085`$.

| a priori gradient bound at the ICM point | $`H_i`$ on $`[-1,1]`$: $`\Vert g\Vert `$ bound | $`D`$ | iterations | $`H_i\equiv1`$: iterations |
|---|---|---|---|---|
| Proposition F.2 (offsets $`\le1`$, Cauchy–Schwarz) | 4.445 | 373.6 | 803 | 823 |
| (a) ratio bound, Cauchy–Schwarz | 1.687 | 142.3 | 722 | 741 |
| (b) third-derivative bound, Cauchy–Schwarz | 0.347 | 31.8 | 597 | 613 |
| (b) third-derivative bound, triangle inequality | 0.301 | 28.3 | 587 | 613 |
| exact gradient (quadrature, not a priori) | 0.047 | 11.4 | 511 | 529 |


### F.4 A Monte Carlo certificate

**Proposition F.4 (Monte Carlo certificate, for vector $`\beta_i`$).** Suppose Assumptions LC and LB and Condition R hold. At a fixed point $`c`$, draw $`M`$ independent exact samples from each $`f_i(\cdot\mid c)`$, with no chain and no burn-in, let $`\bar\beta_i`$ be their averages, and set $`\hat g=-\Lambda(c-\mu_\gamma)+\sum_iA_i^\top(\bar\beta_i-H_ic)`$. Then

```math
E\|\hat g-\nabla\log\pi_\gamma(c)\|^2_{P_0^{-1}}\le\frac{\mathrm{tr}\tilde A(C_{\min})}M\le\frac{p\,\rho_{\rm hi}}M,
```

independently of $`J`$. Hence, with probability at least $`1-\alpha`$ over the draws,

```math
G(c)\le\frac{\|\hat g\|_{P_0^{-1}}+\sqrt{p\rho_{\rm hi}/(\alpha M)}}{\sqrt{1-\rho_{\rm hi}}} .
```

*Proof.* See Appendix A.7. $`\square`$

### F.5 Optional gradient routes and a numerical check

Step (2) of Procedure 4.9 can replace the a priori bound by one of the following, at the cost of computing conditional means.

- *Exact gradient, when the conditional means are available:* in closed form, as for piecewise-quadratic likelihoods, or by quadrature for scalar $`\beta_i`$, inflating $`\|g\|`$ by the quadrature error bound. Monte Carlo with exact block-1 draws (Proposition F.4) is a further option for vector $`\beta_i`$. The exact gradient gives the smallest constant, but it is not needed for a valid run length.
- *Newton step:* one step, $`\hat\gamma\leftarrow\hat\gamma+\bigl(P_0-\sum_iA_i^\top\mathrm{Cov}(\beta_i\mid\hat\gamma)A_i\bigr)^{-1}g`$, which needs the conditional means and variances. Then recompute $`g`$ at the new point.

**Check** (`start_values/icm_check.py`). Logit, $`J=20`$, $`n_i=10`$, $`\Psi_i=0.5`$, $`\Lambda=0.01`$, the simulated $`y_i`$ of §7. Ridge with $`\omega=0.01`$, centred at the ICM point (Definition 2.1 and the remark after Proposition F.2), so the ICM point is the joint mode of the modified model. $`\pi_\gamma`$, its mode and mean, and the exact gradient are computed by quadrature. $`\rho_{\rm hi}=0.9881`$, $`\sqrt{p/(1-\rho_{\rm hi})}=9.16`$, $`\tau=0.01`$.

| starting constant $`D`$ | $`H_i`$ on $`[-1,1]`$: $`D`$ | iterations | $`H_i\equiv1`$: $`D`$ | iterations |
|---|---|---|---|---|
| ICM point, Prop. F.2 a priori gradient, via the mode–mean triangle inequality and Prop. A.11 | 382.6 | 805 | 391.5 | 826 |
| ICM point, Prop. F.2 a priori gradient, Lemma 4.5 | 373.6 | 803 | 382.3 | 823 |
| ICM point, **exact** gradient, Lemma 4.5 | 11.4 | 511 | 12.2 | 529 |
| one marginal Newton step from ICM, Lemma 4.5 | 9.165 | 493 | 9.271 | 506 |
| start on the mode–mean segment (Corollary 4.1) | 9.164 | 493 | 9.270 | 506 |
| actual $`\sqrt{E\Vert \tilde\gamma-\hat\gamma\Vert ^2_{P_0}}`$ (not a bound) | 1.39 | — | 1.39 | — |

The exact gradient at the ICM point has $`\|g\|_{P_0^{-1}}=0.047`$ (and $`0.060`$ for $`H_i\equiv1`$), against the a priori bound $`4.45`$. The gap between the actual starting distance $`1.39`$ and the best available constant $`9.16`$ comes from the global curvature floor in Theorem 3.1, not from the start.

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

