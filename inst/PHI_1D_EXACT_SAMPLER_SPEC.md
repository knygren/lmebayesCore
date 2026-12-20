# Exact iid sampling of the data precision in the Gaussian hierarchical model

**Scope:** one-dimensional case — a single data precision $\phi = 1/\sigma^2$, known
variance components (all-`dNormal` population priors).
**Status:** design spec for implementation. A Python prototype
(`phi1d_prototype.py`, sent alongside) implements every step below on dense matrices
and was used for the checks in §10.
**Out of scope:** per-group precisions $\phi_j$ and estimated $\tau^2_k$ (multi-dimensional; these need the
two-block Gibbs / coupling route instead).

---

## 0. Summary

Integrate the coefficients out analytically. The marginal posterior of $\psi = \log\phi$ is
an explicit one-dimensional density. Every evaluation of it costs one factorization of
$Q(\phi) = \phi X'\Omega X + P$, the same block (Schur) system the exact-iid Gaussian engine
already builds. Draw $\psi$ by accept–reject from a piecewise-exponential envelope, then
draw $\theta \mid \phi$ exactly, reusing the factorization from the acceptance step. The draws are
iid, with no Gibbs sweeps and no convergence certificate.

The log target splits as $\ell(\psi) = C(\psi) + B(\psi)$:

- $C$ is **concave**. It is handled with tangent lines.
- $B$ is **monotone decreasing and bounded**, but not concave. It is handled by moving a
  cell-specific concave piece $-\tfrac12 s_k e^\psi$ from $B$ to $C$. What is left is still
  decreasing on the cell, so its value at the cell's left end is an exact upper bound.
  The loss per cell is second order in the cell width.

Validity depends only on exact values of $C, C', S_+, S_+'$ at the grid points. Grid
placement affects efficiency only.

---

## 1. Model and notation

Centred (Lindley–Smith) form, as in `rlmerb()`:

$$y_j \mid \beta_j,\phi \sim N\!\big(D_j\beta_j + o_j,\ \phi^{-1}\Omega_j^{-1}\big),\qquad
\beta_j \mid \gamma \sim N(W_j\gamma,\ \Psi),\qquad \gamma \sim N(\mu_\gamma, \Sigma_\gamma),$$

- $o_j$ is the offset and $\Omega_j = \mathrm{diag}(w_{ji})$ the prior weights.
- $\Psi = \mathrm{diag}(\tau^2_1,\dots,\tau^2_q)$ is known.
- $\theta = (\gamma,\beta_1,\dots,\beta_J)$ has dimension $d = p + Jq$.
- The prior on $\phi$ is $\mathrm{Gamma}(a,b)$ (shape $a$, **rate** $b>0$), optionally
  truncated to $[\phi_{lo},\phi_{hi}]$.
  - *Check against `dGamma(Inv_Dispersion = TRUE)` in glmbayesCore: shape/rate vs
    shape/scale, and whether the prior is on $\phi$ or on $\sigma^2$.*

Stacked notation:

- $X = [\,0 \mid \mathrm{blockdiag}(D_j)\,]$ ($N\times d$), $\Omega = \mathrm{blockdiag}(\Omega_j)$,
  $r_0 = y - o - X\mu_0$, where $\mu_0 = (\mu_\gamma, W_1\mu_\gamma, \dots)$ is the prior mean of $\theta$.
- $P$ is the prior precision of $\theta$, with the block-arrow structure of the hierarchy.
- $A = X'\Omega X = \mathrm{blockdiag}(0,\ G_1,\dots,G_J)$, where $G_j = D_j'\Omega_jD_j$.
- $Q(\phi) = \phi A + P$, the posterior precision of $\theta$ given $\phi$.
- $m(\phi) = Q(\phi)^{-1}\big(\phi X'\Omega(y-o) + P\mu_0\big)$, the posterior mean of $\theta$ given $\phi$.
- $N = \sum_j n_j$ and $r = \mathrm{rank}(\Omega^{1/2}X) = \sum_j \mathrm{rank}(D_j)$.

---

## 2. The target

Marginally, $y - o \mid \phi \sim N\big(X\mu_0,\ \phi^{-1}\Omega^{-1} + XP^{-1}X'\big)$. With the
Jacobian $d\phi = \phi\,d\psi$:

$$\boxed{\ \ell(\psi) = \Big(a + \tfrac N2\Big)\psi - b\,e^\psi - \tfrac12\log|Q(e^\psi)| - \tfrac12 S(e^\psi) + \text{const}\ }$$

$$S(\phi) = \min_\theta\Big[\phi\,\|y-o-X\theta\|^2_\Omega + \|\theta-\mu_0\|^2_P\Big]
 = \phi\,\|y-o-Xm(\phi)\|^2_\Omega + \|m(\phi)-\mu_0\|^2_P .$$

The constant includes $-\tfrac12\log|P| + \tfrac12\log|\Omega|$ and does not depend on $\psi$.

**Derivative.** By the envelope theorem, $S'(\phi) = \|y-o-Xm(\phi)\|^2_\Omega$, and
$\tfrac{d}{d\phi}\log|Q| = \mathrm{tr}(Q^{-1}A)$. So

$$\ell'(\psi) = a + \tfrac N2 - b\phi - \tfrac12\phi\Big[\ \mathrm{tr}\big(Q(\phi)^{-1}A\big) + \|y-o-Xm(\phi)\|^2_\Omega\ \Big],\qquad \phi = e^\psi .$$

The bracket is $E[\,\|y-o-X\theta\|^2_\Omega \mid \phi, y]$. So the mode solves
$\phi = (a+N/2)\big/\big(b + \tfrac12 E[R\mid\phi]\big)$, the same fixed point as the Gibbs mean map.

---

## 3. The split: concave part $C$ and monotone part $B$

### 3.1 Spectral form (for the proofs only; never computed)

Let $\kappa_i \ge 0$ be the eigenvalues of $K = \Omega^{1/2}XP^{-1}X'\Omega^{1/2}$ ($N\times N$),
and $c_i$ the coordinates of $\Omega^{1/2}r_0$ in its eigenbasis. Then

$$\log|Q(\phi)| - \log|P| = \sum_i \log(1+\kappa_i\phi),\qquad
S(\phi) = \sum_i c_i^2\,\frac{\phi}{1+\kappa_i\phi}.$$

There are $r$ nonzero $\kappa_i$. The column space of $K$ equals that of $\Omega^{1/2}X$.

### 3.2 Definitions

Let $R_0 = \sum_{\kappa_i = 0} c_i^2$. This is the **weighted within-group least-squares
residual sum of squares** of $y_j - o_j$ on $D_j$, summed over groups. It does not depend on
$\mu_0$, because $D_jW_j\mu_\gamma \in \mathrm{col}(D_j)$. Then

$$S_+(\phi) = S(\phi) - R_0\,\phi = \sum_{\kappa_i>0} c_i^2\frac{\phi}{1+\kappa_i\phi},$$

$$\boxed{\ C(\psi) = \Big(a+\tfrac N2\Big)\psi - \Big(b+\tfrac{R_0}{2}\Big)e^\psi - \tfrac12\log|Q(e^\psi)|,\qquad
B(\psi) = -\tfrac12 S_+(e^\psi)\ }$$

so that $\ell = C + B$ (up to a constant).

### 3.3 Properties used

1. **$C$ is concave in $\psi$.** Each $\log(1+\kappa e^\psi)$ is convex, since its second derivative is
   $\kappa e^\psi/(1+\kappa e^\psi)^2 > 0$. The other terms are linear or $-(\cdot)e^\psi$.
2. **$S_+$ is increasing and concave in $\phi$**, with $S_+(0) = 0$:
   - $S_+'(\phi) = \sum c_i^2/(1+\kappa_i\phi)^2 \ge 0$, decreasing in $\phi$;
   - hence $S_+(\phi) \ge \phi\,S_+'(\phi)$.
3. **$B$ is decreasing in $\psi$** and lies in $\big(-\tfrac12\sum_{\kappa_i>0}c_i^2/\kappa_i,\ 0\big]$.
   - Each term is $-\tfrac12(c_i^2/\kappa_i)\,\mathrm{logistic}(\psi + \log\kappa_i)$.
   - Each term is concave for $\kappa_i\phi<1$ and convex for $\kappa_i\phi>1$, so $B$ is not concave in general.
4. **Derivatives needed:**
   - $C'(\psi) = a + \tfrac N2 - (b + \tfrac{R_0}2)\phi - \tfrac12\phi\,\mathrm{tr}(Q^{-1}A)$;
   - $S_+'(\phi) = \|y-o-Xm(\phi)\|^2_\Omega - R_0$.

### 3.4 Characterization of the concave part

$C$ is a sum of four pieces:

- **Count:** $(a+N/2)\psi$.
- **Within-group residual:** $-(b+R_0/2)e^\psi$, from the data the groups cannot fit.
- **Volume:** $-\tfrac12\log|Q|$, the shrinking posterior volume of $\theta$. Its slope is
  $-\tfrac12\,\mathrm{edf}(\phi)$, where $\mathrm{edf}(\phi) = \phi\,\mathrm{tr}(Q^{-1}A) = \sum_i \kappa_i\phi/(1+\kappa_i\phi)$
  rises from 0 to $r$.

Its slope runs from $a + N/2$ as $\phi \to 0$ to $a + (N-r)/2 - (b+R_0/2)\phi$ as $\phi \to \infty$.

Two regimes matter for the grid:

- **$R_0 > 0$** (some group has more observations than its rank). $C$ has an
  interior mode close to the target mode, and $C$ alone is already well approximated by its tangents.
- **$R_0 = 0$** (every group can be fitted exactly, e.g. one or two observations per group
  with $q = 2$). Then $C' \to a + (N-r)/2 - b\phi$. With $N = r$ only the prior rate $b$ makes $C$ decrease,
  so $C$ keeps increasing until $\phi \approx a/b$, which can be far right of the target mode.
  The decrease of $\ell$ around its mode comes from $B$. A tangent of $C$ alone in
  the right tail can then be badly loose, and if $b = 0$ the target is improper.
  §4 handles this by moving the local slope of $B$ into the concave part, cell by cell.

---

## 4. The envelope

### 4.1 Cell bound (the key construction)

For a cell $[u,v]$, set $s = S_+'(e^v) \ge 0$ and define

$$\tilde C(\psi) = C(\psi) - \tfrac12 s\,e^\psi,\qquad \tilde B(\psi) = -\tfrac12\big(S_+(e^\psi) - s\,e^\psi\big),$$

so that $\ell = \tilde C + \tilde B$.

- $\tilde C$ is **concave on all of $\mathbb R$**, because $s \ge 0$.
- $\tilde B$ is **decreasing on $(-\infty, v]$**: $\tilde B'(\psi) = -\tfrac12\phi\big(S_+'(\phi) - s\big) \le 0$ for
  $\phi \le e^v$, since $S_+'$ is decreasing.

Hence on $[u,v]$

$$\ell(\psi) \le \min\{T_u(\psi),\,T_v(\psi)\} + \tilde B(u),\qquad T_t(\psi) = \tilde C(t) + \tilde C'(t)(\psi - t),$$

with $\tilde C'(t) = C'(t) - \tfrac12 s\,e^t$. The bound is exact at $\psi = u$.

**Loss bound per cell.** Write $\Delta_k$ for the most the envelope exceeds $\ell$ on cell $k$.
For a concave $f$, the hull of the two endpoint tangents exceeds the chord by at most
$(f'(u)-f'(v))(v-u)/4$ (AM–GM on the triangle height). So

$$\Delta_k \le \big(\tilde C'(u) - \tilde C'(v)\big)\frac{v-u}{4} + \big(\tilde B(u) - \tilde B(v)\big).$$

Both terms are $O\big((v-u)^2\big)$:

- the first is the curvature of $\tilde C$ times $(v-u)^2/4$;
- the second is $\int_u^v \tfrac12\phi\big(S_+'(\phi) - S_+'(e^v)\big)\,d\psi$, and its integrand vanishes at $v$.

### 4.2 Left tail $(-\infty, \psi_0]$

Use $s_L = S_+'(e^{\psi_0})$. On $(-\infty,\psi_0]$, $\tilde B \le 0$, because
$S_+(\phi) \ge \phi S_+'(\phi) \ge \phi s_L$ for $\phi \le e^{\psi_0}$. So

$$\ell(\psi) \le \tilde C(\psi_0) + \tilde C'(\psi_0)(\psi - \psi_0),\qquad \psi \le \psi_0 .$$

The slope is about $a + N/2 > 0$ for small $\phi$, so the tail is integrable.

At $\psi_0$ the bound exceeds $\ell$ by $g_L = \tfrac12\big(S_+(\phi_0) - \phi_0 S_+'(\phi_0)\big)$.
This gap is $\sum c_i^2\kappa_i\phi_0^2/(1+\kappa_i\phi_0)^2$, which is $O(\phi_0^2)$. The fix is to extend the grid left until the
tail is negligible (§5.3), not to change the bound.

### 4.3 Right tail $[\psi_K, \infty)$

Use $s = 0$, since $B$ is decreasing on all of $\mathbb R$:

$$\ell(\psi) \le C(\psi_K) + C'(\psi_K)(\psi - \psi_K) + B(\psi_K),\qquad \psi \ge \psi_K .$$

This requires $C'(\psi_K) < 0$. It is exact at $\psi_K$, so the tail mass is at most
$e^{\ell(\psi_K)}/|C'(\psi_K)|$.

### 4.4 Truncation (optional)

Truncation to $[\phi_{lo},\phi_{hi}]$ only clips the first and last segments. The construction
does not need it when $b > 0$. If $b = 0$ and $R_0 = 0$ with $N \le r$, the posterior is improper:
stop with an error, or require $\phi_{hi}$.

---

## 5. Grid placement

### 5.1 Anchor

Find the target mode $\hat\psi$ by safeguarded Newton on $\ell'$, bracketed by bisection,
using $\ell''$ by central finite difference of $\ell'$. Set $\hat\sigma = (-\ell''(\hat\psi))^{-1/2}$.
Neither quantity affects validity, so finite differences are fine here (but not in §4).

Start values:

- $\phi = 1/\hat\sigma^2_{\text{REML}}$ from `Prior_Setup_GLMM`, if available;
- otherwise iterate the fixed point of §2 two or three times.

$\ell$ is not guaranteed unimodal. The construction stays valid regardless, and §5.3 refines any
cell that carries mass. Optionally run a coarse scan of $\ell'$ over $\hat\psi \pm 20\hat\sigma$ and log
a warning if it changes sign more than once.

### 5.2 Concave part: tangent positions

For a near-Gaussian concave log density, in standardized units $z = (\psi-\hat\psi)/\hat\sigma$
(computed numerically for $-z^2/2$):

| tangent set | acceptance (concave part alone) |
|---|---|
| $\{0, \pm\sqrt2\}$ (optimal 3-point) | 0.886 |
| $\{0, \pm0.82, \pm1.88\}$ (optimal 5-point) | 0.956 |
| $\{0, \pm0.59, \pm1.25, \pm2.17\}$ (optimal 7-point) | 0.976 |
| $\{0, \pm0.46, \pm0.95, \pm1.54, \pm2.38\}$ (optimal 9-point) | 0.985 |
| equal spacing $h = 1$ | 0.959 |
| equal spacing $h = 0.5$ | 0.990 |
| equal spacing $h = 0.25$ | 0.997 |

In 1-D the grid points are also the cell boundaries for $B$. So use **equal spacing in
$\hat\sigma$ units** as the initial grid: $\psi_k = \hat\psi + k\,h_0\hat\sigma$. The initial step is
$h_0 = 1$, and the refinement in §5.3 sets the final spacing where it matters. For pure Gaussian
curvature the per-cell loss is $h^2/8$, so $h \approx 0.5$ around the mode gives
$\Delta \approx 0.03$ before any contribution from $B$.

### 5.3 Non-concave part: extension and refinement

Use the per-cell loss bound of §4.1, weighted by the mass each cell carries.

1. **Right extension.** Step right from $\hat\psi$ with step $h_0\hat\sigma$, doubling the step once
   $\ell \le \ell(\hat\psi) - 25$. Stop at the first $\psi_K$ with
   $C'(\psi_K) < 0$ and $\ell(\psi_K) - \log|C'(\psi_K)| \le \ell(\hat\psi) - 25$. Error out if
   $\psi_K > \hat\psi + 60$ (improper or degenerate).
2. **Left extension.** Same stepping leftwards. Stop at the first $\psi_0$ with
   $\ell(\psi_0) + g_L(\psi_0) \le \ell(\hat\psi) - 25$.
3. **Refinement.** Repeat until no cell qualifies: bisect every cell with
   $\Delta_k > \varepsilon$ and $\max(\ell(u),\ell(v)) + \Delta_k > \ell(\hat\psi) - 20$.
   Default $\varepsilon = 0.05$.

**Guarantee.** Acceptance $\ge e^{-\varepsilon}$, up to the tails (about $e^{-20}$ relative mass).
The bound $\Delta_k$ is computed from endpoint values only, so the guarantee is
checkable at build time. Report $\max_k\Delta_k$ over the cells that carry mass.

---

## 6. Sampling

The envelope is a list of segments $(u_m, v_m, \beta_m, \alpha_m)$ with
$U(\psi) = \alpha_m + \beta_m\psi$ on $[u_m, v_m]$. Each cell gives two segments, split at the
intersection $x^\ast = \big[(\tilde C(v) - \tilde C'(v)v) - (\tilde C(u) - \tilde C'(u)u)\big]/(\tilde C'(u) - \tilde C'(v))$,
clamped to $[u,v]$. The tails give one segment each.

**Segment masses** (on the log scale, relative to $\ell(\hat\psi)$):

- finite segment: $Z_m = e^{\alpha_m + \beta_m u_m}\cdot\mathrm{expm1}(\beta_m w)/\beta_m$, with $w = v_m - u_m$.
  Use $w$ itself in place of $\mathrm{expm1}(\beta_m w)/\beta_m$ when $|\beta_m w| < 10^{-12}$.
  **Do not use $(e^{\alpha+\beta v} - e^{\alpha+\beta u})/\beta$:** it cancels catastrophically when
  $\beta \approx 0$, and the prototype hit this.
- left tail: $e^{\alpha+\beta v}/\beta$;
- right tail: $-e^{\alpha+\beta u}/\beta$.

**One draw:**

1. Pick segment $m$ with probability $Z_m/\sum Z$.
2. Draw $\psi$ within the segment by inverse CDF, with $U \sim \mathrm{Unif}(0,1)$:
   - finite segment: $\psi = u + \mathrm{log1p}\big(U\,\mathrm{expm1}(\beta w)\big)/\beta$;
   - left tail: $\psi = v + \log U/\beta$;
   - right tail: $\psi = u + \log U/\beta$.
3. Factor $Q(e^\psi)$, evaluate $\ell(\psi)$, and accept if $\log U' \le \ell(\psi) - U(\psi)$.
4. If accepted, draw $\theta \mid \phi \sim N(m(\phi), Q(\phi)^{-1})$ with the same factorization:
   the existing per-draw backsolves of `rLMMNormal_joint_iid`.

Build the envelope once per fit. Draws can be parallelized freely.

---

## 7. Per-$\phi$ computations with the existing block system

Everything runs through `.lmerb_posterior_normal_system(design, measurement_prior_list)` with
dispersion $1/\phi$ (and prior weights). That function already builds:

- the per-group precisions $A_j(\phi) = \phi G_j + \Psi^{-1}$ (`post_P_j`);
- the Schur complement for $\gamma$:
  $M(\phi) = \Sigma_\gamma^{-1} + \sum_j W_j'\Psi^{-1}W_j - \sum_j W_j'\Psi^{-1}A_j^{-1}\Psi^{-1}W_j$.

Use them as follows. Write $\bar\beta_j$ and $\bar\gamma$ for the components of $m(\phi)$.

| quantity | formula |
|---|---|
| $\log|Q(\phi)|$ | $\sum_j \log|A_j| + \log|M|$ (from the Cholesky diagonals) |
| $m(\phi)$ | existing posterior-mean solve |
| $\mathrm{rss}(\phi) = \|y-o-Xm\|^2_\Omega$ | $\sum_j \|y_j - o_j - D_j\bar\beta_j\|^2_{\Omega_j}$ |
| $S(\phi)$ | $\phi\,\mathrm{rss} + \|\bar\gamma-\mu_\gamma\|^2_{\Sigma_\gamma^{-1}} + \sum_j \|\bar\beta_j - W_j\bar\gamma\|^2_{\Psi^{-1}}$ |
| $\mathrm{tr}(Q^{-1}A)$ | $\sum_j\big[\mathrm{tr}(A_j^{-1}G_j) + \mathrm{tr}(M^{-1}E_j'G_jE_j)\big]$, with $E_j = A_j^{-1}\Psi^{-1}W_j$ |
| $S_+(\phi)$, $S_+'(\phi)$ | $S - R_0\phi$ and $\mathrm{rss} - R_0$ |

**$R_0$.** Compute it once: per group, the weighted residual of $y_j - o_j$ on $D_j$ by
pivoted QR, so it works for rank-deficient $D_j$ and $n_j < q$. Treat values below
$10^{-10}\cdot\|\Omega^{1/2}(y-o)\|^2$ as 0.

**$\mathrm{tr}(Q^{-1}A)$.** It enters tangent slopes, so it **must be exact**. Never use a finite
difference. The formula follows from the block-inverse identity
$[Q^{-1}]_{\beta_j\beta_j} = A_j^{-1} + E_jM^{-1}E_j'$. Check it in unit tests against
`sum(diag(solve(Q, A)))` on a small dense model.

**Sign and convention mapping.** Map the stacked notation to the code's `W[[k]]` per-component
layout and its $\tau^2_k$ divisions, as in `.two_block_icm_residual`.

**Cost per evaluation:** $O(Jq^3 + p^3 + Jqp^2)$, the same as one exact-iid draw.

**Build cost:** $O(100)$–$O(300)$ evaluations in the prototype (§10), most of them in the
mode search (bisection; Newton reduces this) and the refinement.

---

## 8. Numerical notes

- Work with $\psi$ throughout, and with $\ell - \ell(\hat\psi)$ when exponentiating.
- Use `log1p` and `expm1` in the segment formulas.
- Symmetrize $A_j$ and $M$ before factoring (the existing `.lmerb_posterior_system_cholesky` already checks this).
- Guard the tangent intersection when $\tilde C'(u) \approx \tilde C'(v)$ (cell nearly linear): use $x^\ast = v$.
- Cache $G_j$, $D_j'\Omega_j(y_j - o_j)$ and $\|y_j - o_j\|^2_{\Omega_j}$ once.

---

## 9. Tests

1. **Envelope validity.** $U(\psi) \ge \ell(\psi)$ on a dense grid spanning
   $[\psi_0 - 3, \psi_K + 3]$, to $10^{-10}$ relative.
2. **Distribution.** KS test of $\psi$ draws against the CDF from quadrature of $e^{\ell}$.
3. **Acceptance.** The empirical rate is $\ge e^{-\varepsilon}$ within Monte Carlo error.
4. **Formulas.** $\log|Q|$, $S$, $\mathrm{tr}(Q^{-1}A)$ and $\ell'$ against dense-matrix
   versions; $\ell'$ against finite differences of $\ell$.
5. **Regimes:**
   - $R_0 > 0$ (several observations per group);
   - $R_0 = 0$ (one observation per group, or $n_j \le q$);
   - small and large $b$;
   - truncation active;
   - $b = 0$ with $R_0 = 0$, which must error.
6. **Consistency.** As the Gamma prior concentrates (large $a, b$ with $a/b = \phi_0$), the
   $\theta$ summaries approach the fixed-$\sigma^2$ exact-iid route at $\sigma^2 = 1/\phi_0$.
7. **Against lme4.** With a vague prior, the posterior mode of $\sigma^2$ is near REML.

---

## 10. Prototype checks

**Data** (simulated, seed 7). Centred random intercept and slope ($q = 2$, $p = 2$):

- $x \sim N(0,1)$;
- $\gamma = (1, 0.5)$, $\beta_j \sim N(\gamma, I)$ (so $\tau^2 = 1$ for both), $\sigma^2 = 1$;
- prior $\gamma \sim N(0, 100 I)$, unit weights;
- $\phi \sim \mathrm{Gamma}(0.01, 0.01)$, no truncation;
- initial step $h_0 = 1$, refinement threshold $\varepsilon = 0.05$.

**Measurements.**

- Acceptance $= \int e^{\ell}\big/\int e^{U}$. The envelope integral is computed analytically; the target
  integral uses the trapezoid rule over $\hat\psi \pm 14\hat\sigma$ (301 points).
- "Max $\ell - U$" is over that window. A separate check over $[\psi_0-3, \psi_K+3]$ for three of the models (50 × 2, 100 × 1,
  20 × 10) gave a maximum $\ell - U$ of at most $-1.9\times10^{-6}$.
- The block formulas of §7 for $\log|Q|$ and $\mathrm{tr}(Q^{-1}A)$ agree with dense
  `slogdet(Q)` and `trace(solve(Q, A))` to $10^{-15}$ relative (6 groups × 3 observations,
  $\phi = 1.7$).

| groups × obs per group | $N$ | $d$ | $R_0$ | cells | evaluations | max $\Delta_k$ | max $\ell - U$ | acceptance |
|---|---|---|---|---|---|---|---|---|
| 20 × 10 | 200 | 42 | 137.5 | 51 | 114 | 0.050 | $3\times10^{-14}$ | 0.996 |
| 20 × 3 | 60 | 42 | 20.9 | 61 | 124 | 0.048 | 0 | 0.990 |
| 50 × 2 | 100 | 102 | 0 | 97 | 160 | 0.049 | 0 | 0.994 |
| 100 × 1 | 100 | 202 | 0 | 119 | 182 | 0.050 | $4\times10^{-13}$ | 0.981 |

**Other runs** (each model is a fresh draw from seed 7):

- 200 × 2 ($N = 400$, $d = 402$, $R_0 = 0$), earlier version of the grid rules: $\varepsilon = 0.02$
  gave 144 cells and acceptance 0.995; $\varepsilon = 0.1$ gave 72 cells and 0.981.
- Sampling check with $\varepsilon = 0.1$, 4000 draws each, $\psi$ draws against the quadrature CDF:
  - 20 × 3: realized acceptance 0.987, KS $p = 0.89$;
  - 50 × 2: realized acceptance 0.984, KS $p = 0.59$.

**Issues the prototype exposed, all fixed above:**

1. Cancellation in the segment mass when the slope is near 0 (§6).
2. With $R_0 = 0$, $C'(\psi_K) > 0$ at the first candidate right end, so the right-tail
   segment was not integrable. The right-extension rule in §5.3 requires $C' < 0$.
3. The left-tail gap $g_L$ is large when the grid stops too early (35.7 in one run). The
   left-extension rule includes $g_L$.

---

## 11. Pseudocode

```
build_envelope(sys, a, b, eps = 0.05, h0 = 1, drop = 25):
  R0   <- within_group_rss(sys)                          # once
  eval <- function(psi): phi <- exp(psi); f <- factor(sys, 1/phi)
          list(C, Cp, Splus, Splus_p, ell, ellp)          # sections 2, 3, 7
  psihat, sdhat <- mode_and_scale(eval)                    # section 5.1
  pts <- {psihat}
  extend_right(pts, eval, h0*sdhat, drop)                  # section 5.3(1)
  extend_left (pts, eval, h0*sdhat, drop)                  # section 5.3(2), with g_L
  repeat:                                                  # section 5.3(3)
    bad <- cells with Delta_k > eps and carrying mass
    if none: break
    add midpoints of bad cells
  segs <- left_tail_segment(pts[1])                        # section 4.2
          + two segments per cell (s = Splus_p at right end) # section 4.1
          + right_tail_segment(pts[K])                     # section 4.3
  masses <- segment_masses(segs)                           # section 6
  return(list(segs, masses, max_Delta, psihat, sdhat, R0))

draw(env, n):
  repeat until n accepted:
    m <- sample segment by mass; psi <- inverse_cdf(segment m)
    f <- factor(sys, exp(-psi)); if log(U) <= ell(psi) - U(psi): accept
    theta <- exact_draw(f)                                 # reuse factorization
```

---

## 12. Possible extensions (not part of this spec)

- **Non-hierarchical `rIndepNormalGamma_reg`.** The same 1-D construction works with
  $\theta = \beta$ and $P = \Sigma_0^{-1}$, and avoids the $3^p$ tangent grid for wide regressions.
- **Per-group $\phi_j$ / estimated $\tau^2_k$.** Multi-dimensional; use the two-block Gibbs
  sampler with the coupling contraction matrix $\bar K$ (separate note).
