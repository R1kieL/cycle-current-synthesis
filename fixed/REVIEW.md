# Adversarial checks for the observation-time manuscript

This is an internal audit of [How long must a winding current be observed?](output/pdf/sampling.pdf), including its [source](paper/sampling.tex). OpenAI Codex contributed to both the manuscript and the audit. Independence here concerns the mathematical reductions and implementations. There was no independent human referee or proof assistant.

**Outcome.** All five theorem statements survive the checks below. The calibration theorem depends on a finite exclusion. Two calculations with different coordinates and interval arithmetic agree. The analytic arguments, including the use of the spectral representation from the companion papers, remain open to outside scrutiny.

## Two replays without project imports

From `fixed/` with Python 3.12 run

~~~sh
python -I -S -B sampling_replay.py
python -I -S -B stationary_replay.py
~~~

The first reads only the three CSVs named below. The second generates its own subdivision from scratch. Both work with the standard library alone. With the [pinned dependencies](requirements.txt), `python -B verify.py --all` also runs the original checks, compares the two sets of constructions at four return bounds, and verifies symbolic identities with SymPy. Every finite comparison uses integers, fractions or outward enclosures. Floats in the replay output only abbreviate numbers.

### Changes made during review

| Risk | Resolution in this version |
| --- | --- |
| The lower bound in Theorem 2 changes one local rule. Its contribution to the graph was ambiguous in the draft. | The last site's moment is $y+z+O(T^{-1})$. Each site has mass $1/k$, so the graph has $y+z/k+O(T^{-1})$. The derivative is bounded away from zero for fixed $k$. The interval in the proof is centered using $E=k(\mu_p-y)$. |
| The integer eighth root in the test implementation could round down one unit relative to the printed cutoff. | The code now takes the ceiling before adding one. It checks both sides of exact powers as well as equality. At $T=10^{17}$ the cutoff is 7108. The sufficient block length and duration in that example are unchanged. |
| A short window or a one-use edge iterator could change what was computed. | The estimator uses the midpoint for $H<8$ even with very rapid crossings. The repeated graph passes in the entropy and lifted-chain checks first store the edges. The regression tests exercise both cases. |
| Pairs attaining a rate lower bound might be mistaken for exact optimizers. | The text calls them witnesses, distinguishes rates on the common states from rates on the new branch, and separates equal-prior pair bounds from uniform guarantees. |

## 1. Work directly from rates

[The first replay](sampling_replay.py) starts with [four networks](data/observation-pairs.csv), [the capped example](data/capped-seven.csv) and [its refinement](data/shorter-return.csv). Changing the positive marking in A7 to zero must cause rejection. So must adding $10^{-100}$ to the entry rate of its last leaf.

* Compute the initial probabilities from principal cofactors of the negative generator, then check stationarity by summing currents at each state. Check the positive rates, reverse channels, orientation, unit current, affinity, peak escape and mean returns separately.
* Expand the full tilted determinant by subsets of occupied columns. With $z$ the spectral variable and $y$ the exponential of the counting field, write it as $P_+(z)y+P_0(z)+P_-(z)/y$. Solve once at $y=e^\theta$ for the current eigenvalue, then solve $P_++P_0 f+P_- f^2=0$ through $f(0)=1$ for the Laplace transform of a forward passage. The ordinary cumulants and raw passage moments are tested separately. [The lifted-chain check](passage.py) also derives the passage moments by killing a process at either of two winding levels.
* The CSV specifies $T=10^{12}$. To change $T$, compute the first three unnormalized local moments $m,v,h$ at the split site using **actual stationary probabilities**. The low and high times satisfy $h=(a+b)v-abm$. First set $b=T$ in A7 and solve for $a$. Then reuse $a$ in B7 and solve for $b$. Recover the masses by linear equations and preserve the root's outgoing ring fluxes.
* For the calibrated pair, reconstruct the two equal sites of the six-state graph by interpolation in the second and third current cumulants. Then interpolate the added probability at fixed local first moment to obtain $C_4=300$. Evaluate the complete determinant again after fitting. The main verifier demands exact channel-by-channel agreement with the transfer construction at $T=10^8,10^{10},10^{12},10^{17}$.

## 2. Bound the information in the entire visited path

The two paths start at stationarity. An observer may see states and jump labels as they occur, with no advance list of unvisited states. A missing state is padded by zero mass. For the directed relative entropy bound the first path law must be supported by the second. This direction matters when comparing A6 with A7.

The finite comparisons also use the geometric mean of path densities, as in [Kazakos (1978)](https://doi.org/10.1109/TIT.1978.1055967). For the part of the integral ending in state $i$, Cauchy–Schwarz gives the bound $\sqrt{p_iq_i}$ at **every** time by stationarity. Loss of this integral per unit time comes from the difference between the arithmetic and geometric means of the outgoing rates. Summing over marked channels gives equation (14) of the paper. Bound each radical from below by $\lfloor 2^{400}\sqrt{x}\rfloor/2^{400}$, and from above by adding one grid unit. Use

$$
(\sqrt{x}-\sqrt{y})^2=\frac{(x-y)^2}{x+y+2\sqrt{xy}}
$$

for nonnegative $x,y$ with $x+y>0$. This keeps the direction of rounding explicit even when the two rates almost agree.

| Pair | $T$ | Duration $H$ | Strict upper bound on total variation | Upper bound on equal-prior success |
| --- | ---: | ---: | ---: | ---: |
| A6, A7 | $10^{12}$ | $10^{10}$ | 0.00270 | 50.135% |
| A7, B7 | $10^{12}$ | $10^{22}$ | 0.001234 | 50.062% |
| A7, B7 | $10^{17}$ | $10^{43}$ | 0.00390 | 50.195% |
| Shifted six and seven, half-width $29/T$ | $10^{17}$ | $10^{43}$ | $10^{-8}$ | 50.0000005% |

The upper bounds on success use $(1+\mathrm{TV})/2$ and round outwards. They apply to those pairs, hence also limit a uniform guarantee. The complementary positive result uses the exact third cumulant and the actual six-state null. Expanding the exponential of the passage cumulant series independently of the moment recurrence gives the same cutoff, block length and sufficient duration. At $T=10^{17}$ thirteen blocks fit in less than $2.37\times10^{42}$ time units. A union bound for missed blocks and noncompletion gives error at most $1/32$. No test conditions on early completion or treats a censored passage as a short wait.

## 3. Try to break the calibration argument

Theorem 3 needs the maximum fourth ratio of the actual six-state null to move by at most a constant times the change in the third cumulant. A stationary point at the target on the fully saturated surface could invalidate the local correction argument. [The original check](regularity.py) uses a quadratic expansion with a bounded remainder. [The second check](stationary_replay.py) works with the exact dual, changes the eliminated mass coordinate, and subdivides both flux coordinates simultaneously.

Use Appendix A's notation, in particular the edge **opposite** each site for $q_i$. Write $h=1/11000$, $z_i=\lambda+Y_i$, $P_i=p_i-hc_i$. At an interior stationary point on the saturated surface,

$$
x(z)=\frac{z-3h+\sqrt{(z+h)(z+9h)}}4,\qquad
\mathcal H(z)=\frac{x^3}{x+2h},\qquad
v(z)=\mathcal H'(z)=\frac{x^2}{x+h}.
$$

The multiplier constraint is $\sum_i m_i=N$, with $m_i=P_i v(z_i)$ and $N=7/8+\sum_i C_i p_jp_l$ over cyclic triples. Work directly with

$$
\mathcal L=\lambda N+a p_0p_1p_2-\sum_iP_i\mathcal H(z_i).
$$

Stationarity requires $\mathcal L=3/4$ at the target, $\partial_\lambda\mathcal L=0$ and equality of the three derivatives within each group of $p$ and $\log q$ coordinates. Only differences of derivatives within a group are used. These preserve $\sum p_i=1$ and $\prod q_i=Q$.

**Multiplier.** The difference $d_i=z_i-2v(z_i)=h x_i(x_i+3h)/[(x_i+h)(x_i+2h)]$ lies between zero and $h$. Put $b_i=p_i d_i/2+hc_i v(z_i)$, so that $m_i=p_i z_i/2-b_i$. The constraint gives $\lambda=7/4+2\sum b_i$. Since $Y_i\le1/2$ and $\sum c_i<14$, we have $\lambda\le7/4+h+14h(\lambda+1/2)$, which gives $1.75\le\lambda<1.76$.

**Mass constraints.** Let $C_{ij}=C_l$ for three distinct indices and $C_{ii}=0$. Integration of $0\le z-2v(z)\le h$ gives a number $d_{ij}\in[0,h]$ with

$$
\mathcal H(z_i)-\mathcal H(z_j)=(Y_i-Y_j)\left(\frac{z_i+z_j}4-\frac{d_{ij}}2\right).
$$

Substitute in the difference of two derivatives, using $(\sum_i C_i)^2-2\sum_i C_i^2=4a-a^2$. The result is

$$
\begin{aligned}
4(\partial_{p_i}-\partial_{p_j})\mathcal L
  ={}&(C_l^2-a^2p_l)(p_i-p_j)+(C_i^2-C_j^2)p_l\\
     &+2d_{ij}(Y_i-Y_j)+4\sum_s(C_{is}-C_{js})b_s .
\end{aligned}
$$

Set $j=1$ and $i=0,2$ in turn. Replace $p_1$ by $1-p_0-p_2$. Enclose the coefficients on the current intervals and solve the pair of linear equations by the two-by-two inverse. Skip the narrowing whenever a denominator lacks a positive lower bound. Intersect with the old intervals and repeat at most five times.

**Flux constraints.** For fixed product $Q$, the log-flux derivatives are differences of the following three expressions,

$$
\frac{Q/q_i-q_i}{1-Q}
 \left(\lambda p_jp_l-p_jm_l-p_lm_j\right)
 -a p_0p_1p_2\frac{q_i}{1-q_i}
 +\frac{h q_i}{(1-q_i)^2}\left(\mathcal H(z_j)+\mathcal H(z_l)\right).
$$

The optional symbolic check differentiates on the normalized surface and tests both independent directions, all six ordered mass differences and the single-site identities.

**Coverage and control.** Order the flux ratios and cover $(q_0,q_2)$ by $[0.14,0.49]\times[0.47,0.85]$, wider than the bounds in Appendix A. Round outwards to integer multiples of $2^{-60}$. Recover $q_1$ by the product constraint. For the tighter value test, integrate the projected gradients along a segment in $(\log q,p,\lambda)$. Widen the dependent intervals to contain both the center and any possible candidate. In particular the center need not itself be ordered. An unresolved box at the depth limit is a failure.

| Reason for exclusion | Terminal rectangles |
| --- | ---: |
| Ordering | 728 |
| Sum of flux terms | 89 |
| Empty constraint intersection | 169 |
| Incompatible log-flux derivatives | 46,173 |
| Integrated value bound | 899 |
| Total at maximum depth 11 or less | 48,058 |

As a control, change the target to the stationary value at equal flux ratios and equal site masses. Permutation symmetry forces all projected gradients there to vanish. The code constructs the value from the physical constraints, brackets the cube root by integer arithmetic, and requires the box containing this point to survive. This tests the direction of exclusion. The original subdivision uses 1,220 rectangles with maximum binary depth 18.

## 4. Long passages, rare excursions and the endpoint at infinity

For Theorems 4 and 5 the exit ceiling decreases with fixed cumulants and there is no fixed upper bound on return times. The forward passage and an individual tree excursion are different random objects. Their asymptotic tail identity comes from the common linear term of their transforms. All higher products use lower derivatives, which stay bounded and change by $O(1/Z)$ at $s/Z$ for fixed $s>0$. Retaining the atom at infinity in the tilted measure is essential.

The independent endpoint test uses a two-site ring with distinguishable parallel channels, order two, $Q=1/9$, $F=3$ and $R=4+4/Z$. For a law of pairs $(u,p)$ use local times $Z/u$ and masses $pu/Z$ at both sites. Take a single $u=1-2/Z$, a single $u=1/Z$, or equal weights on $1/Z$ and $1$. These put zero, all or half of the excess at infinity in the limit. The replay differentiates the smaller root of the full determinant quadratic twice at $s/Z$ for $s=1/4,1,4$ and $Z=10^4,10^6,10^8$. It checks the resulting enclosures against the three limits and tests the rescaled fourth moment for shortest returns. The [order-four examples](rare.py) exercise different bounded spectra with the same lower observations.

These finite checks can expose inconsistent formulas. The limiting claims rely on the analytic arguments in Section 6, including tightness, the compactified moment measure and the control of the initial waiting time. Detector loss, biased sampling of the first wait, nonstationary path comparisons and inference of an unknown return bound from the same trajectory lie outside the guarantees.
