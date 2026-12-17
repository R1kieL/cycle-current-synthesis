# Counting hidden states from a winding current

*Minimum total size on a cycle with trees*

[Working paper, 44 pages](output/pdf/minimum.pdf) · [LaTeX](paper/minimum.tex) · [Decision procedure](counts.py) · [Verification](verify.py) · [Background paper, v0.1](https://github.com/R1kieL/cycle-current-synthesis/releases/tag/v0.1)

[Release v0.2](https://github.com/R1kieL/cycle-current-synthesis/releases/tag/v0.2) extends the cycle-with-trees project to the minimum total number of states. The paper is unsigned and AI-assisted. The analytic proofs still need independent mathematical review.

## Question and model

How few states can reproduce four observed current cumulants? The network is a finite, time-homogeneous continuous-time Markov chain. One ring has $n\ge 2$ sites, with any finite trees attached. Every edge has positive finite rates in both directions. Two sites use two distinguishable channels. The observed variable counts signed crossings of a ring edge, with one net unit per forward turn. The affinity is positive and free.

Here $C_j$ denotes the long-time cumulant per unit time. The mean fixes the time unit. The inputs are $F=C_2/C_1$, $S=C_3/C_1$ and $K=C_4/C_2$. These are exact population ratios. Sampling noise, missed events, multiple driven cycles and bounded kinetic rates require other analyses.

| Input $(F,S,K)$ | Shortest ring | Fewest states in total | Optimal ring lengths |
| --- | ---: | ---: | --- |
| $(2,0,2/25)$ | 2 | 3 | 2 |
| $(1/2,1/4,53/200)$ | 3 | 5 | 3 |
| $(1/2,1/4,17/50)$ | 3 | 5 | 3 |
| $(1/2,1/4,1)$ | 3 | 6 | 3 is sufficient |
| $(1/3,0,-1/10)$ | 7 | 9 | 7 |
| $(1/4,1/100,-3/20)$ | 42 | 58 | 46 |
| $(1/4,0,-9/50)$ | 103 | 131 | 110, 111, 112 |
| $(1/4,0,-299999997/1600000000)$ | 400,000,003 | 400,711,522 | 400,236,699 through 400,237,465 inclusive |

At the shortest length of 42 the input with $S=1/100$ needs 71 states. Lengthening the ring to 46 reduces the minimum number of extra states from 29 to 12. At the last input, the full set of 767 optimal lengths follows from two exterior supporting lines and one interval check between the proposed endpoints.

## How the result is organized

- **Pages 1–8** give the model, the attachment-site criterion and the construction at arbitrary order. For $g\ge1$ designated sites the program can ask whether at most $g$ of the ring sites need branches. The criterion subtracts the plain-site logarithms before forming two Hankel matrices.
- **Pages 8–16** reduce the four-cumulant minimum to three consecutive totals. Put $\Gamma=\min(n+g)$ over feasible pairs. The minimum is among $\Gamma-1,\Gamma,\Gamma+1$. [Univariate profiles](profiles.py) of degree at most six decide the first stage. The terminal tests keep finite reverse rates and can involve many variables. [Profile proof](paper/profiles.tex)
- **Pages 17–19** give the sharp maximum of the minimum total at fixed shortest length $n$. It is $n$ at order two, $(m+1)n$ at order $2m+1$ and $(m+1)n+1$ at order $2m+2$ for $m\ge1$. [Rational certificates](orders.py)
- **Pages 20–26** give the two-cubic method and the exact rounding rule near the unrestricted fourth-order floor. [Global lower bounds](dual.py) · [All optimal periods](periods.py)
- **Pages 26–36** derive return-time bounds and the transition from two to three off-ring states for $F=1/m,S=F^2,K\ge F^2$. The case $m=1$ uses two distinguishable channels. For $m\ge3$ a single Hermitian level rules out the lower cost at equality. [Proof](paper/transition.tex) · [Endpoint computation](threshold.py) · [Rational comparisons](endpoint_check.py) · [Return-time bounds](leafbound.py)
- **Pages 37–42** resolve the $m=2$ exception using both extreme Hermitian levels. Finite reverse rates allow a larger $K$ than forward motion alone. [Proof](paper/short.tex) · [Network](short_ring.py) · [Algebraic checks](short_check.py)
- **Pages 43–44** give checks, scope, open problems and references.

## The cost of one more hidden state

For every positive integer $m$ set $F=1/m$, $S=F^2$ and take $K\ge F^2$. The shortest ring has $m+1$ sites. At least two sites need branches. The minimum total is **$m+3$ below the threshold and $m+4$ from equality onward**.

| Index | Threshold in $K$ |
| --- | --- |
| $m=1$ | $1+3\sqrt2/8$ |
| $m=2$ | Unique root of the sextic in Theorem 8 in $(1/4,7/20)$, approximately $0.342502250848984$ |
| $m\ge3$ | $F^2+6D_m F^3$ using the isolated solution on page 30. The coefficient $6D_m$ increases strictly with diminishing increments (page 36) and tends to $1.97028799516\ldots$ |

At $m=2$ the purely forward five-state limit is $0.3383117545\ldots$. The paper gives an exact five-state realization of $K=0.34$ with positive bidirectional rates all between $0.2$ and $600$. The stationary flux ratios on the ring are $1/10,1/14,1/14$. An algebraic parameter in $(0.31075,0.31076)$ determines the rates. The verification reduces the full marked determinant modulo the parameter polynomial. This checks all coefficients through order four without rounding the parameter.

## Reproduce

Use Python 3.12 in this directory. Keep the five modules `cycle.py`, `realize.py`, `generator.py`, `budget.py` and `graphics.py` one level up. They are unchanged from the [v0.1 commit](https://github.com/R1kieL/cycle-current-synthesis/commit/6242ed5caeb739f730bec089eb23b79e437dc179).

~~~shell
python -m pip install -r requirements.txt
python -m pip check
python -B verify.py
python -B counts.py --periods 1/4 1/100 -3/20
python -B counts.py --periods 1/4 0 -299999997/1600000000
python -B counts.py 1/2 1/4 53/200
python -B counts.py 1/2 1/4 1
python -B counts.py 1/4 0 -3/16
python -B threshold.py
python -B short_ring.py
~~~

Use integers, fractions or exact decimal strings. The last `counts.py` example is an excluded equality. An exact answer or a proof of infeasibility returns exit status 0. The optional `--periods` tries to justify the whole set of optimal ring lengths. Its failure leaves any certificate for total size intact.

~~~python
from counts import costs, first_core, fixed_gate
from periods import all_periods
from orders import sharp_pair
from threshold import endpoint
from short_ring import moderate_example

d = ("1/4", "1/100", "-3/20")
assert first_core(d) == 42
assert not fixed_gate(d, 42, 28)
assert fixed_gate(d, 42, 29)
result = costs(d)
assert result.exact and result.lower == 58
assert all_periods(d).number == 1
odd, even, certificate = sharp_pair(3, 2)
assert odd == even[:-1] and certificate["lhs"] < certificate["rhs"]
assert endpoint(10).lo > 1
assert costs(("1/2", "1/4", "0.34250225084898")).lower == 5
assert costs(("1/2", "1/4", "0.34250225084899")).lower == 6
bracket, edges = moderate_example()
assert len(edges) == 10
~~~

The solver uses the exact nonlinear-real theory when a terminal model is needed. The default budget is 2,000 ms per solver call and per terminal system build, with a 12-second soft budget for the gate search. Individual algebraic operations may take longer. A budget-limited answer gives proved bounds and exit status 2. Invalid inputs also give a diagnostic and status 2. A timeout never proves nonexistence. Set `--timeout-ms 0` to disable both timing limits. There is no practical runtime guarantee.

~~~shell
python -B counts.py --timeout-ms 0 1/3 0 -1/10
python -B counts.py --smt 3 2 1/2 1/4 1 > terminal.smt2
~~~

The second command writes the full three-ring-site, two-leaf test in SMT-LIB format. It retains the choice of sites up to cyclic rotation. `dual.realization` produces rounded rational rates for a separated two-interval construction. These are numerical witnesses. The exact positive-rate existence argument uses a smooth local inverse and a perturbation.

## Rebuild the five vector figures and the paper

Use Tectonic 0.17.0. Leave `SOURCE_DATE_EPOCH` unset while building the figures. Set it to `1797465600` for the TeX step. On PowerShell use `$env:SOURCE_DATE_EPOCH='1797465600'` before the final command.

~~~shell
python -B verify.py --all
python -c "from pathlib import Path; Path('output/pdf').mkdir(parents=True, exist_ok=True)"
SOURCE_DATE_EPOCH=1797465600 tectonic --untrusted --outdir output/pdf paper/minimum.tex
~~~

[Checks of algebraic cases](audit.py) run as part of `verify.py`. They include signed profiles, degeneracies, finite terminal equations, regular and singular data, exact powers and independent period scans. The 58-state generator calculation checks rational approximations to the first four cumulants to absolute errors below $2\cdot10^{-19}$. The large example uses integer and rational arithmetic without allocating the full graph.

The `--all` option runs the [additional checks](redteam.py) before rebuilding the figures. These cover the second variations of the attachment test, 540 inputs on and near the fourth-moment boundary, and 252 more full generators. A quartic with one positive root independently checks the endpoint for selected indices through $10^8$. Seven sign tests at the two levels use whole intervals and positive polynomial coefficients. For a target less than $10^{-38}$ below the exceptional threshold, direct substitution of rounded five-state rates gives absolute errors below $10^{-56}$ in all four cumulant rates.

## Attribution and review

AI assistance covered research, calculations, code, figures and writing. No independent human peer review or formal verification is claimed. This is a working extension, with no priority claim. The executable checks cover finite calculations.

The [license](../LICENSE) attributes the manuscript, figures and documentation to R1kieL under CC BY 4.0. Python code is under MIT. Third-party material keeps its own license.
