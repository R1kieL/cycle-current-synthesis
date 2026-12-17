# One observed current, network size and observation time

[Release v0.3](https://github.com/R1kieL/cycle-current-synthesis/releases/tag/v0.3) adds three unsigned working manuscripts to the [cycle-current-synthesis series](https://github.com/R1kieL/cycle-current-synthesis). OpenAI Codex contributed to the derivations, writing, figures and software. Independent human review and formal verification remain open. No priority claim is made.

| What is given? | What can be inferred? | Working manuscript |
| --- | --- | --- |
| A complete stationary law of marked jumps | The cost of restricting the hidden graph to one cycle | [Identical records](output/pdf/invisible.pdf) · 35 pages |
| Exact current cumulants and the cycle affinity | Minimum size, the effect of an escape ceiling and the cost in return time | [Fixed affinity](output/pdf/fixed.pdf) · 41 pages |
| One signed record of finite duration | Required observation time, sensitivity to calibration and rare-event limits | [Observation time](output/pdf/sampling.pdf) · 25 pages |

[Adversarial checks of the third manuscript](REVIEW.md) include two independent calculations that run with the Python standard library. The three experiments use different assumptions and comparison graphs.

For a quick start, pick [network size](../reading/size.md), [topology](../reading/topology.md) or [observation time](../reading/time.md). The [eight-page guide](../reading/output/pdf/guide.pdf) follows one detector through the examples. The papers below keep their original v0.3 versions.

## A detector that cannot distinguish the two minimum graphs

[How many states does a single cycle cost?](output/pdf/invisible.pdf) · [source](paper/invisible.tex) · [exact example data](data/marked-pair.json)

In a stationary continuous-time Markov chain, observe every event time and direction on one channel. Two finite, bidirectional networks reproduce the **same law on every stationary time window**. The minimum with arbitrary topology is six states. A single cycle with any number of attached trees requires seven. Both examples have mean current one and affinity log 49. Every cycle avoiding the detector is at equilibrium.

The construction extends to minima 6d and 7d for each positive integer d. For the first pair, Theorem 4 gives exact minima for every prefix of the current cumulants. The following numbers are the **first orders** that already force the final size, for this particular example.

| Candidate class | Full-record minimum | No unobserved parallel channel | A parallel channel is permitted |
| --- | ---: | ---: | ---: |
| Single cycle, fixed affinity log 49 | 7 | 6 | 6 |
| Single cycle, free positive affinity | 7 | 10 | 10 |
| Any topology, one fixed drive log 49 | 6 | 6 | 6 |
| Any topology, one free drive | 6 | 8 | 9 |
| Any topology and any drives | 6 | 10 | 12 |

One drive means that deleting the observed channel leaves a reversible network. The two detector conventions differ in whether a competing model may have an additional unrecorded transition between the two observed endpoints. The full waiting law of this example determines that there is no such transition. Finite cumulant lists can admit one.

The complete-record theorem for a three-site ring counts ranks and tests an interval of contact ratios. At unrestricted minimum M the sharp extra cost is floor((M−3)/2). For longer rings, Section 4 gives a finite cap, terminal reduction, and exact tests for a constant cross numerator or one cross zero with all poles shared. The general sharp extra cost at larger lengths and larger excess dimensions remains open here.

## How prescribing the affinity changes the cost

[Counting states at fixed cycle affinity](output/pdf/fixed.pdf) · [source](paper/fixed.tex)

The graph has a single ring with positive finite forward and reverse rates, including two distinguishable channels for a two-site ring. A reversible tree may be attached at any site. Minimize the total number of states over all ring lengths and all rates at a specified affinity A. Use **Q = exp(−A)**, a number strictly between zero and one. Larger Q means weaker driving.

With mean current C1 normalized to one, supply F = C2/C1, S = C3/C1, K = C4/C2 and then C5/C1, C6/C2, … in order. L includes the mean. The same observations F = 3, S = 49/4, K = 100 have the following exact minima.

| Q | Ring sites | Attachment sites | Through S | Through K |
| --- | ---: | ---: | ---: | ---: |
| 0.1 | 2 | 1 | 3 | 4 |
| 0.11 | 2 | 2 | 4 | 5 |
| 1/9 | 3 | 3 | 6 | 7 |
| 0.1118 | 6 | 6 | 12 | 13 |
| 0.112 | infeasible | — | — | — |

As A approaches sqrt(24/5) from above, every odd total from five onward occurs. No finite realization in the class works at or below the limit. Section 5 also gives an isolated increase at the reference drive of a Poisson difference. This is a different family of observations.

Other results include a finite decision procedure, sharp worst-case totals for each prescribed shortest ring length, an all-order rank formula and a complete classification through order four when two sites are feasible. Feasibility, minimum ring length and minimum total size are distinct questions. The period minimizing the total can exceed the shortest feasible one.

### Rates, slow returns and a second seven-state example

Rational Q and rational observations permit rational rates at a feasible period within the general size bound. The individual stationary flux ratios need not be equal. At second order the rational construction may need one additional state. For general data the procedure for minimizing the size can require a real feasibility calculation.

An escape rate is the **sum of all rates leaving a state**, in units of C1. It includes every outgoing channel and branch. In the family above, the best possible maximum escape rate at a given period has a closed formula. The period achieving the lowest infimum can differ from the shortest feasible one. For Q = 0.11181708 these periods are 26 and 20. Their peak rate infima are approximately 7.121 billion and 29.890 billion. Through K the infima need not be attained.

Fix Q = 1/9 − 10^−8, still with F = 3, S = 49/4, K = 100.

| Constraint | Minimum total | Ring sites at that total | Consequence |
| --- | ---: | ---: | --- |
| No ceiling | 5 | 2 | Some state must have an escape rate above 296,296,305 at this size. |
| All escape rates ≤ 11000 | 7 | 3 | Some off-ring state must have mean time back to the ring above 210433. |

The [short decimal construction](data/capped-seven.csv) and [refined construction](data/shorter-return.csv) use strictly positive rational rates. Both have the marked forward edge 2 to 0. Their longest mean returns are about 210434.882 and 210433.828. The second beats the optimum with identical ring sites and comes within 1.4 × 10^−18 of a universal lower bound. This distinction requires rational comparisons. It has no practical measurement interpretation at this precision. The two constructions are separate from the identical-record pair at Q = 1/49.

For strict data of even order L, at fixed period and affinity, the shortest possible longest return diverges on approaching the minimum rate requirement. Section 12 computes the leading improvement from concentrating slow spectral weight on one site. Its order is Z^(1−L), where Z is the best time with identical sites. The approximation uses the minimum number of states that can approach the rate infimum.

## How long must a winding current be observed?

[Finite observation manuscript](output/pdf/sampling.pdf) · [source](paper/sampling.tex) · [four exact rate tables](data/observation-pairs.csv)

Observe signed crossings of one edge in a stationary single-cycle graph. Let T bound the mean time to reach the ring from each off-ring state. All times use C1 = 1. A waiting time can exceed T. In the following separated tests, Q = 1/9 exactly, F = 3, S = 49/4, and every escape rate is at most 11000. The alternative is K = 100. The bounds concern continuous observations with exact timing.

| Null hypothesis | Order of required duration at fixed error | Pair giving a lower bound |
| --- | ---: | --- |
| The graph actually uses at most six states | T² | A6 versus A7 |
| The first four cumulants admit a six-state graph | T⁴ | A7 versus B7 |

B7 uses seven states and has the same four cumulants as B6. At T = 10^12, for equal priors on A7 and B7, the best success probability is below 50.062% even over 10^22 time units. The bound holds for complete trajectories with the visited labels, excluding a roster of unvisited states. It is specific to this pair. The upper bounds require only the marked record. For regular bounded ranges of the last cumulant, the minimax squared error at order L and duration H scales as min(1, T^L/H). This rate statement uses the hypotheses in Section 3 of the observation manuscript.

### Precision of the third cumulant

Section 5 and Appendix A address an actual six-state null under the same assumptions, now with |S − 49/4| ≤ r ≤ 10^−5 on each side. Write a = 3(100 − Kmax)/8, where Kmax is the largest six-state fourth ratio at the exact center. The certified range is 28.97098 < a < 28.97165. For a fixed small testing error, the required duration has order

~~~text
1 / (max(a/T − r, 0)^2 + T^(−4)).
~~~

For example, 28/T gives quadratic time and 29/T gives quartic time for large T. At a/T − T^(−3/2) the order is cubic. These are asymptotic statements. The value of Kmax is defined by the finite optimization in the paper. Neither a numerical fit nor a rounded value of a determines the threshold in the proof.

Section 7.1 compares all three experiments at the same finite T = 10^17 and H = 10^43. With the exact third cumulant and a six-state null, a signed-record test is correct with probability at least 96.875% on each hypothesis. With only a six-state explanation, there is a pair with average success below 50.195% under equal priors. With an actual six-state null and half-width 29/T in S, another pair gives success below 50.0000005%. The large numerical times separate rigorous bounds. The two upper bounds on success apply even if all visited states are observed, without a roster of unvisited states.

Passages are times between successive **new positive maxima** of the signed total. Discard the first passage. Near the sharp exit rate bound, an excess in the last even moment can be carried by extremely rare long passages. The manuscript gives all limiting frequency profiles and a compound Poisson limit for the empirical moment in the regime of shortest returns. The limits refer to a sequence of networks with the same population observations. With any one fixed network the empirical moment is consistent.

## Reproduce the three studies

Keep this directory and the six parent modules together. These modules are `budget.py`, `cycle.py`, `example.py`, `generator.py`, `graphics.py` and `realize.py`. Use the present directory as the working directory. The reference build uses Python 3.12.5 and the exact dependency versions in [requirements.txt](requirements.txt). With a fresh virtual environment activated, run

~~~sh
python -m pip install -r requirements.txt
python -B verify.py
python -B verify.py --all
~~~

From this directory you can also run `python -B verify.py --study time --all` for just the observation paper. The other choices are `size` for the fixed-affinity paper and `topology` for the identical-record paper. A standalone topic download selects its own group automatically. The full repository runs all three groups by default.

The regular run includes the primary finite exclusions, direct determinant checks and symbolic identities. The extended run adds the second stationary-point exclusion, more full generators, endpoint examples, disjoint intervals, rank-law constructions, rate and timing tests, and all eleven vector figures. Regenerating [the portable data](data/marked-pair.json) is optional with `python -B case_data.py --write`. Its size table summarizes the proofs. No solver consults that table.

For the two [independent replays](REVIEW.md) alone, use only Python and the files in this directory.

~~~sh
python -I -S -B sampling_replay.py
python -I -S -B stationary_replay.py
~~~

Rebuild the manuscripts with Tectonic 0.17.0 from this directory. Create `output/pdf` first if it is missing. For byte comparison, regenerate the figures before setting `SOURCE_DATE_EPOCH=1797465600` for the three TeX commands and use the same cached TeX bundle.

~~~sh
python -B draw.py
tectonic --untrusted --outdir output/pdf paper/invisible.tex
tectonic --untrusted --outdir output/pdf paper/fixed.tex
tectonic --untrusted --outdir output/pdf paper/sampling.tex
~~~

## Small examples

Run these as separate commands. Observation values can be integers, exact fractions or terminating decimals. Python callers should use integers, strings or `fractions.Fraction`. Binary floating-point inputs are rejected for rational decisions.

~~~sh
python -B records.py
python -B readout.py
python -B spine.py
python -B detection.py
python -B balanced.py
python -B finite.py 1/9 3 49/4 100
python -B finite.py 1/9 5/4 1 1
python -B ladder.py
python -B ladder.py --period 1000000000
python -B windows.py
python -B rational_plan.py 1/9
python -B kinetics.py --cap 11000
python -B rate_check.py
python -B concentrate.py
python -B delay.py
python -B passage.py
python -B sampling.py
python -B size_test.py
python -B calibration.py
python -B regularity.py
python -B rare.py
~~~

The two `finite.py` commands return seven and five. The second is the matched Poisson example. With Q = 1/10 it needs four. The large example in `ladder.py` obtains the answer by comparing certified rational bounds on consecutive thresholds. It does not build a billion-site matrix.

~~~python
from fractions import Fraction as R
import drive, finite, invisible, readout, records, spine
from cycle import target
from generator import count

# A record includes the probability of each next sign, not just its waiting time.
K = readout.sample(6, records.six())
assert K == readout.sample(7, records.seven())
s = readout.sizes(K)
assert (s.general, s.ring) == (6, 7)

# The inverse uses only the observed two-by-two matrix.
K2 = spine.printed_example()
answer = spine.classify(K2)
assert (answer.n, answer.linear, answer.total, answer.position) == (5, 7, 8, 0)
n, edges = spine.build(K2)
assert readout.sample(n, edges) == K2

# At Q = 1/9 a two-site core accepts the Poisson-difference target.
obs = (R(5, 4), 1, 1)
ans = finite.minimum("1/9", obs)
assert ans.exact and ans.lower == 5
plan = drive.small_plan(2, 1, obs)
assert plan.size == 5 and count(5, plan.edges(), 4) == target(obs)
assert finite.minimum("1/10", obs).lower == 4
assert finite.minimum("1/49", invisible.list_at(1, 9)).lower == 7
~~~

A directed edge is `(source, destination, rate, signed_increment)`. The rate table in the first manuscript and `records.seven()` mark the edge 0 to 1. The helper `invisible.plan().edges()` marks the last ring edge instead. Changing the counting edge on a single ring preserves the long-time cumulants. For complete waiting times use the specified channel throughout. The file [marked-pair.json](data/marked-pair.json) gives exact rates for both graphs with the same channel marked, rational coefficients of the four conditional transforms and the normalized observations.

The [rate examples](data/short-fits.csv) give 14 additional graphs for the upper bounds in Theorem 4. Group rows by class and through-order. Divide each rate numerator by its denominator exactly. Most rates are rounded to 68 decimal places. The two-state fit is rational without rounding. Run `python -B rate_examples.py` to regenerate the rates in memory, compare them to the file, test paired rates and balance where imposed, and compute the cumulants directly. Use `--write` to replace the local copy of the CSV. The rate list demonstrates attainability numerically. The proof of exact existence is given in Sections 7 to 9.

### Rate and duration calculations

~~~python
from fractions import Fraction as R
import kinetics, delay, sampling, size_test, passage, calibration, sampling_replay
from generator import count

opt = kinetics.optimize("0.11181708")
assert (opt.shortest, opt.best) == (20, 26)
assert kinetics.cutoff(kinetics.EXAMPLE, 11000)
assert kinetics.small_budget(kinetics.EXAMPLE).lo > 10962966
graph, longest = delay.refined()
assert kinetics.peak(graph) < 11000 and 210433 < longest < 210434
assert count(*graph, 4) == (1, 3, R(49, 4), 300)

models = sampling.examples(10**12)
assert count(*models["B6"], 4) == count(*models["B7"], 4)
bound = sampling.entropy(models["A7"], models["B7"])
assert bound.tv_below(10**22, ".004")  # relative entropy and Pinsker
tables = sampling_replay.read_rows("observation-pairs.csv")
sq, _, _ = sampling_replay.distance(tables["A7"], tables["B7"], 10**22)
assert sq < R(".001234")**2  # geometric mean of path densities
assert size_test.plan(10**17, minimal=True).cutoff == 7108
assert size_test.plan(10**12, minimal=True).block < size_test.plan(10**12).block

theta = calibration.threshold()
assert R("28.97098") < theta.lo < theta.hi < R("28.97165")

# A short example for the sampling convention, with a deliberately wide interval.
record = [(1, 1), (2, -1), (3, 1), (5, 1), (8, 1)]
fit = passage.estimate(record, 16, (1, 3, R(49, 4)), (-200, 200))
assert fit.complete and fit.used == 2 and fit.value == 26
~~~

The last result illustrates how to obtain an ordinary C4 estimate from two waits. It has no precision guarantee for this short record. Inputs to `passage.estimate` are (time, sign) pairs. The clipping interval is for C4, so divide by F for K. The function uses a prespecified number of waits and reports `complete=False` if too few records were reached or the duration is below eight time units. The separate `size_test.plan` and `size_test.classify` implement the conservative block tests of Section 4. Their guarantees require the full planned observation window, the specified hypotheses and a valid time bound.

The four graphs in [observation-pairs.csv](data/observation-pairs.csv) use different rate choices from the two graphs at Q = 1/9 − 10^−8. In each CSV a rate is its numerator divided by its denominator. Use `python -B rate_check.py --write`, `python -B delay.py --write` and `python -B sampling.py --write` to regenerate the three tables.

## Calculation guide

| Module | Scope |
| --- | --- |
| `drive.py` | Exact feasibility and shortest period at rational Q. A construction with rational f = coth(A/(2n))/n and a corrected last moment. Its size is an upper bound in general. |
| `finite.py` | Analytic shortcuts followed by a finite search over periods and leaf counts. `--smt N R` exports the polynomial constraints for N ring sites and at most R off-ring states. |
| `two.py`, `ladder.py` | Exact two-site classification and the fixed observations of Theorem 1. A missing result from `two.cost` excludes just that period. |
| `gaps.py`, `pinning.py` | Rational interpolation, a one-attachment inverse, and a sufficient double-root test for forced cancellations on triangles. |
| `rank_law.py`, `skellam.py` | Positive one-site moment data, interval splitting, and shifted Poisson differences. The one-site transform is an auxiliary function. No physical one-state ring is allowed. |
| `rational_plan.py` | Positive rational rates at rational inputs, with unequal edge ratios when necessary. |
| `kinetics.py`, `rate_check.py` | Joint rate bounds, exact cap decisions on the staircase, heterogeneous graph tests and the first capped graph. |
| `concentrate.py`, `delay.py` | Exact uniform time comparisons, concentration of the slowest weight and the refined capped graph. |
| `sampling.py`, `passage.py` | Stationary trajectory bounds, rational comparison graphs, record estimator and independent lifted first passages. |
| `size_test.py`, `rare.py` | Explicit block tests for the separated hypotheses and scaled return and passage moments. |
| `calibration.py`, `regularity.py` | Calibration bounds, shifted families, same-duration comparisons and a reproducible subdivision of 1220 rectangles with symbolically checked derivatives. |
| `sampling_replay.py` | Cofactors, full tilted determinants, path comparisons, integer block lengths and the order-two endpoint at infinity. |
| `stationary_replay.py` | Independent exclusion on 48,058 rectangles with the exact dual, plus a control point that must survive if the target changes. |
| `windows.py` | Rational disjoint-interval certificates attaining the worst-case bounds on adjacent orders. |
| `records.py`, `invisible.py` | The two rational graphs, full killed resolvents, stationary probabilities, scaled families, determinant factors and direct cumulants. |
| `ports.py`, `readout.py` | Minimum realizations for rational balanced residues and classification from a rational waiting transform, including algebraic poles. |
| `chain.py`, `spine.py` | Longer alternative paths, certified dimension bounds, forced endpoint removal, and reconstructions. The one-zero implementation accepts rational rank-two poles and arbitrary real algebraic rank-one poles from a rational transform. |
| `detection.py`, `sixth_order.py`, `stability.py` | The single-cycle identification thresholds, exact rational subdivisions, and the absolute error box at order nine. |
| `sixth_box.py`, `robust.py` | Interval checks for the three first identifying orders in Section 10. |
| `unrestricted.py`, `balanced.py` | All remaining rows of Theorem 4, with explicit low-dimensional realizations and exact exclusions. |

`finite.minimum` returns `None` for infeasibility at every period, or a result with `period`, `lower` and `upper`. The period is the shortest feasible one. A strict interval means that a test is unresolved. The command-line exit status is 2 for an unresolved result or invalid arguments. Read the diagnostic. The time budget is soft, applies to the terminal search, and excludes earlier analytic work. Use `--timeout-ms 0` to remove it. An unknown solver answer cannot raise the lower bound. The mathematical finite decision procedure has no practical speed guarantee.

The certificates are exact. Rates printed as decimal approximations, midpoint root replays, and the even weak-drive example are additional numerical checks. The perturbation boxes below concern population data. The time-dependent probability guarantees in the observation manuscript are separate and use its own assumptions.

### Perturbations of the seven-state observations

Use `python -B sixth_box.py`, `python -B stability.py` and `python -B robust.py` to check the exclusions in Section 10. The radii are absolute, applied to every ratio independently. The first two also allow Q to vary by the stated amount around 1/49. An exclusion means there is no smaller fit in the indicated class anywhere inside the box. It makes no assertion of compatibility at the reference size for an arbitrary nearby point.

| L | Excluded models | Absolute radius |
| --- | --- | ---: |
| 6 | Single cycles with at most six states, near the reference drive | 10^−21 |
| 9 | Single cycles with at most six states, near the reference drive | 10^−15 |
| 10 | Single cycles with at most six states, arbitrary positive drive | 10^−17 |
| 12 | All graphs with at most five states, arbitrary drives | 2 × 10^−11 |

## Subdivision format

The files in [certificates](certificates) give search choices for independent rational verification. All coefficient signs are recomputed. The Python verifier constructs the initial vertices and simplices from the equations. No external solver or floating-point search is needed to recheck the subdivisions.

- The triangle test visits the 16 tetrahedra in `sixth_order.region` order. The order-five and longer-period tests start with index triangles `(0,1,2)` and `(1,2,3)` pushed in that order. The balanced test starts with a single triangle. Each stack is last-in first-out.
- A negative tag `−j` bisects edge j, numbered from one in lexicographic order of vertex pairs. Push the child replacing the first endpoint, then the child replacing the second. Midpoint coordinates are stored homogeneously.
- Positive tags below 10000 index tests from one. The triangle case starts with four contact tests. Other cases start with numerator coefficients in ascending order. Each list continues with entries in the corresponding JSON file. An entry contains a zero-based level index and an integer direction. Index 2 tests the denominator alone where justified. It is never used for the balanced family.
- A tag at least 10000 indexes the cut list after subtraction of 10000. A rational cut tests the two translated sign counts. A balanced cut of the form `d2:-1.8` checks that the polynomial at the negative extreme is positive definite after translation while coefficient 2 of the translated cross polynomial is negative. This would contradict the principal-minor expansion.
- `seven.json` is a separate order-seven check. Its adaptive subdivision is generated by `detection.cover`. The first four central directions use the two extreme phases. Each of the remaining directions uses the level order in `detection.seven`.

## Status and terms

The manuscripts and figures are in English. All three studies are working drafts. The checks test specific identities, examples and finite covers. They do not certify the general analytical proofs automatically. The [license](../LICENSE) attributes the manuscripts, figures and documentation to R1kieL under CC BY 4.0 and the verification code to R1kieL under MIT. The example data accompany the documentation. The subdivision files accompany the verification code.
