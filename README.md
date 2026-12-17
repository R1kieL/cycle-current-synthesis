# Current cumulants on a cycle with trees

[Release v0.2](https://github.com/R1kieL/cycle-current-synthesis/releases/tag/v0.2) · [Complete source and PDFs](https://github.com/R1kieL/cycle-current-synthesis/releases/download/v0.2/cycle-current-synthesis.zip) · [Checksums](https://github.com/R1kieL/cycle-current-synthesis/releases/download/v0.2/SHA256SUMS) · [![Reproduce papers](https://github.com/R1kieL/cycle-current-synthesis/actions/workflows/reproduce.yml/badge.svg?branch=main)](https://github.com/R1kieL/cycle-current-synthesis/actions/workflows/reproduce.yml?query=branch%3Amain)

How much of a hidden network can be inferred from a current measured on one edge? The answer depends on whether the goal is the shortest ring, the fewest attachment sites or the smallest complete network.

| Working manuscript | Main question | Reproduction |
| --- | --- | --- |
| [Counting hidden states from a winding current](minimum/output/pdf/minimum.pdf) · 44 pages | How many states in total are required when the positive affinity is free? | [Examples and checks](minimum/README.md) · [PDF download](https://github.com/R1kieL/cycle-current-synthesis/releases/download/v0.2/minimum.pdf) |
| [Current cumulants on a cycle with trees](output/pdf/synthesis.pdf) · 33 pages | Which cumulants are attainable at a prescribed ring length and affinity? | [Original v0.1](https://github.com/R1kieL/cycle-current-synthesis/releases/tag/v0.1) · [PDF download](https://github.com/R1kieL/cycle-current-synthesis/releases/download/v0.2/synthesis.pdf) |

## Counting all states

At $(F,S,K)=(1/4,1/100,-3/20)$ the shortest ring has 42 sites and needs at least 29 additional states. The smallest network has **58 states** with 46 on the ring and 12 leaves. For four cumulants, polynomial tests of degree at most six decide how many ring sites must allow excursions. Three consecutive candidate totals remain. The final tests may be expensive and a timeout returns bounds.

The [second paper](minimum/paper/minimum.tex) also gives sharp worst-case counts at every finite order and an exact threshold for the cost of one further hidden state. For three ring sites, allowing finite reverse rates raises this threshold above the forward limit.

~~~shell
cd minimum
python -m pip install -r requirements.txt
python -B counts.py --periods 1/4 1/100 -3/20
python -B verify.py --all
cd ..
~~~

See the [full instructions](minimum/README.md) to rebuild the second manuscript. The remainder of this page covers the original paper and its examples. The first manuscript and its code are unchanged from v0.1.

## Exact inference of ring length and affinity

[Working paper, 33 pages](output/pdf/synthesis.pdf) · [LaTeX](paper/synthesis.tex) · [Inverse problem](cycle.py) · [State counts](budget.py) · [Checks](verify.py)

A finite, time-homogeneous Markov network has one ring of $n\ge2$ sites, with arbitrary finite trees attached at any sites. Every edge has finite positive rates in both directions. Count unit signed crossings of one ring edge. In a two-site ring, distinguish the two channels. Orient the current so that the cycle affinity $A$ and $C_1$ are positive.

Here $C_j$ are long-time current cumulants per unit time. The data list starts with $F=C_2/C_1$, $S=C_3/C_1$, $K=C_4/C_2$ and continues with $C_5/C_1,C_6/C_2,\ldots$. The mean sets the time unit. These ratios differ from standardized moments.

### Guide to the first paper

- **Pages 1–5.** A necessary and sufficient test for a finite list at fixed ring length and affinity. The inverse of the current generating function gives a truncated moment problem with a required mass at zero. Positive semidefiniteness alone can fail.
- **Pages 6–12.** A phase bound from eigenvalue interlacing gives necessity. Identical side paths at the ring sites give sufficiency. At singular feasible data the ring rates and the local responses are fixed.
- **Pages 13–15.** Sharp lower bounds on affinity and minimum ring length. If the affinity or length is free, the two moment matrices must be strictly positive definite in the appropriate limit.
- **Pages 16–21.** Exact counts of attachment sites and total states for a family of four-cumulant observations. The proof uses a bound on the upward change in a difference of spectral counting functions.
- **Pages 21–26.** Keeping every original ring rate, two extra states at one site suffice for any prescribed pair $(S,K)$ when $F$ is sufficiently large. The extension to any finite order gives a sharp large-noise count of extra states. Two graphs can also have the same complete marked record.
- **Pages 27–30.** A finite-record limitation. Two exact populations can agree through order $L-1$ and differ at order $L$, yet have arbitrarily close stationary records over any fixed horizon. In this construction the observation scale grows as the $L$th power of the lifetime scale of the rare excursions.
- **Pages 31–33.** A separate bare-ring example, reproduction details and references.

At fixed $n,A$, let $f=\coth(A/(2n))/n$, $b=1/n^2$, $D=F-f$ and $s=S-b$. Either the ring is bare and homogeneous with $F=f$ and $S=K=b$, or the exact conditions are

$$
D>0,\qquad S < b+\frac{3}{2}(F^2-f^2),\qquad
K\ge b-\frac{3D(F^2-b)}{F}+\left(\frac{4D}{F}-2\right)s+
\frac{4s^2}{3FD}.
$$

The lower equality requires a matching branch response at every site. For a free length use $b=0$, $f=2/A$. For a free affinity use $f=1/n$. With both free use $b=f=0$. In all three cases the inequality for $K$ is strict and the homogeneous exception disappears.

## The worked example

Use Python 3.12. The following commands and both inverse constructions require only the standard library. Use integers, `Fraction` objects and decimal or fraction strings for exact inputs.

~~~shell
python -B cycle.py 1/4 0 -9/50
python -B cycle.py --affinity 250 1/4 0 -9/50
python -B cycle.py --n 103 --f 1001/102897 1/4 0 -9/50
python -B budget.py
~~~

The first query allows every length and positive affinity. The second fixes the affinity. The third constructs a 103-site ring with two identical additional path states per site. It uses $A=103\log 1000$. The integer 102897 in the denominator is $103\cdot999$. The generator calculation retains all 309 states. The last command certifies the minimum total size over all affinities.

~~~python
from fractions import Fraction as Q
from cycle import attainable, construct, fourth, minimum_period, Pencil
from generator import count
from budget import gates, optimum

obs = ("1/4", 0, "-9/50")
print(minimum_period(obs))                 # 103
print(minimum_period(obs, affinity=250))   # 146
print(gates(25, 103)[0])                   # 70
print(gates(25, None)[0])                  # 6
print(optimum(25))                         # 131, with three minimizing pairs
low, high = Pencil.from_data(None, obs).threshold()
print(float(2 / high), float(2 / low))     # infimum affinity 200

model = construct(3, 1, (2, 0, "2/25"))
print(count(model.order, model.edges(), 4))
# (1, 2, 0, 4/25) as exact fractions
print(fourth(3, 1, 2, 0))                 # S ceiling and K floor at S = 0
print(attainable(3, 1, (2, 0, "-2777/486")))  # True at the floor
~~~

For $(F,S,K)=(1/4,0,-9/50)$ the minimum of 103 ring sites and the minimum of six attachment sites are **separate** minima. The minimum total of 131 is attained at ring/leaf counts $(110,21),(111,20),(112,19)$. At 103 ring sites the minimum is 173 total when affinity is free. At the least possible affinity for that length, at least 206 total states are required. The 309-state rational example is convenient for reproduction.

The function `leaf_template` gives positive rational approximations to the small designs. Exact existence follows from the analytic argument and the finite-bias boxes in Section 7.6. The code does not present rounded parameters as exact solutions. The family-specific state count in `budget.py` uses integers $M\ge25$ with $F=1/4$, $S=0$ and $K=-3(1-1/M)/16$. If an interval does not separate an integer the certificate fails explicitly.

## Keep an existing ring

~~~shell
python -B realize.py 0 2/25
python -B example.py
~~~

~~~python
from realize import Ring, search, cumulants

ring = Ring.from_rates([6, 6, 6], [3, 3, 3])
rho, F, path = search(ring, (0, "2/25"))
print(rho, F, len(path))                   # 1/3, 2, 2
print(cumulants(ring, path, 4))             # (1/3, 2/3, 0, 4/75)
~~~

Here the bare current is one. The path is installed at site 0 only. For general inputs, `Ring.from_rates` divides all rates by the original current. Multiply the returned path rates by `ring.original_mean` before adding them to the original unscaled ring. The routine `synthesize` checks a specified mean fraction and Fano factor. The search doubles $F$ until it succeeds or reports a search limit. It makes no minimal-noise claim.

## Why finite records require care

~~~shell
python -B rare.py
~~~

The code constructs two 721-state networks with identical graph, ring rates, $C_1=1$, $F=1/4$ and $S=0$. The respective $K$ values are $-9/50$ and $1$. The implied minimum ring lengths at free affinity are 103 and five, even though the two actual ring lengths are both 103. Over $10^{12}$ time units the total variation distance between the stationary marked records is below $6\times10^{-10}$ by an exact coupling bound. Direct generator derivatives verify the population values. The construction uses very rare, very slow excursions. This is a worst-case example with unrestricted rates.

## Reproduction of the first paper

~~~shell
python -B verify.py
python -m pip install -r requirements.txt
python -m pip check
python -B verify.py --all
python -c "from pathlib import Path; Path('output/pdf').mkdir(parents=True, exist_ok=True)"
SOURCE_DATE_EPOCH=1797379200 tectonic --untrusted --outdir output/pdf paper/synthesis.tex
~~~

Use Python 3.12.5 and Tectonic 0.17.0 to match the reference build. The default verification uses rational arithmetic and no third-party packages. The final two optional stages check symbolic identities and rebuild the figures and text. Leave `SOURCE_DATE_EPOCH` unset for figure generation. In PowerShell set `$env:SOURCE_DATE_EPOCH='1797379200'` before the TeX command. Tectonic supports `--only-cached` when the required resources are available locally. Run `sha256sum -c SHA256SUMS` in the extracted directory to check the initial files.

| File | Role |
| --- | --- |
| [cycle.py](cycle.py) | Moment matrices, inverse realization, exact rational decisions and period searches |
| [budget.py](budget.py) | Sharp state counts and finite reverse-rate certificates for the specified family |
| [realize.py](realize.py) | Positive quadrature, path synthesis, single-site inverse and all-order replay |
| [generator.py](generator.py) | Independent cumulants from a marked matrix, using rational sparse elimination |
| [example.py](example.py) | Two four-state graphs with identical marked records |
| [rare.py](rare.py) | Two 721-state networks and an exact bound on distinguishability |
| [algebra.py](algebra.py) | Symbolic identities, principal minors, 13-state rectangle and Catalan blocks |
| [figures.py](figures.py) and [graphics.py](graphics.py) | Reproducible vector figures |

## Scope and status

The paper assumes exact stationary long-time ratios. A deterministic tolerance box is included on page 15. Finite-time bias and sampling uncertainty would have to be handled separately. The construction does not describe networks with multiple driven cycles or prove that a marked current identifies the hidden graph.

For the second-order context see [Barato and Seifert (2015)](https://doi.org/10.1021/acs.jpcb.5b01918) and [Pietzonka, Barato and Seifert (2016)](https://doi.org/10.1088/1751-8113/49/34/34LT01). The bare-ring problem is discussed by [Ptaszyński (2022)](https://doi.org/10.1103/PhysRevE.106.024119). The manuscript gives the full references and distinguishes these settings.

Both working manuscripts are unsigned. AI assistance covered the derivation, writing, code and checks. Independent human peer review and formal proof verification remain outstanding. No global priority claim is made. See the [companion bare-ring manuscript](https://github.com/R1kieL/ring-winding-cumulants/blob/v0.2/boundary/output/pdf/region.pdf) for the exact region without side branches.

## Citation and licensing

Use the [title-first paper citations](CITATION.bib) for the manuscripts and the [software citation](CITATION.cff) for the code. The manuscripts, LaTeX sources, original figures and documentation use CC BY 4.0 with attribution to R1kieL. The Python code and workflow use MIT. [Full terms](LICENSE) · [Research portfolio](https://github.com/R1kieL)
