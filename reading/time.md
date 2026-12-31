# How long must we watch?

[Interactive guide](https://r1kiel.github.io/cycle-current-synthesis/#7) · [PDF, pp. 6-7](output/pdf/guide.pdf) · [Download this topic](https://github.com/R1kieL/cycle-current-synthesis/releases/download/v0.3.2/time.zip) · [Other questions](https://github.com/R1kieL/cycle-current-synthesis)

**Start on [page 20 of the observation paper](../fixed/output/pdf/sampling.pdf).** A motor can visit an important branch so rarely that even a long record misses it. What can a detector of exact crossing times and directions guarantee from a single stationary observation window?

## Try it without installing packages

Use Python 3.12 from the top of the repository or extracted ZIP.

~~~sh
python -I -S -B reading/demo.py time
~~~

The [demo](demo.py) checks two distinct examples from [channel rates](../fixed/data/observation-pairs.csv) and a [network with a slow branch](../fixed/data/shorter-return.csv). They share mean current one, noise $F=3$ and an escape ceiling of 11,000 at every state. Each model has one ring with reversible branches.

### Example 1 · The meaning of six states

Let $T$ bound the **mean** time back to the ring from each off-ring state. A single wait can exceed $T$. Set $Q=\exp(-A)=1/9$ for cycle affinity $A$. The signed current has long-time cumulant rates $C_j$. Here $C_1=1$, $F=C_2$, $S=C_3$ and $K=C_4/C_2$. At $S=49/4$, a six-state fit implies $K<32$ (p. 9). The alternative has $K=100$.

The test has two versions. With $S=49/4$ known exactly and fixed small error, the required duration grows as $T^2$ when the small candidate really has at most six states. It grows as $T^4$ when the first four cumulants merely admit a six-state explanation. In the second case an extra state can carry a very slow return.

For the same $T=10^{17}$ and duration $H=10^{43}$, the finite bounds are as follows.

| Null hypothesis | Information on $S$ | Probability of a correct decision |
| --- | --- | --- |
| At most six actual states | Exact | At least 96.875% on both hypotheses |
| Six states can explain four cumulants | Exact | Below 50.195% on one equal-prior pair |
| At most six actual states | Half-width $29/T$ on both sides | Below 50.0000005% on another equal-prior pair |

The first guarantee uses only signed event times. The other two bounds hold even for the full visited path without a roster of unvisited states. The large numbers separate rigorous bounds. The actual time for a particular experiment may be much shorter.

The CSV stores $T=10^{12}$. For the longer horizon, the code reconstructs the local moments and changes the two return times, then checks the resulting graphs. [Review and corrections](../fixed/REVIEW.md) · [Independent calculation](../fixed/sampling_replay.py)

### Example 2 · How a long wait goes unseen

Change the drive to $Q=1/9-10^{-8}$ and keep $S=49/4$ and $K=100$. In the seven-state example, returning from the slow leaf takes about 210,434 units on average. The mean gap between entries exceeds $2.03\times10^{20}$. In a stationary window of length $10^{12}$ the probability of ever visiting that leaf, including starting there, is below $4.926\times10^{-9}$. The [size study](https://github.com/R1kieL/cycle-current-synthesis/blob/v0.3.2/reading/size.md) explains how the speed limit forces slow returns.

## Where to find the argument

- **Pages 2-4.** The hypotheses and the waiting rule. Discard the time to the first new positive maximum. Use intervals between successive new maxima.
- **Pages 5-8.** The minimax squared error at order $L$ scales as $\min(1,T^L/H)$ under the regularity assumption in Theorem 2.
- **Pages 12-14 and Appendix A.** Why the calibration half-width near $28.97/T$ changes the growth law. The coefficient has a certified interval.
- **Pages 15-19.** The network changes as an escape ceiling approaches its infimum. In the shortest-return regime the empirical passage moment has a compound Poisson limit at the critical scale. For one fixed graph the ordinary law of large numbers still applies.

## Reproduce this topic

The first two checks run with the Python 3.12 standard library alone. The second covers 48,058 rectangles. The full verifier also checks the original 1,220-rectangle proof, symbolic identities, examples and three vector figures. Use Python 3.12.5 for the reference build.

~~~sh
python -I -S -B fixed/sampling_replay.py
python -I -S -B fixed/stationary_replay.py
python -m pip install -r fixed/requirements.txt
python -B fixed/verify.py --study time --all
~~~

[TeX source](../fixed/paper/sampling.tex) · [Observation rule](../fixed/passage.py) · [Block tests](../fixed/size_test.py). Use Tectonic 0.17.0 after the Python steps, with `SOURCE_DATE_EPOCH=1797465600` for TeX only.

~~~sh
tectonic --untrusted --outdir fixed/output/pdf fixed/paper/sampling.tex
~~~

Unsigned working manuscript developed with OpenAI Codex. Independent human review remains open. [Citations](../CITATION.bib) · [License](../LICENSE)
