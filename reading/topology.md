# Can different networks look identical?

[Interactive guide](https://r1kiel.github.io/cycle-current-synthesis/#4) · [PDF, p. 4](output/pdf/guide.pdf) · [Download this topic](https://github.com/R1kieL/cycle-current-synthesis/releases/download/v0.3.2/topology.zip) · [Other questions](https://github.com/R1kieL/cycle-current-synthesis)

![The two observed channels have the same stationary record law. A sample is shown between the two graphs.](networks.png)

**Yes, even if the entire probability law of the record is given.** In these examples each jump has a positive reverse rate. Only the burgundy channel is visible. The two networks give the same statistics of crossing times and directions in every stationary window. The sample in the middle is illustrative. Two separate experiments can of course produce different individual traces.

[Read the working paper](../fixed/output/pdf/invisible.pdf) · [Exact channel rates](../fixed/data/marked-pair.json) · [TeX source](../fixed/paper/invisible.tex)

## Try it without installing packages

Use Python 3.12 from the top of the repository or the extracted ZIP.

~~~sh
python -I -S -B reading/demo.py topology
~~~

The [calculation](demo.py) takes the rational rates directly from the two graphs. It reports agreement of **four waiting-time transforms at 13 exact arguments**.

For example, given a forward click, the next one is forward with probability $1029/1390$. Given a backward click, the next one is backward with probability $21/1390$. These two conditional probabilities hold in **both** networks. To check the whole law we also need the timing information.

### Why 13 points suffice

The previous sign tells us which of two endpoints the motor reached. From each endpoint the next sign can again be positive or negative. This makes four combinations. Each transform weights the next waiting time $W$ by $\exp(-zW)$ and includes the probability of its sign.

For a graph with $n$ states those functions come from entries of a matrix inverse, multiplied by the marked jump rates. The numerator degree is at most $n-1$ and the denominator degree is at most $n$. Cross-multiplication for graphs of orders six and seven produces a difference polynomial of degree at most twelve. The inverses exist at the 13 test arguments, and a nonzero polynomial of degree at most twelve cannot vanish at all of them.

This yields exact agreement of the four functions. They determine the stationary record in this setting. Checking a finite list of recorded events would not provide the same conclusion.

## What requires a proof?

- **Pages 1-4.** Why the four functions determine the full stationary record, including the first observed wait.
- **Pages 12-13.** The rational networks, both with mean current one and a single drive of $\log 49$. Every positive integer $d$ gives a scaled example with minima $6d$ and $7d$.
- **Page 18.** Which finite lists of current cumulants already force the final counts. The answer depends on the topology, the allowed drives and whether a hidden parallel channel is permitted.

The demo proves equality of the waiting transforms for this pair. To see why no smaller graph works, follow the rank argument and the single-cycle obstruction in the paper. The [readout code](../fixed/readout.py) starts from the observed functions.

## Reproduce this topic

Use an isolated Python 3.12.5 environment. The ZIP contains one manuscript, its sources, four figures, the shared code, rate tables and finite exclusion certificates.

~~~sh
python -m pip install -r fixed/requirements.txt
python -B fixed/readout.py
python -B fixed/verify.py --study topology --all
~~~

The first program reports the minimum pairs (6, 7), (12, 14) and (18, 21). The extended verifier checks both generators, the finite-order exclusions and perturbation boxes, and redraws the figures. It uses the printed rates as an independent input. For a PDF rebuild use Tectonic 0.17.0 after the Python steps, with `SOURCE_DATE_EPOCH=1797465600` for TeX only.

~~~sh
tectonic --untrusted --outdir fixed/output/pdf fixed/paper/invisible.tex
~~~

For a pair whose laws are merely hard to tell apart over a finite time, see [observation time](https://github.com/R1kieL/cycle-current-synthesis/blob/v0.3.2/reading/time.md). The two experiments have different parameters.

Unsigned working manuscript developed with OpenAI Codex. Independent human review remains open. [Citations](../CITATION.bib) · [License](../LICENSE)
