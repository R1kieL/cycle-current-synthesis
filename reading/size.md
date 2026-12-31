# How many states does the current require?

[Interactive guide](https://r1kiel.github.io/cycle-current-synthesis/#3) · [PDF, pp. 2-3 and 5](output/pdf/guide.pdf) · [Download this topic](https://github.com/R1kieL/cycle-current-synthesis/releases/download/v0.3.2/size.zip) · [Other questions](https://github.com/R1kieL/cycle-current-synthesis)

**Start with the [46-site example, pp. 20-23](../minimum/output/pdf/minimum.pdf).** Imagine a motor moving in both directions around a ring. It can also make excursions into branches and come back. A detector watches just one edge. Given the long-run fluctuations of its signed count, how small can a compatible network be?

## Try it without installing packages

Use Python 3.12 from the top of the repository or extracted topic ZIP.

~~~sh
python -I -S -B reading/demo.py size
~~~

You should see these rows among the 17 exact results.

| Ring sites | Extra states | Minimum total |
| ---: | ---: | ---: |
| 42 | 29 | 71 |
| 45 | 14 | 59 |
| **46** | **12** | **58** |
| 47 | 12 | 59 |

Four more ring sites let the model match the same fluctuations with 17 fewer states on branches. Any ring longer than the 58-site endpoint of the scan already costs more than the optimum.

Here $C_j$ is the long-time cumulant of order $j$ per unit time. The inputs are $F=C_2/C_1=1/4$, $S=C_3/C_1=1/100$ and $K=C_4/C_2=-3/20$. The positive driving force is free. The [demo](demo.py) uses the feasibility test to exclude shorter rings and rational bisection to check the hypotheses of Theorem 5 in the minimum paper at each remaining length. That theorem supplies both the lower bound and a construction. The general solver can also bound many lengths at once.

## Which proof do you need?

| If you know… | Read this first | Further calculations |
| --- | --- | --- |
| A candidate ring length and drive | [Which cumulants are attainable?](../output/pdf/synthesis.pdf) pp. 2-5 | [Original examples](synthesis.md) |
| Four cumulants, with the drive free | [Minimum total size](../minimum/output/pdf/minimum.pdf) pp. 20-23, then pp. 1-8 | [Solver guide](../minimum/README.md) |
| A fixed drive or an upper limit on rates | [Counting states at fixed cycle affinity](../fixed/output/pdf/fixed.pdf) pp. 2, 32-33 and 38-39 | [Rate construction](../fixed/kinetics.py) · [Refined example](../fixed/data/shorter-return.csv) |

A separate example holds $(C_1,F,S,K)=(1,3,49/4,100)$ and $Q=\exp(-A)=1/9-10^{-8}$ fixed. The affinity $A$ is the log ratio of forward to reverse rate products. The minimum rises from five states to seven when the **sum** of outgoing rates at each state is capped at 11,000. A hidden return then takes over 210,433 time units on average from at least one state. [Why this matters for observation time](https://github.com/R1kieL/cycle-current-synthesis/blob/v0.3.2/reading/time.md)

## Reproduce this topic

The package contains three papers, their sources and figures, the shared verification code and the inputs. Use a fresh Python 3.12.5 environment. The fixed-study requirements cover all three papers in this topic.

~~~sh
python -m pip install -r fixed/requirements.txt
python -B minimum/counts.py --periods 1/4 1/100 -3/20
python -B fixed/kinetics.py --cap 11000
python -B verify.py --all
python -B minimum/verify.py --all
python -B fixed/verify.py --study size --all
~~~

Expect the optimal ring interval 46 through 46, a feasible capped graph and 14 regenerated figures. The three verifiers cover the inverse construction, the free-affinity minimum and the fixed-affinity bounds respectively. Any unresolved solver interval is reported explicitly.

For the PDFs, create each output directory if missing, then use Tectonic 0.17.0. For byte comparison set `SOURCE_DATE_EPOCH` to 1797379200 for the first command and 1797465600 for the last two. Leave it unset for the Python commands.

~~~sh
tectonic --untrusted --outdir output/pdf paper/synthesis.tex
tectonic --untrusted --outdir minimum/output/pdf minimum/paper/minimum.tex
tectonic --untrusted --outdir fixed/output/pdf fixed/paper/fixed.tex
~~~

Unsigned working manuscripts developed with OpenAI Codex. Independent human review remains open. [Citations](../CITATION.bib) · [License](../LICENSE)
