# What can one current reveal?

Imagine watching one transition in a molecular motor. You know the exact time and direction of every crossing. **Could you tell which of these two networks you are watching?**

[![Six states with two independent cycles, seven states with one cycle. Watching the burgundy channel gives the same law for crossing times and directions.](reading/networks.png)](reading/topology.md)

For these rates, even the complete stationary law of the observed events agrees. Both networks are as small as possible under their respective topology constraints.

**[Open the interactive guide](https://r1kiel.github.io/cycle-current-synthesis/)** · [Eight-page PDF](reading/output/pdf/guide.pdf) · [Download the offline guide](https://github.com/R1kieL/cycle-current-synthesis/releases/download/v0.3.2/guide.html)

Start with [five clicks](https://r1kiel.github.io/cycle-current-synthesis/#2), [change the ring length](https://r1kiel.github.io/cycle-current-synthesis/#3) or [compare the two networks](https://r1kiel.github.io/cycle-current-synthesis/#4). The [reading map](https://r1kiel.github.io/cycle-current-synthesis/#8) points to the relevant pages in all five papers. The downloaded HTML file works offline in a browser.

## Pick one question

| Start here | A result you can check | Take just this topic |
| --- | --- | --- |
| [How many states are needed?](reading/size.md) | In one example, increasing a ring from 42 to 46 sites reduces the minimum total from 71 to 58. | [Size and rates · ZIP](https://github.com/R1kieL/cycle-current-synthesis/releases/download/v0.3.2/size.zip) |
| [Can different networks look identical?](reading/topology.md) | The law pictured above needs six states in general and seven on a single cycle with trees. | [Topology · ZIP](https://github.com/R1kieL/cycle-current-synthesis/releases/download/v0.3.2/topology.zip) |
| [How long must we watch?](reading/time.md) | In a separated test, the time grows as $T^2$ or $T^4$ depending on what “six states” means. $T$ bounds the mean return time from each off-ring state. | [Observation time · ZIP](https://github.com/R1kieL/cycle-current-synthesis/releases/download/v0.3.2/time.zip) |

Each link opens a short explanation, a worked example and the relevant proofs. The examples use different physical parameters. You can start with any topic.

### Try the picture

Unzip the topology package or use the full repository. From its top directory, run this with Python 3.12 and no installed packages.

~~~sh
python -I -S -B reading/demo.py topology
~~~

The calculation reads the two networks' rational rates and compares four waiting-time transforms at 13 exact points. [Why 13 points suffice](reading/topology.md) · [Other examples and full reproduction](reading/reproduce.md)

## Papers and verification

<details>
<summary>Five working manuscripts, with page numbers and source files</summary>

| Question | Paper | Where to start | Source |
| --- | --- | --- | --- |
| Which currents are possible? | [Current cumulants on a cycle with trees](output/pdf/synthesis.pdf) | pp. 2-5 | [TeX](paper/synthesis.tex) |
| Which network is smallest? | [Counting hidden states from a winding current](minimum/output/pdf/minimum.pdf) | pp. 20-23 | [TeX](minimum/paper/minimum.tex) |
| What does a rate limit cost? | [Counting states at fixed cycle affinity](fixed/output/pdf/fixed.pdf) | pp. 32-33, 38-39 | [TeX](fixed/paper/fixed.tex) |
| What can remain hidden forever? | [How many states does a single cycle cost?](fixed/output/pdf/invisible.pdf) | pp. 1, 12, 18 | [TeX](fixed/paper/invisible.tex) |
| What can a finite sample reveal? | [How long must a winding current be observed?](fixed/output/pdf/sampling.pdf) | pp. 20, 3, 12 | [TeX](fixed/paper/sampling.tex) |

[Original inverse tests](reading/synthesis.md) · [Free affinity](minimum/README.md) · [Technical guide to the three later studies](fixed/README.md) · [Observation-time review notes](fixed/REVIEW.md)

</details>

[Release v0.3.2](https://github.com/R1kieL/cycle-current-synthesis/releases/tag/v0.3.2) · [Full ZIP](https://github.com/R1kieL/cycle-current-synthesis/releases/download/v0.3.2/cycle-current-synthesis.zip) · [Checksums](https://github.com/R1kieL/cycle-current-synthesis/releases/download/v0.3.2/SHA256SUMS) · [![Reproduce papers](https://github.com/R1kieL/cycle-current-synthesis/actions/workflows/reproduce.yml/badge.svg?branch=main)](https://github.com/R1kieL/cycle-current-synthesis/actions/workflows/reproduce.yml?query=branch%3Amain)

The guides introduce five unsigned working manuscripts, unchanged from [v0.3](https://github.com/R1kieL/cycle-current-synthesis/releases/tag/v0.3). OpenAI Codex contributed to the research, writing, illustrations, code and checks. Independent human review and formal verification remain open. No priority claim is made.

[Paper citations](CITATION.bib) · [Software citation](CITATION.cff) · [License](LICENSE) · [Related work on bare rings](https://github.com/R1kieL/ring-winding-cumulants) · [Research portfolio](https://github.com/R1kieL)

Papers, guide, illustrations, example data and documentation use CC BY 4.0 with attribution to R1kieL. Python, JavaScript, interface code, verification subdivisions and the workflow use MIT. The [bundled typefaces](reading/reproduce.md#illustrated-guide) retain their SIL Open Font Licenses.
