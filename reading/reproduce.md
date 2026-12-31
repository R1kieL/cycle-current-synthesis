# Reproduction by question

[Overview](../README.md) · [Interactive guide](https://r1kiel.github.io/cycle-current-synthesis/) · [PDF](output/pdf/guide.pdf) · [Full source archive](https://github.com/R1kieL/cycle-current-synthesis/releases/download/v0.3.2/cycle-current-synthesis.zip)

Choose a row. From the top of the repository or the corresponding extracted ZIP, run the example with Python 3.12. The `-I -S` flags isolate the interpreter from installed packages and the user environment.

| Topic | First command | What to look for |
| --- | --- | --- |
| [Network size](size.md) | `python -I -S -B reading/demo.py size` | The unique minimum of 58 at 46 ring sites |
| [Topology](topology.md) | `python -I -S -B reading/demo.py topology` | Four waiting transforms agree at 13 exact arguments |
| [Observation time](time.md) | `python -I -S -B reading/demo.py time` | A uniform guarantee and two distinct pairwise bounds |

The three [topic archives](https://github.com/R1kieL/cycle-current-synthesis/releases/tag/v0.3.2) include only the relevant manuscripts and figures. They share the Python modules, input tables and finite certificates used by the combined verifier. Each includes its own README and SHA-256 manifest. The `fixed/STUDY` marker selects its group automatically. Keep the directory structure intact. Use a full checkout or its matching full ZIP for the complete instructions below. The [previous release](https://github.com/R1kieL/cycle-current-synthesis/releases/tag/v0.3.1) retains the earlier guide.

## Rebuild everything

Start from a clean full archive or checkout. The release-level [checksums](https://github.com/R1kieL/cycle-current-synthesis/releases/download/v0.3.2/SHA256SUMS) cover the attached downloads. Inside each ZIP, `SHA256SUMS` covers its own files except the manifest. Before regenerating anything, use `sha256sum -c SHA256SUMS` from the extracted root where that tool is available.

Use a fresh Python 3.12.5 environment. The fixed-study requirements include the dependencies of the earlier studies. Leave `SOURCE_DATE_EPOCH` unset while running Python.

~~~sh
python -m pip install -r fixed/requirements.txt
python -m pip check
python -B verify.py --all
python -B minimum/verify.py --all
python -B fixed/verify.py --all
python -B reading/guide.py
python -B reading/reader.py
~~~

The three verifiers check the papers and redraw 21 vector figures.

Use Tectonic 0.17.0 from the repository root. The output directories already exist in the archive. These commands use a POSIX shell. In PowerShell use `$env:SOURCE_DATE_EPOCH='1797379200'` before the first TeX command and set it to `'1797465600'` for the remaining four. Clear the variable before drawing figures again.

~~~sh
SOURCE_DATE_EPOCH=1797379200 tectonic --untrusted --outdir output/pdf paper/synthesis.tex
export SOURCE_DATE_EPOCH=1797465600
tectonic --untrusted --outdir minimum/output/pdf minimum/paper/minimum.tex
tectonic --untrusted --outdir fixed/output/pdf fixed/paper/fixed.tex
tectonic --untrusted --outdir fixed/output/pdf fixed/paper/invisible.tex
tectonic --untrusted --outdir fixed/output/pdf fixed/paper/sampling.tex
unset SOURCE_DATE_EPOCH
~~~

The [workflow](../.github/workflows/reproduce.yml) checks the source hashes, rebuilds each group, compares the text and rendered pages of the research PDFs and tests the guide and packaged examples. Matching the original PDF bytes locally can require the same cached TeX bundle. The executable checks do not constitute formal proof verification.

## Illustrated guide

To redraw just the guide, use `python -B reading/guide.py` in the environment above. It writes [eight pages](output/pdf/guide.pdf) with selectable text, bookmarks and links. The PDF uses the [English manuscript](words.json), [page layouts](guide.py), [drawing routines](press.py) and [cover artwork](frontispiece.py). It needs no network connection, installed system fonts or TeX.

The [experiments](demo.py) supply the ring costs, the two marked networks, conditional probabilities and rare-event times. The five signed pulses are an illustrative record, repeated inside the cover ornament and on page 2. The six outer and seven inner markers refer to the two sizes on page 4. The interlaced curves are decorative. The paper links point to the fixed v0.3.2 sources so page references remain stable.

Build the [interactive edition](https://r1kiel.github.io/cycle-current-synthesis/) with `python -B reading/reader.py`. The [builder](reader.py) uses the same examples and [vector geometry](svgplates.py) as the PDF. Its [template](web/template.html), [stylesheet](web/reader.css) and [browser code](web/reader.js) become a single [HTML file](../docs/index.html). Open `docs/index.html` in a browser after extraction or use the [standalone download](https://github.com/R1kieL/cycle-current-synthesis/releases/download/v0.3.2/guide.html). The two files are byte-identical. You can use the controls offline. Following a paper or code link requires a connection.

The site serves the `docs/` directory. The empty `.nojekyll` marker keeps the generated HTML intact. No server-side code or external font service is required. Append a chapter number to the URL, as in [the size experiment](https://r1kiel.github.io/cycle-current-synthesis/#3). Use the chapter menu or the left and right arrow keys to turn pages.

The included static fonts are Adobe [Source Serif 4](type/source-serif-LICENSE.md) and [Source Sans 3](type/source-sans-LICENSE.md). Each is distributed under the SIL Open Font License 1.1. These files and their notices belong in the full source tree. To regenerate the [README graphic](networks.png), use `python -B reading/preview.py` with Poppler's `pdftoppm` on PATH or pass its executable path as the argument. PNG encoder versions can differ.

## Recreate the downloads

From the intact full archive use

~~~sh
python -B reading/bundles.py --check-demos
~~~

The [packager](bundles.py) reads the versioned manifest, refuses modified inputs, writes into `tmp/bundles/` and runs the three examples from fresh extractions. The eleven payloads comprise five original manuscripts, the illustrated PDF, the offline HTML reader, three topic ZIPs and a full ZIP. The separate checksum file covers all eleven. Use a new directory with `--out` to keep an earlier build.

### Technical references

[First paper and inverse constructions](synthesis.md) · [Free-affinity solver](../minimum/README.md) · [Three later studies](../fixed/README.md) · [Review and corrections](../fixed/REVIEW.md) · [License](../LICENSE)
