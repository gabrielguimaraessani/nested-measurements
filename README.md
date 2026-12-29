# The Exact Price of Nested Linear Measurements

**Author:** Gabriel Magalhães Nunes Guimarães · **ORCID:** [0000-0001-6289-2233](https://orcid.org/0000-0001-6289-2233) · **Version:** 1.0.0 · **License:** [CC-BY-4.0](LICENSE)

**Preprint · 29 December 2026**

**Repository:** [https://github.com/gabrielguimaraessani/nested-measurements](https://github.com/gabrielguimaraessani/nested-measurements)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25762102.svg)](https://doi.org/10.5281/zenodo.25762102)

- **Version DOI (v1.0.0):** [10.5281/zenodo.25762102](https://doi.org/10.5281/zenodo.25762102)
- **Concept DOI (all versions):** [10.5281/zenodo.25762101](https://doi.org/10.5281/zenodo.25762101)
- **Zenodo record:** [https://zenodo.org/records/25762102](https://zenodo.org/records/25762102)

Read [the manuscript](main.pdf) or [its LaTeX source](main.tex). This standalone preprint follows [Decision boundaries under linear compression](https://doi.org/10.5281/zenodo.25728913), version 1.0.0.

## Abstract

To estimate a known real quadratic form on the Euclidean unit ball, we can design a separate set of linear measurements for each budget or commit to one ordered list and use its prefixes. We determine the sharp worst-case ratio between these two strategies in each finite dimension. Both allow the optimal decoder at every budget. A discounted priority rule constructs a list of eigenvectors. A two-budget obstruction proves the matching lower bound against arbitrary real rotations. On individual forms, rotations first help in dimension four. We compute an exact example, characterize compatibility at two budgets, and transfer the ratio to local binary decisions.

## Contribution

The setting is a known real quadratic form on the unit ball. A decoder can be redesigned at each prefix of one list of noiseless, nonadaptive linear measurements. Theorem 1 gives the worst full-list factor in dimension $d$. It is the positive root of $\sum_{j=1}^n C^{-j}=1$ with $n=\lceil d/2\rceil$. The worst factors for unrestricted lists and eigenvector lists coincide, even though rotations can help on an individual spectrum. The first strict example occurs in dimension four. The result also has an interpretation for the leading wrong-sign loss near regular decision boundaries.

The earlier [eigenvector theorem](https://github.com/gabrielguimaraessani/decision-boundaries-linear-compression/blob/v1.0.0/paper/main.tex#L150-L169) addresses the uniform factor two over dimensions. Its dynamic program is retained as a credited tool. The fixed-dimension construction, obstruction against arbitrary rotations, two-prefix criterion and exact four-dimensional comparison are the main contributions of this manuscript.

To verify the integrity of the distributed files, run:

```sh
sha256sum -c SHA256SUMS
```

## Fast offline replay

From this directory run the following command with Python 3.12 and standard Linux shell utilities.

~~~sh
sh VERIFY.sh
~~~

It checks all finite examples and summary tables against the shipped results. Standard-library exact fractions suffice. The script unsets PYTHONOPTIMIZE since the verification uses assertions. A successful replay prints “Dimension constants, exact rotation witness and finite data verified.” This mode reads the stored certificate tables.

## Full crossing replay

For a complete reproduction of the numerical case study, use a compatible x86-64 Linux environment. The archived run used CPython 3.12.16. The dependencies are pinned in requirements.txt.

~~~sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r requirements.txt
sh VERIFY.sh --full
~~~

The verifier regenerates the floating candidate file in a temporary directory and checks its SHA-256 digest. It rebuilds 478 spectral enclosures, compares all 17 baseline columns, recomputes the list and interval exclusions and checks 55,951 supplemental threshold records before the fast replay. No model training or network access is required after dependency installation. Numerical builds, LAPACK implementations or archive encoders can change the candidate digest. If that happens the strict replay stops. Diagnose the environment before claiming replication.

## Contents

| File | Purpose |
|---|---|
| [NUMERICS.md](NUMERICS.md) | Arithmetic conventions and derivation of spectral and finite-radius estimates |
| [checks/sharp.py](checks/sharp.py) | Root brackets, dynamic programming on the lower family, and exact algebra for Proposition 3 |
| [checks/flags.py](checks/flags.py) | Priority-rule tests on 48,619 spectra and matching tests on 142,505 pencils |
| [checks/arrays](checks/arrays) | Twenty frozen models on the scikit-learn Digits input representation |
| [checks/propose.py](checks/propose.py), [checks/centers.py](checks/centers.py) | Candidate generation and integer certificate of the local crossing data |
| [checks/paths.py](checks/paths.py) | Certified eigenvector order and rotation exclusions |
| [results/paths.csv](results/paths.csv) | P and N designate a positive or negative measurement. The lower and upper columns bound the reuse ratio |
| [results/thresholds.csv](results/thresholds.csv) | Independent-budget queries supplied for reproducibility. Radius is two to the negative k, and the budget includes the normal measurement |
| [source/baseline.csv](source/baseline.csv) | The 17 prior certificate fields retained for comparison |
| [plot.py](plot.py) | Regenerate both figures from the archived CSV tables |

## Build

The two vector figures are included. With pdfLaTeX, Latin Modern, amsmath, amsthm, amssymb, fancyhdr, microtype, geometry, booktabs, graphicx, xcolor and hyperref, run from the paper root.

~~~sh
sh BUILD.sh
~~~

To redraw both figures first, use the pinned Python environment and run the commands below. This replaces the figure PDFs and compiled manuscript in your working copy.

~~~sh
python3 -B plot.py
sh BUILD.sh
~~~

## Scope and provenance

The numerical examples reuse 20 frozen rational classifiers and selected cases from Decision boundaries under linear compression (version 1.0.0). The 478 cases involve 37 distinct images from the Digits dataset distributed with scikit-learn, derived from the UCI Optical Recognition of Handwritten Digits dataset. The overlapping cases do not constitute an independent replication.

The working notes on rotated flags, the companion audit and the previous Digits study supplied the source examples, checks and data for this preprint. This manuscript was assembled with AI assistance and awaits independent mathematical review. No historical priority is claimed.

## Citation and license

See [CITATION.cff](CITATION.cff) and [CITATION.bib](CITATION.bib).

The manuscript, figures, code and data in this release are licensed under [Creative Commons Attribution 4.0 International (CC-BY-4.0)](https://creativecommons.org/licenses/by/4.0/). See [LICENSE](LICENSE).
