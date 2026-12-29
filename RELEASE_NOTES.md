# The Exact Price of Nested Linear Measurements · v1.0.0

Initial release · 29 December 2026

To estimate a known real quadratic form on the Euclidean unit ball, we can design a separate set of linear measurements for each budget or commit to one ordered list and use its prefixes. We determine the sharp worst-case ratio between these two strategies in each finite dimension. Both allow the optimal decoder at every budget. A discounted priority rule constructs a list of eigenvectors. A two-budget obstruction proves the matching lower bound against arbitrary real rotations. On individual forms, rotations first help in dimension four. We compute an exact example, characterize compatibility at two budgets, and transfer the ratio to local binary decisions.

In dimension d, let n be the ceiling of d/2. The sharp worst-case ratio is the positive solution C of the equation in which the sum, from k = 1 to n, of C raised to the power -k equals 1. This value is the same for eigenvector lists and unrestricted lists.

The release includes the English manuscript (13 pages), editable LaTeX source, figures, verification code and data. To verify, extract the release ZIP, run `sha256sum -c SHA256SUMS` and follow `README.md`.

The numerical examples reuse 20 frozen rational classifiers and selected cases from Decision boundaries under linear compression (version 1.0.0). The 478 cases involve 37 distinct images from the Digits dataset distributed with scikit-learn, derived from the UCI Optical Recognition of Handwritten Digits dataset. The overlapping cases do not constitute an independent replication.

Prepared with AI assistance. The mathematical proofs await independent review.

Author — Gabriel Magalhães Nunes Guimarães · ORCID 0000-0001-6289-2233

License — CC-BY-4.0

Repository — https://github.com/gabrielguimaraessani/nested-measurements

Related work — https://doi.org/10.5281/zenodo.25728913
