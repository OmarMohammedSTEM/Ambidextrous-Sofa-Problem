# The Ambidextrous Moving Sofa Problem — Paper 1 Code & Data Archive

> **Note for Reviewers:** This repository contains **only Paper 1** (currently under peer review). Papers 2 and 3 have been moved to their own separate repositories linked below.

**Paper 1:** *An Independent Path-Space Optimization Attack on the Ambidextrous Moving Sofa Problem: Numerical evidence for the local optimality of Romik's sofa*  
**Author:** Omar Mohammed (ORCID: `0009-0009-4017-0497`)  
**Zenodo DOI (Paper 1 & Code Archive):** [10.5281/zenodo.21195095](https://doi.org/10.5281/zenodo.21195095)

---

## Contents of This Repository (Paper 1)

- `paper_preprint.pdf` — Paper 1 preprint manuscript.
- `src/` — Path-space Fourier optimization ($K=1,\dots,5$), Newton polish, $36\times 36$ finite-difference Hessian spectrum, eigenvector line scans, free-knot cubic splines, and non-monotone rotation tests:
  - `ambi.py`, `polish.py`, `k5.py`, `newton.py`, `hess.py`, `hess2.py`, `linescan.py`, `spline_opt.py`, `warp_opt.py`
- `data/` — Saved optimization, Hessian, and line-scan data:
  - `ambi_results.json`, `ambi_results_part2.json`, `hess.json`, `hess_h0.0075.json`, `hess_h0.03.json`, `linescan.json`
- `figures/` — Figures used in Paper 1:
  - `ambi_sofa_k5n.png`, `convergence.pdf`
- `test_asym_emergence.py` — Checks symmetry emergence from random asymmetric initializations.

---

## Other Papers in the Series

- **Paper 2:** [OmarMohammedSTEM/Ambidextrous-Sofa-Problem-Paper2](https://github.com/OmarMohammedSTEM/Ambidextrous-Sofa-Problem-Paper2)
- **Paper 3:** [OmarMohammedSTEM/Ambidextrous-Sofa-Problem-Paper3](https://github.com/OmarMohammedSTEM/Ambidextrous-Sofa-Problem-Paper3) (Zenodo: [10.5281/zenodo.24732131](https://doi.org/10.5281/zenodo.24732131))
- **Earlier combined draft (Papers 1 & 2):** Preserved on the [`unified-draft`](https://github.com/OmarMohammedSTEM/Ambidextrous-Sofa-Problem/tree/unified-draft) branch.
