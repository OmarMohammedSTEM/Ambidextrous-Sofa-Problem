# The Ambidextrous Moving Sofa Problem — Complete Trilogy Code & Data Archive

**Author:** Omar Mohammed (ORCID: `0009-0009-4017-0497`)  
**Zenodo DOIs:**
- Paper 1 & Code Archive: [10.5281/zenodo.21195095](https://doi.org/10.5281/zenodo.21195095)
- Paper 3 Preprint: [10.5281/zenodo.24732131](https://doi.org/10.5281/zenodo.24732131)

**GitHub Repository:** [https://github.com/OmarMohammedSTEM/Ambidextrous-Sofa-Problem](https://github.com/OmarMohammedSTEM/Ambidextrous-Sofa-Problem)

---

## Overview of the Three-Paper Trilogy

This repository contains the numerical optimization solvers, high-resolution polygon clipping benchmarks, symbolic cubic-field verification scripts, and continuum Sturm–Liouville spectral solvers for the three-paper series on the Ambidextrous Moving Sofa Problem:

1. **Paper 1:** *An Independent Path-Space Optimization Attack on the Ambidextrous Moving Sofa Problem: Numerical evidence for the local optimality of Romik's sofa*
   - Direct path-space Fourier optimization ($K=1,\dots,5$), calibration on Hammersley's sofa, Double-Hammersley baseline ($1.546538$), Newton-polished $K=5$ optimum ($1.6449449 \pm 3.4\times 10^{-6}$), and $36\times 36$ finite-difference Hessian spectrum.

2. **Paper 2:** *Variational Coercivity, Regularity-Cone Global Optimality, Ultra-High-Resolution Asymptotics ($N=5000$), and the Silver-Ratio Gudermannian Identity for the Ambidextrous Moving Sofa Problem*
   - Silver-Ratio Gudermannian closed form ($\xi_0 = \frac{1}{3}\ln(1+\sqrt{2})$, $A_R = 2\cosh(2\xi_0) - 1 + \operatorname{gd}(\xi_0) \approx 1.644955218425440$), global Routh–Wirtinger coercivity on $\mathcal{V}$, $N=5000$ polygon intersection scaling, 4-level Romberg extrapolation ($1.56\times 10^{-10}$ error), overcomplete Fourier frame overlap ($99.98\%$ in $L^2$), and $|\Delta|^3$ notch-apex stencil leakage.

3. **Paper 3:** *The Cubic Field $\mathbb{Q}(\tan\beta)$, Vertical-Slice Epigraph Duality, Continuum Sturm–Liouville Spectral Theory, and Polytope Asymptotics for the Ambidextrous Moving Sofa Problem*
   - Canonical basis and minimal polynomials in $\mathbb{Q}(Y)$ ($4Y^3+3Y-1=0$), quantitative $W^{2,\infty}$ stability radius $\varepsilon_0 = \frac{1}{2}\sin\beta \approx 0.142818$, exact vertical-slice epigraph duality and stopping-time rearrangement, continuum Sturm–Liouville eigenvalues ($\mu_1 = 2.756181604205$) and Mercer trace ($\operatorname{Tr}(\mathcal{L}_{\mathrm{RW}}^{-1}) = 0.5347612400$), Dirichlet-to-Neumann waist stiffness ($\kappa_{\mathrm{rel}} = \frac{6}{3+2\sin^2\beta} \approx 1.89683719$), $O(K^{-3})$ Sobolev–Gibbs law, and certified dual polytope upper bounds ($U_N \downarrow A_R$).

---

## Reproducing the Results of Papers 2 and 3

### Requirements
- Python 3.8+ with `numpy` (`pip install numpy`)

### Running the Verification Suites
```bash
# 1. Verify all identities, Romberg tables, and N=5000 asymptotics of Paper 2
python3 paper2_verification.py
# -> Outputs paper2_results.json

# 2. Verify all Q(Y) minimal polynomials, Sturm-Liouville eigenvalues, Mercer traces,
#    DtN waist stiffness, and dual polytope bounds of Paper 3
python3 paper3_verification.py
# -> Outputs paper3_results.json
```
