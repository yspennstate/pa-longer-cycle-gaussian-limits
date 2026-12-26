# Logarithmic variances and Gaussian limits for longer cycle counts in preferential attachment

Zenodo: [doi:10.5281/zenodo.24726197](https://doi.org/10.5281/zenodo.24726197) (all versions).

**Author:** Yitzchak Shmalo (Einstein Institute of Mathematics and the Rachel and Selim Benin School of Computer Science and Engineering, The Hebrew University of Jerusalem)

## Summary
For sequential affine preferential attachment with fixed $m \ge 2$ and $\delta > 0$, we prove that every fixed simple cycle count $C_{\ell, n}$ ($\ell \ge 4$) satisfies:
- $\mathbb{E} C_{\ell, n} \sim \kappa_\ell \log n$ and $\operatorname{Var}(C_{\ell, n}) = \mathbb{E} C_{\ell, n} + O(1) \sim \kappa_\ell \log n$, with an explicit ranked-cycle sum for $\kappa_\ell > 0$ (e.g., $\kappa_4(2, 1) = 2016/5$).
- Quantitative Poisson total-variation approximation $d_{\mathrm{TV}}(\mathcal{L}(C_{\ell, n}), \operatorname{Poisson}(\mathbb{E} C_{\ell, n})) = O((\log n)^{-1/2})$ and a central limit theorem, resolving Open Question 8.4 of Dey and Terlov (2026) in the positive-offset sequential regime.

## Contents
- `main.tex`, [`main.pdf`](main.pdf) — manuscript source and compiled PDF
- `figures/` — three vector PDF figures
- `explore.py`, `audit_extra.py`, `audit_probability.py` — standalone exact-rational history enumeration, Beta scan, and Stein-factor verification scripts
- `LICENSE`, `SHA256SUMS`

## Reproducing checks
```bash
python explore.py
python audit_extra.py
python audit_probability.py
pdflatex main.tex && pdflatex main.tex
```
