# The Arbitrary-Mean Order-1/2 Tsallis Mutual Information Inequality on the Boolean Cube

Author: **Linh V. H. Le** (Independent Researcher, USA · `vhlinhle@gmail.com` · ORCID `0009-0009-4743-5806`)  
Zenodo Archive: https://doi.org/10.5281/zenodo.25080910

Resolves Conjecture 3.11 of Javanmard, Mirrokni, and Woodruff ([arXiv:2612.11578v1](https://arxiv.org/abs/2612.11578v1)), proving the arbitrary-mean order-$1/2$ Tsallis mutual information inequality $b(\mathbb{E}[g]) - \mathbb{E}[b(T_\rho g)] \le b(1/2) - b((1-|\rho|)/2)$ for all $n \ge 1$ and $\rho \in [-1, 1]$ with exact dictator/anti-dictator equality characterization on $0 < |\rho| < 1$. By strict relative convexity of binary Shannon entropy over $b(p) = 2(\sqrt{p}+\sqrt{1-p}-1)$, this yields a direct order-$1/2$ Tsallis proof of the full unbalanced Courtade--Kumar inequality.

## Contents
- **Overview:** [SKETCH.pdf](SKETCH.pdf) ([SKETCH.tex](SKETCH.tex))
- **Research Note:** [NOTE.pdf](NOTE.pdf) ([NOTE.tex](NOTE.tex))
- **Rigorous `python-flint` (`Arb`) verifier bundle:** [audit_bundle/](audit_bundle/) ([REVIEW_GUIDE.md](audit_bundle/REVIEW_GUIDE.md), [SHA256SUMS.txt](audit_bundle/SHA256SUMS.txt), frozen archive [tsallis_half_audit_bundle_v1.tar.zst](tsallis_half_audit_bundle_v1.tar.zst))

## Verification
```bash
cd audit_bundle && sha256sum -c SHA256SUMS.txt && python3 verify_all.py
```
