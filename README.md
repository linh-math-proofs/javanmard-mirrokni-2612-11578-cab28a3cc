# The Arbitrary-Mean Order-$1/2$ Tsallis Mutual Information Inequality on the Boolean Cube

**Author:** Linh V. H. Le (ORCID: [0009-0009-4743-5806](https://orcid.org/0009-0009-4743-5806))  
**Zenodo Archive (Concept DOI):** [https://doi.org/10.5281/zenodo.25080910](https://doi.org/10.5281/zenodo.25080910)  
**Source Problem:** [arXiv:2612.11578](https://arxiv.org/abs/2612.11578)  
**Read:** [Overview](SKETCH.pdf) · [Research Note](NOTE.pdf)

We resolve Conjecture 3.11 of Javanmard, Mirrokni, and Woodruff (arXiv:2612.11578v1), proving the arbitrary-mean order-$1/2$ Tsallis mutual information inequality $b(\E[g]) - \E[b(T_\rho g)] \le b(1/2) - b((1-|\rho|)/2)$, where $b(p) = 2(\sqrt{p}+\sqrt{1-p}-1)$, for all $n \ge 1$, $\rho \in [-1,1]$, and Boolean functions $g$ on $\{-1,1\}^n$, with equality on $0 < |\rho| < 1$ if and only if $g$ is a dictator or an anti-dictator. By relative convexity of binary entropy over $b$, this gives a direct order-$1/2$ Tsallis proof of the full unbalanced Courtade–Kumar inequality. The proof stitches an upper-half linear-shifted induction anchor to downward Ornstein–Uhlenbeck continuation across an interior correlation $\rho_0$.

## Verification status

| check | result |
|---|---|
| Certified numerical audit bundle | PASS — self-contained `audit_bundle/` with `SHA256SUMS.txt` and `verify_all.py` (requires `python-flint`). |

## How to verify

**Prerequisites:**
- **Python 3.10+:** Install required packages: `pip install python-flint`.

```bash
git clone https://github.com/linh-math-proofs/javanmard-mirrokni-2612-11578-cab28a3cc
cd javanmard-mirrokni-2612-11578-cab28a3cc
python3 -m pip install python-flint
(cd audit_bundle && sha256sum -c SHA256SUMS.txt && python3 verify_all.py)
```

## Repository layout

| path | what |
|---|---|
| [`SKETCH.pdf`](SKETCH.pdf) / [`SKETCH.tex`](SKETCH.tex) | Short standalone Overview of the result, obstruction, and proof mechanism |
| [`NOTE.pdf`](NOTE.pdf) / [`NOTE.tex`](NOTE.tex) | Complete self-contained Research Note (PDF and LaTeX source) |
| [`audit_bundle/`](audit_bundle/) | Self-contained numerical/certified verification bundle with checksums |
| [`tsallis_half_audit_bundle_v1.tar.zst`](tsallis_half_audit_bundle_v1.tar.zst) | Frozen compressed verification bundle archive |
| [`CITATION.cff`](CITATION.cff), [`LICENSE`](LICENSE) | Citation metadata and Apache-2.0 license |

## Notes

- **AI assistance.** The proof search, computational verification, and exposition were developed with extensive assistance from AI language models. AI systems are not authors; the author takes full responsibility for the released work.

## License

This repository is licensed under the Apache License, Version 2.0 (SPDX: `Apache-2.0`); see [`LICENSE`](LICENSE).

## Citation

Citation metadata is also provided in [`CITATION.cff`](CITATION.cff):

```bibtex
@misc{le_2026_javanmard_mirrokni_2612_11578_cab28a3cc,
  author       = {Linh V. H. Le},
  title        = {The Arbitrary-Mean Order-1/2 Tsallis Mutual Information Inequality on the Boolean Cube},
  year         = {2026},
  doi          = {10.5281/zenodo.25080910},
  url          = {https://doi.org/10.5281/zenodo.25080910}
}
```
