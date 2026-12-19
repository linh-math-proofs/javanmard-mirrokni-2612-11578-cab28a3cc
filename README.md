# Arbitrary-Mean Order-1/2 Tsallis, Symmetric Phi-Entropy, and Courtade-Kumar Stability on the Boolean Cube and Gaussian Space

**Author:** Linh V. H. Le (ORCID: [0009-0009-4743-5806](https://orcid.org/0009-0009-4743-5806))  
**Zenodo Archive (Concept DOI):** [https://doi.org/10.5281/zenodo.25080909](https://doi.org/10.5281/zenodo.25080909)  
**Source Problem:** [arXiv:2612.11578](https://arxiv.org/abs/2612.11578)  
**Read:** [Overview](OVERVIEW.pdf) · [Research Note](RESEARCH_NOTE.pdf)

## Quick Idea (Overview)

[![Research Overview](OVERVIEW.png)](OVERVIEW.pdf)

**Download:** [Overview PDF](https://github.com/linh-math-proofs/javanmard-mirrokni-2612-11578-cab28a3cc/raw/main/OVERVIEW.pdf) · [Research Note PDF](https://github.com/linh-math-proofs/javanmard-mirrokni-2612-11578-cab28a3cc/raw/main/RESEARCH_NOTE.pdf) · [Preview PDFs on Zenodo](https://doi.org/10.5281/zenodo.25080909)

We resolve the arbitrary-mean order-1/2 Tsallis stability conjecture of Javanmard, Mirrokni, and Woodruff (Conjecture 3.11 of arXiv:2612.11578v1) across bounded functions, symmetric Phi-entropies, and Gaussian space. For all n >= 0, rho in [-1, 1] with d = (1 - |rho|)/2, and g : {-1, 1}^n -> [0, 1], the entropy b_T(p) = 2(sqrt(p) + sqrt(1 - p) - 1) satisfies b_T(E[g]) - E[b_T(T_rho g)] <= b_T(1/2) - b_T(d), with equality on 0 < |rho| < 1 precisely for dictators and anti-dictators (n >= 1). Every symmetric continuous H with H(0) = 0 strictly increasing and convex in b_T inherits this bound without concavity, classifying Tsallis [1/2, 9/2] (including unbalanced Courtade-Kumar), sharp Arimoto [1/2, ∞], Renyi [(sqrt(22) - 2)/4, ∞], Jensen-Shannon, and Vincze-Le Cam entropies, alongside a quantitative Hellinger refinement and Gaussian Mehler transfer with strict non-attainment. Self-contained from classical hypercontractivity, Harris-FKG, and two-point induction, the proof combines one high-correlation band, one bivariate upper sheet, and a one-dimensional lower half.

## Verification status

| check | result |
|---|---|
| Companion computational sanity check | PASS — [`scripts/verify_alt.py`](scripts/verify_alt.py) (finite/numerical checks accompanying the paper proof, not a formal proof; requires `pip install python-flint w2_2_arb_verify_upper w2_3_arb_neardict_and_smallm w2_5_arb_certify_midband`). |

## How to verify

**Prerequisites:**
- **Python 3.10+:** Install required packages: `pip install python-flint w2_2_arb_verify_upper w2_3_arb_neardict_and_smallm w2_5_arb_certify_midband`.

```bash
git clone https://github.com/linh-math-proofs/javanmard-mirrokni-2612-11578-cab28a3cc
cd javanmard-mirrokni-2612-11578-cab28a3cc
python3 -m pip install python-flint w2_2_arb_verify_upper w2_3_arb_neardict_and_smallm w2_5_arb_certify_midband
python3 scripts/verify_alt.py
```

## Repository layout

| path | what |
|---|---|
| [`OVERVIEW.pdf`](OVERVIEW.pdf) / [`OVERVIEW.tex`](OVERVIEW.tex) | Short standalone Overview of the result, obstruction, and proof mechanism |
| [`RESEARCH_NOTE.pdf`](RESEARCH_NOTE.pdf) / [`RESEARCH_NOTE.tex`](RESEARCH_NOTE.tex) | Complete self-contained Research Note (PDF and LaTeX source) |
| [`tsallis_half_audit_bundle_v4.tar.zst`](tsallis_half_audit_bundle_v4.tar.zst) | Frozen compressed verification bundle archive |
| [`scripts/verify_alt.py`](scripts/verify_alt.py) | Independent standalone verification script(s) |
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
  title        = {Arbitrary-Mean Order-1/2 Tsallis, Symmetric Phi-Entropy, and Courtade-Kumar Stability on the Boolean Cube and Gaussian Space},
  year         = {2026},
  doi          = {10.5281/zenodo.25080909},
  url          = {https://doi.org/10.5281/zenodo.25080909}
}
```
