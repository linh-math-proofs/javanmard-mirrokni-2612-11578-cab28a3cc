# How to Verify (`audit_bundle_v4`)

Self-contained, zero-trust `flint.arb` verification bundle for the **v4** proof of arbitrary-mean symmetric $\Phi$-entropy stability on the Boolean cube and Gaussian space — resolving and strengthening **Conjecture 3.11** (`conj:tsallis_half`) of A. Javanmard, V. Mirrokni, and D. P. Woodruff (`arXiv:2612.11578v1`) to all bounded `[0, 1]`-valued functions and the full $\mathcal{C}_{s_1}^+$ relative-convexity cone (Tsallis $q \in [1/2, 9/2]$, Arimoto $q \in [1/2, \infty]$, Rényi $q \in [(\sqrt{22}-2)/4, \infty]$, Jensen–Shannon, Vincze–Le Cam, plus Gaussian Mehler transfer).

## 1. Prerequisites (Reproducible Setup)

Requires Python 3.10+ and `python-flint` (**zero** `numpy`, **zero** `scipy`, **zero** `sympy`, **zero** external 2026 imports, **zero** Lower-Half JSON tables — enforced by the Part 0 runtime AST self-audit):

```bash
python3 -m venv .venv && source .venv/bin/activate
pip install --upgrade pip python-flint
```

*(Alternatively, with `uv`: `uv run --with python-flint python3 verify_v4.py`.)*

## 2. Exact Verification Commands

From inside `audit_bundle_v4/`:

```bash
# 1. Verify cryptographic integrity of all verifier scripts, certificate JSON, and docs:
sha256sum -c SHA256SUMS.txt

# 2. Run the full zero-trust elementary proof verifier (Parts 0, A, B, H, C, D, E, F):
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 verify_v4.py
```

## 3. Expected Outputs and Runtimes (Single CPU Core)

| Command | Expected Exit Code | Expected Wall Time | Key Output Marker |
| :--- | :---: | :---: | :--- |
| `sha256sum -c SHA256SUMS.txt` | `0` | `< 0.1s` | `7/7` files `OK` |
| `python3 verify_v4.py` | `0` | `~51–55s` | ``ALL PARTS 0, A, B, H, C, D, E, F OF `versions/v4.md` PASSED 100% RIGOROUSLY`` |

An unmodified clean-room replay receipt (`52.33s`, exit code `0`, `87,085` total `arb` leaves) is archived in `receipts/verify_v4.txt`.
