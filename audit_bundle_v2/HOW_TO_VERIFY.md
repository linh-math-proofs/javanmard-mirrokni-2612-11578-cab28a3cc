# How to Verify (`audit_bundle_v2`)

Self-contained, zero-trust `flint.arb` verification bundle for the v2 elementary (`sqrt`/`ln`-only) proof of **Conjecture 3.11** (`conj:tsallis_half`) of A. Javanmard, V. Mirrokni, and D. P. Woodruff (*A Proof of the Symmetric $q$-Stability Conjecture for Boolean Functions on $[1/2, 9]$*, `arXiv:2612.11578v1`).

## 1. Prerequisites (3-Line Reproducible Setup)

Requires Python 3.10+ and `python-flint` (zero `numpy`, zero `scipy`, zero other third-party packages):

```bash
python3 -m venv .venv && source .venv/bin/activate
pip install --upgrade pip python-flint
```

*(Alternatively, with `uv`: `uv run --with python-flint python3 verify_all.py --check-sha256`.)*

## 2. Exact Verification Commands

From inside `audit_bundle_v2/`:

```bash
# 1. Verify cryptographic integrity of all scripts, certificates, and docs:
sha256sum -c SHA256SUMS.txt

# 2. Run the full zero-trust elementary proof verifier (Parts 0 and A-F):
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 verify_all.py --check-sha256

# 3. (Optional companion check) Verify the 5 mathematical obstruction remarks:
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 verify_obstructions.py
```

## 3. Expected Outputs and Runtimes (Single CPU Core)

| Command | Expected Exit Code | Expected Wall Time | Key Output Marker |
| :--- | :---: | :---: | :--- |
| `sha256sum -c SHA256SUMS.txt` | `0` | `< 0.1s` | `8/8` files `OK` |
| `python3 verify_all.py --check-sha256` | `0` | `~90–100s` | `ALL PARTS 0 & A-F PASSED 100% RIGOROUSLY` |
| `python3 verify_obstructions.py` | `0` | `< 0.2s` | `ALL 5 OBSTRUCTION WITNESSES VERIFIED RIGOROUSLY` |

Reference unmodified clean-room receipts are archived in `receipts/verify_all_v2.txt` and `receipts/verify_obstructions_v2.txt`.
