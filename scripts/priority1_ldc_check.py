"""Checks for Priority 1 (conditional LDC under no 3 collinear, no 4 concyclic).

Inputs on disk (downloaded 2026-12-21 from
https://github.com/mysticflounder/distinct-distances-general-position,
cited in the README as version 1.0.2, DOI 10.5281/zenodo.23680960):
  results/mckenna_verify/verify_constant_gain_1_40.py
  results/mckenna_verify/verify_constant_gain_5_239.py
  results/mckenna_verify/constant-gain-1-40-K160-c60.json.gz

This script checks:
  1. The exact rational arithmetic converting McKenna's
     d > (1/3 + 1/40)n (for n >= 10^4, general position) via
     F = 4n(3d-n) - 8n + 4m_Delta + 6h into
     F >= (3/10)n^2 - 3000 n  for all n >= 2.
  2. The SHA-256 of the uncompressed certificate matches its README value.
  3. The independent exact verifier rebuilds all 60 cases and prints VERIFIED.

Usage: python -I scripts/priority1_ldc_check.py
"""
from fractions import Fraction as F
from pathlib import Path
import gzip
import hashlib
import re
import subprocess
import sys

ROOT = Path(__file__).resolve().parent.parent


def main():
    root = ROOT
    vdir = root / "results" / "mckenna_verify"
    verifier = vdir / "verify_constant_gain_1_40.py"
    cert = vdir / "constant-gain-1-40-K160-c60.json.gz"
    for p in (verifier, vdir / "verify_constant_gain_5_239.py", cert):
        assert p.is_file(), f"missing {p}"

    # ---- 1. Exact conversion constants
    delta = F(1, 40)
    alpha = 12 * delta  # coefficient of n^2 in 4n(3 d - n) when d=(1/3+delta)n
    assert alpha == F(3, 10)
    C = 3000
    n0 = 10000
    eps = F(1, n0)
    dbar = F(1, 3) + delta
    # 4n(3 dbar - n) = alpha n^2
    n_test = 10777
    assert 4 * n_test * (3 * dbar * n_test - n_test) == alpha * n_test * n_test

    # (a) n >= n0: F = alpha n^2 - 8n + 4 m_Delta + 6h > alpha n^2 - 8n,
    #     and alpha n^2 - 8n >= alpha n^2 - C n because C >= 8.
    assert C >= 8
    # (b) 2 <= n < n0: F >= 0 and alpha n^2 - C n <= 0, since alpha n <= 3000.
    assert alpha * n0 == C
    assert alpha * (n0 - 1) < C
    # (c) at the threshold, even the sharpened bound is positive
    sharp = alpha * n0 * n0 - 8 * n0
    assert sharp > 0
    # (d) explicit corollary d >= (1/3 + 1/40)n - O(1), from
    #     F <= 12n(d - n/3) + 2n  (using m_Delta <= n and h <= n):
    #     d >= n/3 + F/(12n) - 1/6 >= (1/3+1/40)n - (C/12 + 1/6).
    loss_all = F(C, 12) + F(1, 6)
    loss_large = F(8, 12) + F(1, 6)
    assert loss_all == F(1501, 6)
    assert loss_large == F(5, 6)
    # 4 m_Delta + 6h <= 10n (diameter graph <= n edges; hull <= n vertices)
    assert 4 + 6 == 10

    print(
        "constants OK: delta=1/40, alpha=12*delta=3/10, C=3000, n0=10^4; "
        f"F >= (3/10)n^2 - 3000 n for all n>=2; d-loss <= {loss_all} (all n), "
        f"<= {loss_large} for n>=10^4"
    )

    # ---- 2. Certificate hash
    raw = gzip.open(cert, "rb").read()
    h = hashlib.sha256(raw).hexdigest()
    expected = "0ce1bc6d77306573a2eccad01b75168a5faa6d6a058b91c8dcbbd0d1ce6e979a"
    assert h == expected, (h, expected)
    print(f"certificate SHA-256 OK: {h} ({len(raw)} bytes uncompressed)")

    # ---- 3. Re-run the independent exact verifier
    proc = subprocess.run(
        [sys.executable, "-I", str(verifier), str(cert)],
        cwd=str(root),
        capture_output=True,
        text=True,
        timeout=600,
    )
    out = proc.stdout + proc.stderr
    assert proc.returncode == 0, out[-2000:]
    assert "VERIFIED: in every case no profile satisfies the rows" in out, out[-2000:]
    mgap = re.search(r"smallest gap = ([0-9.eE+-]+)", out)
    assert mgap is not None, out[-2000:]
    ngap = float(mgap.group(1))
    assert ngap > 0
    ncases = len(re.findall(r"^  case \[", out, flags=re.M))
    assert ncases == 60, ncases
    print(f"exact verifier OK: {ncases} cases, smallest exact gap = {ngap:.4e}")
    print("PRIORITY 1 CHECKS PASSED: conditional LDC with alpha=3/10, C=3000")


if __name__ == "__main__":
    main()
