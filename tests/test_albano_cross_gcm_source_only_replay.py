"""Reproduce independently calculated source-only cross-GCM diagnostics."""
import sys
from pathlib import Path

import numpy as np

SRC = Path(__file__).resolve().parents[1] / "research/fresh_transplant"


def test_albano_cross_gcm_source_only_replay():
    if not (SRC / "albano2025_cross_gcm_residual_agreement_v01.py").exists():
        raise AssertionError("Missing exploratory source-only reproducer")
    sys.path.insert(0, str(SRC))
    try:
        from albano2025_cross_gcm_residual_agreement_v01 import evaluate
        result = evaluate()
    finally:
        sys.path.remove(str(SRC))
    assert result["source_cells"] == 95
    assert result["biological_response_opened"] is False
    assert result["fold_sizes"] == [10,10,9,9,9,10,10,10,9,9]
    expected = {
        "BIO1": (76, 59, [0.9179182425939788, 0.9254900858259141, 0.8611853936646663],
                 [0.8509555854249667, 0.9015053715935085, 0.8259176004920035]),
        "BIO12": (59, 45, [0.6452148250363781, 0.546760906613503, 0.8461768053909671],
                  [0.5798515529413139, 0.37326191721668345, 0.7383693004681956]),
    }
    for feature, (n, nz, r, rz) in expected.items():
        m = result["metrics"][feature]
        raw = m["unmodified_oof"]["all"]
        within = m["within_fold_centered_descriptive"]["all"]
        assert raw["all_same_nonzero_sign"] == n
        assert within["all_same_nonzero_sign"] == nz
        np.testing.assert_allclose(list(raw["pearson_r"].values()), r, rtol=0, atol=1e-9)
        np.testing.assert_allclose(list(within["pearson_r"].values()), rz, rtol=0, atol=1e-9)
