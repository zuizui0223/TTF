"""Exploratory cross-GCM agreement of response-blind Albano climate residuals.

Uses only previously frozen climate-cell receipts and identical original OOF
folds. Does not qualify a new biological response or change any frozen endpoint.
"""
from pathlib import Path
import json
import argparse
from itertools import combinations

import numpy as np
from albano2025_source_only_MPIO_GCM_historical_innovation_v01 import (
    prepare, rank_and_prediction,
)

REG = Path(__file__).resolve().parent / "source_registry"
MODERN = "albano2025_WC14_modern_BIO1_BIO12_unlabeled_cells_v01.json"
MODELS = {
    "CCSM4": ("albano2025_CCSM4_LGM_BIO1_BIO12_unlabeled_cells_v01.json",
              "albano2025_CCSM4_PRIMARY_historical_climate_novelty_source_only_v01.json"),
    "MIROC-ESM": ("albano2025_MIROC_sensitivity_LGM_BIO1_BIO12_unlabeled_cells_v01.json",
                 "albano2025_MIROC_historical_climate_novelty_source_only_v01.json"),
    "MPI-ESM-P": ("albano2025_MPI_LGM_BIO1_BIO12_unlabeled_cells_v01.json",
                  "albano2025_MPI_historical_climate_novelty_source_only_v01.json"),
}
SOURCE_HEAD = "81dea39521784bb8160c99d7b8d576dce4764b48"


def read(name):
    return json.loads((REG / name).read_text(encoding="utf-8"))


def summarize(e, mask):
    a = e[:, mask]
    if not np.isfinite(a).all() or a.shape[1] < 2:
        raise ValueError("Invalid residual panel")
    var = a.var(axis=1, ddof=1)
    if np.any(var <= 0):
        raise ValueError("Constant residual vector")
    pairs = list(combinations(range(3), 2))
    ensemble_var = a.mean(axis=0).var(ddof=1)
    return {
        "n_cells": int(mask.sum()),
        "pearson_r": {
            f"{list(MODELS)[i]} vs {list(MODELS)[j]}": float(np.corrcoef(a[i], a[j])[0, 1])
            for i, j in pairs
        },
        "all_same_nonzero_sign": int(((np.sign(a) == np.sign(a[0])).all(axis=0)
                                       & (a[0] != 0)).sum()),
        "ensemble_residual_sd": float(np.sqrt(ensemble_var)),
        "ensemble_variance_over_mean_model_variance": float(ensemble_var / var.mean()),
    }


def evaluate():
    current = read(MODERN)
    datasets = []
    frozen = []
    for cell_file, metric_file in MODELS.values():
        past = read(cell_file)
        for entries in (current["cells"], past["cell_profiles"]):
            if len(entries) != 95 or len({(x["row"], x["col"]) for x in entries}) != 95:
                raise ValueError("Duplicate/incomplete source climate cells")
        datasets.append(prepare(current, past))
        frozen.append(read(metric_file))
    identity = lambda ds: [(d["row"], d["col"], d["origin"], d["fold"]) for d in ds]
    if any(identity(ds) != identity(datasets[0]) for ds in datasets[1:]):
        raise ValueError("Cross-GCM cell or spatial-fold identity changed")
    folds = np.array([d["fold"] for d in datasets[0]])
    origins = np.array([d["origin"] for d in datasets[0]])
    mask = {"all": np.ones(95, dtype=bool), "NAM": origins == "NAM", "EUR": origins == "EUR"}
    result = {"schema": "ttf_Albano2025_three_GCM_residual_agreement_v01",
              "source_head": SOURCE_HEAD, "exploratory_after_frozen_climate_receipts": True,
              "biological_response_opened": False, "source_cells": 95,
              "fold_sizes": [int((folds == f).sum()) for f in range(10)], "metrics": {}}
    for feature, target in (("BIO1", "delta_bio1"), ("BIO12", "delta_bio12")):
        residuals = []
        replay = {}
        for (name, ds, receipt) in zip(MODELS, datasets, frozen):
            y = np.array([d[target] for d in ds])
            e = np.full(95, np.nan)
            for f in range(10):
                truth, prediction = rank_and_prediction(ds, f, target)
                if not np.array_equal(y[folds == f], truth):
                    raise ValueError("OOF truth identity changed")
                e[folds == f] = truth - prediction
            if not np.isfinite(e).all():
                raise ValueError("Incomplete OOF predictions")
            r2 = 1 - np.sum(e**2) / np.sum((y-y.mean())**2)
            sd = np.std(e, ddof=1)
            expected = receipt["climate_metrics"][feature]
            if not (np.isclose(r2, expected["blocked_OOF_R2"], rtol=0, atol=1e-9)
                    and np.isclose(sd, expected["blocked_OOF_residual_sd"], rtol=0, atol=1e-9)):
                raise ValueError("Frozen OOF receipt failed independent replay")
            replay[name] = {"r2": float(r2), "residual_sd": float(sd)}
            residuals.append(e)
        e = np.array(residuals)
        z = e.copy()
        for f in range(10):
            z[:, folds == f] -= z[:, folds == f].mean(axis=1, keepdims=True)
        result["metrics"][feature] = {
            "replay": replay,
            "unmodified_oof": {k: summarize(e, v) for k, v in mask.items()},
            "within_fold_centered_descriptive": {k: summarize(z, v) for k, v in mask.items()},
        }
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = json.dumps(evaluate(), indent=2, sort_keys=True) + "\n"
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(result, encoding="utf-8")
    print(result, end="")


if __name__ == "__main__":
    main()
