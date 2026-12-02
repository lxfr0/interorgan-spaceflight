"""Discovery Project reframing -- Phase 5: MOFA+ latent factor discovery.

Runs real MOFA+ (mofapy2, installed this session) rather than plain PCA,
using a multi-view-aware MOFA+ model (each tissue is
its own "view" with its own noise model and feature scale), which
respects this dataset's block structure better than PCA on a naively
concatenated matrix. Small number of factors (5) requested given n=24
mice, consistent with this project's stance against flexible/many-factor
models at this sample size; MOFA+'s own ARD (automatic relevance
determination) priors on factors and weights provide additional
built-in regularization PCA doesn't have.

Input: the QC-corrected 6-tissue matrix (Experiment 6/7), not the raw
one -- this project's own evidence says the QC-corrected version is the
more defensible current best estimate of the true signal (see
PROJECT_PROTOCOL.md's addendum on QC-aware residualization).

Six tissues = six MOFA "views" (Spleen, Cerebrum, Liver, Temporal Bone,
BAT, White adipose), one group (all 24 mice), 34 features (programs)
per view.
"""

__author__ = "Alexander Rahman"

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import json
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from mofapy2.run.entry_point import entry_point

from discovery.state_experiment2_discovery import PRIMARY_TISSUE_PREFIXES
from discovery.state_experiment6_qc_residualization import residualize_on_qc

OUT_DIR = Path("results/state_matrix")
MOFA_OUTFILE = OUT_DIR / "mofa_model.hdf5"
N_FACTORS = 5
SECONDARY_ATLAS_CONFIG = Path("config/secondary_atlas.json")


def build_views(wide: pd.DataFrame) -> tuple[list, list[str], list[str], dict[str, list[str]]]:
    """Returns (data_for_mofa, view_names, sample_names, feature_names_by_view)."""
    view_names = PRIMARY_TISSUE_PREFIXES
    sample_names = wide.index.tolist()
    data = []
    feature_names_by_view = {}
    for view in view_names:
        cols = [c for c in wide.columns if c.startswith(view + "::")]
        feature_names_by_view[view] = cols  # keep tissue prefix: MOFA requires globally unique feature names
        data.append([wide.loc[sample_names, cols].values])  # single group
    return data, view_names, sample_names, feature_names_by_view


def run_mofa(seed: int = 42) -> dict:
    wide, labels = residualize_on_qc()
    data, view_names, sample_names, feature_names_by_view = build_views(wide)

    ep = entry_point()
    ep.set_data_options(scale_views=True, center_groups=True)
    ep.set_data_matrix(
        data,
        views_names=view_names,
        groups_names=["all_mice"],
        samples_names=[sample_names],
        features_names=[feature_names_by_view[v] for v in view_names],
    )
    ep.set_model_options(factors=N_FACTORS, ard_weights=True, spikeslab_weights=True)
    ep.set_train_options(iter=1000, convergence_mode="fast", seed=seed, quiet=True, verbose=False)
    ep.build()
    ep.run()

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    ep.save(outfile=str(MOFA_OUTFILE), save_data=False)

    return extract_mofa_results(labels)


def extract_mofa_results(labels: pd.DataFrame) -> dict:
    with h5py.File(MOFA_OUTFILE, "r") as f:
        z = f["expectations"]["Z"]["all_mice"][()].T  # samples x factors
        sample_names = [s.decode() if isinstance(s, bytes) else s for s in f["samples"]["all_mice"][()]]
        view_names = [v.decode() if isinstance(v, bytes) else v for v in f["views"]["views"][()]]
        weights = {}
        feature_names = {}
        for view in view_names:
            weights[view] = f["expectations"]["W"][view][()].T  # features x factors
            feature_names[view] = [ff.decode() if isinstance(ff, bytes) else ff for ff in f["features"][view][()]]

    n_factors = z.shape[1]
    factor_cols = [f"Factor{i+1}" for i in range(n_factors)]
    scores = pd.DataFrame(z, index=sample_names, columns=factor_cols).loc[labels.index]

    all_loadings = []
    for view in view_names:
        w = pd.DataFrame(weights[view], index=feature_names[view], columns=factor_cols)
        w["tissue"] = view
        all_loadings.append(w)
    loadings = pd.concat(all_loadings)

    scores.join(labels).to_csv(OUT_DIR / "experiment8_mofa_factor_scores.csv")
    loadings.to_csv(OUT_DIR / "experiment8_mofa_loadings.csv")

    return {"scores": scores, "loadings": loadings, "labels": labels}


if __name__ == "__main__":
    run_mofa()
