#!/usr/bin/env python
"""organage_run.py - thin CLI wrapper around the `organage` package.

Called by Main.R after QC passes. Inputs are CSVs written by R:
  --metadata  SampleId, Age, Sex_F
  --proteins  SampleId + one column per SeqId, raw ANML-normalized RFU

Outputs (in --outdir):
  <study>_organage_results_long.csv   minimal or full long format
  <study>_organage_organ_coverage.csv per-organ model-protein coverage
  <study>_organage_run_meta.json      run/software metadata

Exit code is non-zero on any failure so the R orchestrator can stop with a
clear message.
"""

import argparse
import json
import os
import sys
import traceback

import numpy as np
import pandas as pd


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--metadata", required=True)
    p.add_argument("--proteins", required=True)
    p.add_argument("--outdir", required=True)
    p.add_argument("--assay-version", required=True)
    p.add_argument("--output-mode", default="minimal", choices=["minimal", "full"])
    p.add_argument("--study-name", required=True)
    p.add_argument("--exclude-organ-prefix", action="append", default=[],
                   help="drop organs whose name starts with this prefix (repeatable)")
    return p.parse_args()


def write_coverage(oa, protein_columns, path, exclude_prefixes=None):
    exclude_prefixes = list(exclude_prefixes or [])
    cols = set(protein_columns)
    rows = []
    for organ, plist in oa.organ_plist_dict.items():
        missing = [p for p in plist if p not in cols]
        rows.append({
            "Organ": organ,
            "n_model_proteins": len(plist),
            "n_present": len(plist) - len(missing),
            "n_missing": len(missing),
            "status": "predictable" if len(missing) == 0 else "skipped_missing_proteins",
            "missing_proteins": ";".join(missing[:100]),
        })
    cov = pd.DataFrame(rows)
    suppressed = []
    if exclude_prefixes:
        mask = cov["Organ"].astype(str).str.startswith(tuple(exclude_prefixes))
        suppressed = sorted(cov.loc[mask, "Organ"].tolist())
        cov = cov.loc[~mask].copy()
    cov = cov.sort_values(["status", "Organ"]).reset_index(drop=True)
    cov.to_csv(path, index=False)
    return cov, suppressed


def main():
    args = parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    meta = pd.read_csv(args.metadata)
    prot = pd.read_csv(args.proteins, low_memory=False)

    if "SampleId" not in meta.columns:
        raise ValueError("metadata CSV must contain a SampleId column")
    if "SampleId" not in prot.columns:
        raise ValueError("proteins CSV must contain a SampleId column")

    meta = meta.set_index("SampleId")
    prot = prot.set_index("SampleId")

    if not {"Age", "Sex_F"}.issubset(meta.columns):
        raise ValueError("metadata must contain Age and Sex_F columns")

    common = meta.index.intersection(prot.index)
    dropped_samples = sorted(set(meta.index) - set(common))
    meta = meta.loc[common]
    prot = prot.loc[common]
    if len(common) == 0:
        raise ValueError("No overlapping samples between metadata and proteins")

    # Only Age/Sex_F are passed as metadata: organage's add_data() drops rows
    # with any NA across metadata + proteins.
    meta = meta[["Age", "Sex_F"]].astype({"Age": float, "Sex_F": int})

    if prot.isna().any().any():
        bad = prot.columns[prot.isna().any()].tolist()
        raise ValueError(
            "Protein matrix contains missing values in {} column(s); first: {}".format(
                len(bad), bad[:5]
            )
        )

    from organage import CreateOrganAgeObject

    oa = CreateOrganAgeObject()

    cov_path = os.path.join(
        args.outdir, "{}_organage_organ_coverage.csv".format(args.study_name)
    )
    coverage, suppressed = write_coverage(
        oa, prot.columns, cov_path, args.exclude_organ_prefix
    )
    predicted = coverage.loc[coverage.status == "predictable", "Organ"].tolist()
    skipped = coverage.loc[coverage.status != "predictable", "Organ"].tolist()

    meta_out = {
        "study_name": args.study_name,
        "assay_version": args.assay_version,
        "output_mode": args.output_mode,
        "n_samples_metadata": int(len(meta)),
        "n_samples_proteins": int(len(prot)),
        "n_samples_aligned": int(len(common)),
        "n_samples_dropped": dropped_samples,
        "n_proteins": int(prot.shape[1]),
        "organs_predictable": predicted,
        "organs_skipped": skipped,
        "organs_suppressed": suppressed,
        "software": {
            "python": sys.version,
            "pandas": pd.__version__,
            "numpy": np.__version__,
        },
    }
    try:
        import sklearn
        meta_out["software"]["scikit_learn"] = sklearn.__version__
    except Exception:
        pass
    try:
        import organage
        meta_out["software"]["organage"] = getattr(organage, "__version__", "unknown")
    except Exception:
        pass

    oa.add_data(meta, prot)
    oa.normalize(assay_version=args.assay_version)
    res = oa.estimate_organ_ages()

    if res is None or len(res) == 0:
        raise ValueError("organage produced no results")

    if args.exclude_organ_prefix:
        mask = res["Organ"].astype(str).str.startswith(tuple(args.exclude_organ_prefix))
        res = res.loc[~mask].copy()
        if len(res) == 0:
            raise ValueError(
                "all organage results were excluded by --exclude-organ-prefix"
            )

    res = res.reset_index()
    base = [c for c in ["SampleId", "Age", "Sex_F"] if c in res.columns]
    if args.output_mode == "full":
        wanted = base + ["Predicted_Age", "yhat_lowess", "AgeGap", "AgeGap_zscored", "Organ"]
    else:
        wanted = base + ["Predicted_Age", "Organ"]
    cols = [c for c in wanted if c in res.columns]
    out = res[cols].copy()

    long_path = os.path.join(
        args.outdir, "{}_organage_results_long.csv".format(args.study_name)
    )
    out.to_csv(long_path, index=False)

    meta_out["n_result_rows"] = int(len(out))
    meta_out["organs_in_results"] = sorted(out["Organ"].dropna().unique().tolist())
    meta_out["result_columns"] = cols

    meta_path = os.path.join(
        args.outdir, "{}_organage_run_meta.json".format(args.study_name)
    )
    with open(meta_path, "w") as fh:
        json.dump(meta_out, fh, indent=2)

    print("OrganAge complete: {} rows, {} organs".format(len(out), out["Organ"].nunique()))


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        traceback.print_exc()
        sys.stderr.write("\nOrganAge FAILED: {}\n".format(exc))
        sys.exit(1)
