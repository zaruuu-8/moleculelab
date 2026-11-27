#!/usr/bin/env python3
"""Curate the raw snapshots into a modelling dataset with frozen splits.

Reads   data/raw/{assays,activities}_<TARGET>.json
Writes  data/curated/records.csv          one row per surviving measurement
        data/curated/compounds.csv        one row per structure (the dataset)
        data/curated/discordant.csv       excluded by the discordance rule
        data/curated/exclusion_funnel.json
        data/curated/split_manifest.json  FROZEN before any modelling
        data/curated/curation_report.json

Usage:
    uv run python scripts/curate_dataset.py
"""

from __future__ import annotations

import csv
import json
import sys
from dataclasses import asdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from moleculelab import config, features, splits  # noqa: E402
from moleculelab.chembl import read_snapshot  # noqa: E402
from moleculelab.curate import (  # noqa: E402
    ExclusionFunnel,
    aggregate_replicates,
    build_assay_eligibility,
    compute_descriptors,
    curate_records,
)
from moleculelab.provenance import dump_strict_json, new_run_manifest  # noqa: E402

RAW_DIR = ROOT / "data" / "raw"
OUT_DIR = ROOT / "data" / "curated"


def write_csv(path: Path, rows: list[dict], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def main() -> int:
    target = config.TARGET_CHEMBL_ID
    print(f"Curating {target} ...\n")

    retrieval = json.loads((RAW_DIR / "retrieval.json").read_text())
    assay_snapshot = read_snapshot(RAW_DIR / f"assays_{target}.json")
    activity_snapshot = read_snapshot(RAW_DIR / f"activities_{target}.json")

    manifest = new_run_manifest()
    manifest.inputs = {
        "chembl_release": retrieval["chembl_release"],
        "chembl_release_date": retrieval["chembl_release_date"],
        "retrieved_utc": retrieval["retrieved_utc"],
        "assay_snapshot": retrieval["snapshots"]["assays"],
        "activity_snapshot": retrieval["snapshots"]["activities"],
        "target": retrieval["target"],
    }
    print(f"Run ID: {manifest.run_id}")
    print(f"ChEMBL {retrieval['chembl_release']} ({retrieval['chembl_release_date']})\n")

    # -- assay eligibility -------------------------------------------------
    eligible_ids, assay_reasons, reject_counts = build_assay_eligibility(
        assay_snapshot["records"]
    )
    print(f"Assays: {len(assay_snapshot['records'])} total, {len(eligible_ids)} eligible")
    for reason, count in sorted(reject_counts.items(), key=lambda kv: -kv[1]):
        print(f"  rejected {count:>5}  {reason}")
    manifest.record_stage(
        "assay_eligibility",
        assays_total=len(assay_snapshot["records"]),
        assays_eligible=len(eligible_ids),
        rejection_counts=reject_counts,
    )

    # -- record curation ---------------------------------------------------
    funnel = ExclusionFunnel()
    records, curation_stats = curate_records(
        activity_snapshot["records"], eligible_ids, assay_reasons, funnel
    )
    print(f"\nRecords: {len(activity_snapshot['records'])} -> {len(records)} curated")
    crosscheck = curation_stats["pchembl_crosscheck"]
    print(
        f"  pIC50 cross-check vs ChEMBL pchembl_value: max |diff| = "
        f"{crosscheck['max_abs_difference']} over {crosscheck['records_compared']} records "
        f"({'OK' if crosscheck['within_tolerance'] else 'EXCEEDS TOLERANCE'})"
    )
    if not crosscheck["within_tolerance"]:
        print(
            "ERROR: our pIC50 conversion disagrees with ChEMBL beyond rounding. "
            "Investigate before proceeding.",
            file=sys.stderr,
        )
        return 1

    if not records:
        print("ERROR: no records survived curation.", file=sys.stderr)
        return 1

    # -- replicate aggregation --------------------------------------------
    compounds, discordant, agg_stats = aggregate_replicates(records, funnel)
    print(
        f"\nCompounds: {agg_stats['distinct_structures']} distinct structures from "
        f"{agg_stats['total_measurements']} measurements"
    )
    print(f"  with replicates: {agg_stats['compounds_with_replicates']}")
    print(
        f"  median replicate range: {agg_stats['median_replicate_range_log_units']} log units"
    )
    print(
        f"  discordant (> {config.DISCORDANCE_LOG_THRESHOLD} log range), excluded: "
        f"{len(discordant)}"
    )
    print(f"  primary dataset: {len(compounds)} compounds")

    # -- scaffolds ---------------------------------------------------------
    smiles_list = [c.standardized_smiles for c in compounds]
    assignments = features.assign_scaffolds(smiles_list)
    scaffolds = [a.scaffold for a in assignments]
    n_scaffolds = len(set(scaffolds))
    n_acyclic = sum(1 for a in assignments if a.is_acyclic)
    print(f"\nScaffolds: {n_scaffolds} distinct Bemis-Murcko scaffolds")
    print(f"  acyclic (no ring system, pooled as one group): {n_acyclic}")
    top = sorted(
        {s: scaffolds.count(s) for s in set(scaffolds)}.items(), key=lambda kv: -kv[1]
    )[:5]
    for scaffold, count in top:
        print(f"  {count:>5} compounds  {scaffold[:70]}")

    # -- splits (frozen before any modelling) ------------------------------
    scaffold_split = splits.scaffold_group_split(smiles_list, scaffolds)
    rand_split = splits.random_split(smiles_list, scaffolds)
    print(f"\nScaffold-group split ({scaffold_split.strategy}):")
    for name in ("train", "valid", "test"):
        n = scaffold_split.counts.get(name, 0)
        pct = 100 * n / len(compounds)
        print(
            f"  {name:<6} {n:>5} compounds ({pct:4.1f}%)  "
            f"{scaffold_split.scaffold_counts.get(name, 0):>4} scaffolds"
        )
    audit = splits.assert_no_leakage(scaffold_split)
    print(f"  leakage audit: compound overlap = {audit['compound_overlap']}, "
          f"scaffold overlap = {audit['scaffold_overlap_by_pair']}")

    manifest.record_stage(
        "curation",
        exclusion_funnel=funnel.to_list(),
        pchembl_crosscheck=crosscheck,
        measurements_curated=len(records),
        aggregation=agg_stats,
    )
    manifest.record_stage(
        "scaffolds",
        n_distinct_scaffolds=n_scaffolds,
        n_acyclic=n_acyclic,
        largest_scaffold_groups=[{"scaffold": s, "n": c} for s, c in top],
    )
    manifest.record_stage(
        "splits",
        scaffold_split={k: v for k, v in scaffold_split.to_dict().items()
                        if k not in ("assignment", "scaffold_of")},
        random_split_for_contrast={k: v for k, v in rand_split.to_dict().items()
                                   if k not in ("assignment", "scaffold_of")},
        leakage_audit=audit,
    )

    # -- write outputs -----------------------------------------------------
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    record_rows = [asdict(r) for r in records]
    write_csv(OUT_DIR / "records.csv", record_rows, list(record_rows[0].keys()))

    scaffold_by_smiles = {a.smiles: a for a in assignments}
    compound_rows = []
    for compound in compounds:
        row = asdict(compound)
        row["molecule_chembl_ids"] = ";".join(compound.molecule_chembl_ids)
        row["activity_ids"] = ";".join(str(i) for i in compound.activity_ids)
        row["assay_chembl_ids"] = ";".join(compound.assay_chembl_ids)
        row["document_chembl_ids"] = ";".join(compound.document_chembl_ids)
        assignment = scaffold_by_smiles[compound.standardized_smiles]
        row["scaffold"] = assignment.scaffold
        row["generic_scaffold"] = assignment.generic_scaffold
        row["is_acyclic"] = assignment.is_acyclic
        row["split"] = scaffold_split.assignment[compound.standardized_smiles]
        row["random_split"] = rand_split.assignment[compound.standardized_smiles]
        row.update(
            compute_descriptors(features.mol_from_smiles(compound.standardized_smiles))
        )
        compound_rows.append(row)
    write_csv(OUT_DIR / "compounds.csv", compound_rows, list(compound_rows[0].keys()))

    if discordant:
        disc_rows = []
        for compound in discordant:
            row = asdict(compound)
            row["molecule_chembl_ids"] = ";".join(compound.molecule_chembl_ids)
            row["activity_ids"] = ";".join(str(i) for i in compound.activity_ids)
            row["assay_chembl_ids"] = ";".join(compound.assay_chembl_ids)
            row["document_chembl_ids"] = ";".join(compound.document_chembl_ids)
            disc_rows.append(row)
        write_csv(OUT_DIR / "discordant.csv", disc_rows, list(disc_rows[0].keys()))

    (OUT_DIR / "exclusion_funnel.json").write_text(
        dump_strict_json(funnel.to_list()) + "\n"
    )
    (OUT_DIR / "split_manifest.json").write_text(
        dump_strict_json(
            {
                "run_id": manifest.run_id,
                "frozen_utc": manifest.created_utc,
                "note": "FROZEN before model selection. Do not regenerate after training.",
                "scaffold_split": scaffold_split.to_dict(),
                "random_split_for_contrast": rand_split.to_dict(),
                "leakage_audit": audit,
            }
        )
        + "\n"
    )

    for name in ("records.csv", "compounds.csv", "exclusion_funnel.json", "split_manifest.json"):
        path = OUT_DIR / name
        if path.exists():
            manifest.record_output(name, path)

    (OUT_DIR / "curation_report.json").write_text(
        dump_strict_json(manifest.to_dict()) + "\n"
    )
    print(f"\nWrote curated dataset to {OUT_DIR}")
    print(f"Run ID {manifest.run_id} — splits are now frozen.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
