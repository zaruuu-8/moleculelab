# Data directory

## What is and is not in version control

| Path | Tracked? | Why |
|---|---|---|
| `raw/retrieval.json` | **yes** | Retrieval record: release, date, filters, counts, SHA-256 digests, identity checks. Small, and it is the audit trail. |
| `raw/assays_CHEMBL203.json` | no | ChEMBL snapshot (~20 MB). Not redistributed — see licensing below. |
| `raw/activities_CHEMBL203.json` | no | ChEMBL snapshot (~45 MB). Not redistributed. |
| `curated/*.csv` | **yes** | Derived dataset. Small, and reviewing the project requires seeing it. |
| `curated/split_manifest.json` | **yes** | The frozen split. Must be tracked, or the evaluation is not reproducible. |
| `curated/curation_report.json` | **yes** | Run manifest for the curation stage. |
| `curated/exclusion_funnel.json` | **yes** | Every exclusion with its measured count. |

## Licensing

Bioactivity data is from **ChEMBL**, licensed **CC BY-SA 3.0** by EMBL-EBI.

Raw snapshots are deliberately not redistributed in this repository. For a third-party
educational project the responsible approach is to ship the retrieval script and the
content hashes rather than a copy of someone else's database, so that anyone obtaining the
data does so from the source under its own terms.

Run `make fetch` to regenerate the exact snapshots. `raw/retrieval.json` records the
SHA-256 of each file, so you can confirm you obtained the same bytes.

The curated CSVs in `curated/` are a derived work of CC BY-SA 3.0 data and inherit those
terms — attribution to ChEMBL and share-alike. They are **not** covered by this
repository's MIT code licence.

Citation:

> Zdrazil B, Felix E, Hunter F, et al. The ChEMBL Database in 2023: a drug discovery
> platform spanning multiple bioactivity data types and time periods.
> *Nucleic Acids Research* 2024;52(D1):D1180–D1192. doi:10.1093/nar/gkad1004

## Provenance chain

```
ChEMBL API  ──fetch.py──>  raw/*.json  +  raw/retrieval.json (SHA-256)
                                │
                                └──curate_dataset.py──>  curated/*.csv
                                                         curated/split_manifest.json  [FROZEN]
                                                         curated/curation_report.json
```

Curation is a pure function of (snapshot bytes, config). Both are hashed, so the curated
output is attributable to an exact input and an exact configuration.

## Files in `curated/`

### `compounds.csv` — the modelling dataset

One row per standardized structure, with its aggregated label, split assignment, scaffold
and descriptors. This is the file the model is trained on. Full column documentation is in
the data dictionary in `reports/report.md`.

The grouping key is `standardized_smiles`, **not** `molecule_chembl_id`: one parent
compound is registered under several ChEMBL IDs as different salts and separate
depositions, so grouping on the ID would leave duplicates free to straddle the train/test
boundary.

### `records.csv` — the measurement-level data

One row per surviving activity measurement, before replicate aggregation. Each row keeps
`activity_id`, `assay_chembl_id` and `document_chembl_id`, so any label in `compounds.csv`
can be traced back to the exact source records that produced it. This is what
`scripts/verify.py` uses when it re-fetches rows from the live API to re-derive their
labels independently.

**Records and compounds are different counts** and are always reported separately. Quoting
the record count as a dataset size overstates it by roughly a third here.

### `discordant.csv` — the excluded compounds

Compounds whose replicate measurements disagreed by more than the pre-specified 1.5 log
unit threshold. Kept rather than deleted so the exclusion can be audited and a sensitivity
analysis is possible.

### `split_manifest.json` — the frozen split

Per-compound split assignment, scaffold assignment, realised counts, and the overlap audit.
Written **before** any model is fitted.

Do not regenerate this after training. If you do, the test split is no longer untouched,
and any metric computed against it is no longer a held-out estimate. The file carries a
note saying so, and the training script records its SHA-256 so a mismatch is detectable.

### `exclusion_funnel.json` — what was removed and why

Every filtering step in the order applied, with kept and dropped counts and a plain-language
reason. A curated dataset is judged largely by what its author chose to remove, so this is
treated as a first-class scientific artifact rather than debug output.
