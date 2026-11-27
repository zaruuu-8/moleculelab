# PLAN.md — MoleculeLab

Retrospective QSAR workbench for small-molecule inhibition of human EGFR, built from
ChEMBL assay records with scaffold-aware validation.

Status legend: `[ ]` todo · `[~]` in progress · `[x]` done

---

## Milestone A — Target & data feasibility audit

**Goal:** prove, with real API responses, that a defensible single-endpoint dataset exists
before any modelling code is written.

- [x] A1 Verify ChEMBL API reachable; record release version and date.
- [x] A2 Verify `CHEMBL203` is human, `SINGLE PROTEIN`, UniProt `P00533`.
- [x] A3 Verify `confidence_score` semantics empirically (not from memory).
- [x] A4 Measure the filter funnel on live data; confirm sufficient rows survive.
- [x] A5 Quantify mutant-variant and cell-based contamination.
- [x] A6 Decide and document the endpoint definition (see `DECISIONS.md` D1–D6).

**Acceptance criteria (all met, see `docs/feasibility_audit.md`):**
- Target identity confirmed against both ChEMBL and UniProt accession.
- ≥1,500 usable records and ≥800 distinct compounds projected after curation.
- Every exclusion rule justified by a measured count, not an assumption.

---

## Milestone B — Curated dataset, splits, validated model

- [x] B1 `chembl.py`: paginated, cached, retrying API client; persist raw snapshot + SHA-256.
- [x] B2 `curate.py`: assay-level eligibility join, endpoint filtering, pIC50 conversion.
- [x] B3 `curate.py`: RDKit standardization (salt stripping, charge, explicit decisions).
- [x] B4 `curate.py`: parent-identity grouping, median aggregation, discordance rule.
- [x] B5 `features.py`: Morgan r=2/2048 fingerprints, descriptors, Bemis–Murcko scaffolds.
- [x] B6 `splits.py`: scaffold-group 70/15/15 split, frozen manifest, overlap assertions.
- [x] B7 `models.py` + `evaluate.py`: dummy/Ridge/kNN/RandomForest/HistGB, grouped CV.
- [x] B8 `applicability.py`: max-Tanimoto novelty bins, nearest analogs, conformal intervals.
- [x] B9 Held-out evaluation; metrics computed independently from exported predictions.

**Acceptance criteria:**
- Zero standardized-parent overlap and zero scaffold overlap across splits (asserted in code
  *and* re-tested in `tests/test_splits.py`).
- No preprocessing fitted outside training folds (`tests/test_leakage.py`).
- Selected model beats the median dummy baseline on the untouched test set, or the negative
  result is reported as such.
- Every metric in the UI traceable to one `run_id`.

---

## Milestone C — Artifacts, API, snapshot dashboard

- [x] C1 `provenance.py`: run manifest, tool versions, data hashes, schema version.
- [x] C2 `scripts/bundle.py`: compact JSON bundles for the frontend + `artifacts/manifest.json`.
- [x] C3 `api/main.py`: FastAPI prediction service, typed IO, bounds, rate limit, caching.
- [x] C4 Frontend data layer reads real bundles; no hard-coded numbers anywhere.

**Acceptance criteria:**
- `GET /api/health` reports the loaded `run_id`; it matches the bundle the UI displays.
- Identical standardized SMILES ⇒ identical prediction within 1e-9.
- Oversize/invalid/unsupported input returns a typed error, never a stack trace.

---

## Milestone D — Interface, verification, deployment

- [x] D1 Pipeline Studio: SVG graph driven by the run manifest, expandable nodes.
- [x] D2 Dataset Explorer: record table, exclusion funnel, pIC50 distribution, RDKit depictions.
- [x] D3 Model Arena: validation vs test views, scatter, residuals, novelty-binned error.
- [x] D4 Prediction Lab: live inference, nearest analogs, novelty warning.
- [x] D5 Evidence & Export: manifest, predictions, metrics, model card downloads.
- [x] D6 Accessibility pass; 1440 px and 390 px layouts; linear pipeline alternative.
- [x] D7 Test suite green; production build; browser-verified core flows.

**Acceptance criteria:**
- Research question, dataset size, headline metric and key limitation legible in ≤10 s.
- A reviewer reaches a real result in ≤2 clicks.
- Every chart has axis labels, units, n, and a caption naming its source artifact.
- Keyboard navigation reaches every interactive node; reduced-motion respected.

---

## Explicitly out of scope

Generative design, candidate ranking or optimisation, docking, structure prediction,
selectivity/ADMET/toxicity prediction, any clinical or dosing interpretation.
