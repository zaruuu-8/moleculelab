# MoleculeLab

**A scientifically honest QSAR workbench: how well do molecular fingerprints predict
biochemical EGFR inhibition on scaffolds a model has never seen?**

Retrospective prediction of small-molecule biochemical activity at human EGFR
(`CHEMBL203` / UniProt `P00533`), built from audited ChEMBL assay records with
scaffold-aware validation and an explicit, measured applicability domain.

> **Scope.** Independent educational portfolio project. A predicted pIC50 estimates one
> biochemical quantity in one assay format against one wild-type protein. It is **not**
> cellular potency, selectivity, permeability, safety, efficacy, or a recommendation to
> synthesise or use any compound. No generative design, no candidate ranking, no docking.
> Not affiliated with or endorsed by EMBL-EBI, ChEMBL, or any company or institution.

---

## The result

| | Scaffold split (headline) | Random split (contrast) | Median baseline |
|---|---|---|---|
| Test MAE (log₁₀) | **0.603** | 0.486 | 1.089 |
| Test RMSE (log₁₀) | 0.782 | — | 1.296 |
| Test R² | **0.617** | 0.714 | −0.052 |
| Spearman ρ | 0.782 | — | undefined |
| n | 725 | 724 | 725 |

Selected model: RandomForest (`max_features=0.1, min_samples_leaf=1, n_estimators=500`),
chosen from 17 configurations by scaffold-grouped 5-fold CV on the training split only.
95% CI from a bootstrap over scaffold groups: MAE 0.535–0.683, R² 0.529–0.687.

**The finding that matters is not the average.** Error rises monotonically with distance
from training chemistry:

| Novelty band (max Tanimoto to train) | n | Test MAE | Bias |
|---|---|---|---|
| near-duplicate (≥0.85) | 86 | 0.408 | +0.058 |
| close analogue (0.70–0.85) | 297 | 0.492 | −0.091 |
| related (0.55–0.70) | 215 | 0.660 | +0.081 |
| novel (0.40–0.55) | 87 | 0.828 | +0.334 |
| **very novel (<0.40)** | **40** | **1.053** | **+0.479** |

A ~4× difference in IC50 terms between the extremes, with a systematic bias toward
**over-predicting potency** on unfamiliar chemistry — the direction that would waste a
chemist's time. The model interpolates within known analogue series far better than it
extrapolates to new ones, and that gap is the actual scientific content of this project.

Conformal prediction intervals behave the same way, by construction:

| Band | n | Measured coverage (nominal 90%) |
|---|---|---|
| near-duplicate | 86 | 95.3% |
| close analogue | 297 | 93.9% |
| related | 215 | 87.9% |
| novel | 87 | 82.8% |
| very novel | 40 | **72.5%** |

Overall coverage is 89.8%, which looks fine and hides the failure. Split conformal
guarantees coverage only under exchangeability, and scaffold shift violates it — so the
interval is never displayed without its band.

---

## Why the data curation is the real work

The naive recipe — "fetch `standard_type=IC50`, `assay_type=B` for CHEMBL203" — returns
18,123 records and produces an incoherent dataset. Measured on the live API:

| Problem | Scale | Why it matters |
|---|---|---|
| **Mutant-variant assays** | 4,227 of 18,123 records (23.3%) | A compound potent on L858R or T790M can be weak on wild type. Pooling puts contradictory labels on one structure. |
| **Cell-based assays tagged "binding"** | 1,710 of 4,780 confidence-9 `assay_type=B` assays | Cellular IC50 convolves target inhibition with permeability, efflux and intracellular ATP — typically 10–100× the biochemical value. |
| **Homologous target assignment** | 729 assays at `confidence_score=8` | Measured against a *homologous* protein and attributed to human EGFR by inference. |
| **Censored values** | 5,598 records | ">10 µM" is a bound, not a measurement. Coercing it to 10,000 nM creates a false spike at the detection limit. |

`bao_format` and `confidence_score` live on the **assay** record, and the API refuses them
as activity filters:

```
GET /activity.json?...&bao_format=BAO_0000357
→ {"error_message": "The 'bao_format' field does not allow filtering."}
```

So eligibility cannot be expressed in one query. The pipeline downloads the assay table
separately and joins locally. The full audit with every measured count is in
[`docs/feasibility_audit.md`](docs/feasibility_audit.md); every choice and the alternative
rejected is in [`DECISIONS.md`](DECISIONS.md).

**Final funnel:** 18,123 activity records → 6,421 comparable measurements → 4,875 distinct
standardized structures → 4,831 compounds (44 excluded as discordant) across 1,840
Bemis–Murcko scaffolds.

## Screenshots

Captured from the running application at run `20261127T122115Z-2c2594b3`.

| | |
|---|---|
| ![Overview](docs/screenshots/01-overview-hero.jpg) | ![Pipeline Studio](docs/screenshots/02-pipeline-studio.jpg) |
| **Overview** — research question, headline result and the key limitation, all above the fold. | **Pipeline Studio** — the workflow graph; every count is read from the run manifest. |
| ![Model Arena](docs/screenshots/03-model-arena-evaluation.jpg) | ![Prediction Lab](docs/screenshots/04-prediction-analogues.jpg) |
| **Model Arena** — predicted vs measured coloured by novelty, with the conformal band and residual diagnostics. | **Prediction Lab** — nearest training analogues with real measured values; here they span 6.1–10.3 pIC50, an activity cliff. |

---

## Architecture

```
ChEMBL API ──> data/raw/*.json (+ SHA-256)      scripts/fetch.py
                    │
                    ├─ assay eligibility join    src/moleculelab/chembl.py
                    ├─ endpoint filtering        src/moleculelab/curate.py
                    ├─ RDKit standardization     src/moleculelab/curate.py
                    └─ median aggregation        src/moleculelab/curate.py
                    │
                    v
              data/curated/*.csv + FROZEN split_manifest.json
                    │
                    ├─ Morgan fingerprints       src/moleculelab/features.py
                    ├─ scaffold-group split      src/moleculelab/splits.py
                    ├─ grouped-CV selection      src/moleculelab/models.py
                    ├─ held-out evaluation       src/moleculelab/evaluate.py
                    └─ applicability domain      src/moleculelab/applicability.py
                    │
                    v
         artifacts/<run_id>/{model.pkl, predictions.csv, metrics.json, run_manifest.json}
                    │
         ┌──────────┴───────────┐
         v                      v
  app/public/data/*.json   FastAPI service        scripts/bundle.py · api/main.py
  (static dashboard)       (live inference)
```

The heavy science runs offline and is published as versioned JSON bundles with a manifest.
**The static frontend is a complete production architecture** — only the Prediction Lab
needs the backend, and it degrades to precomputed examples with an explicit notice rather
than pretending arbitrary input works.

---

## Quick start

Requires [uv](https://docs.astral.sh/uv/) and Node 20+. Tested on macOS Apple Silicon
(M-series, 16 GB) and Linux via CI. No GPU, no paid API, no Docker.

```bash
make setup     # locked Python env (3.12) + frontend deps
make all       # fetch -> curate -> train -> verify -> bundle -> test
make dev       # dashboard on http://localhost:5173
```

For live prediction, in a second shell:

```bash
make api       # FastAPI on http://localhost:8000
```

Individual stages:

| Command | What it does | Runtime |
|---|---|---|
| `make fetch` | Download ChEMBL snapshots, record SHA-256 | ~2 min (network) |
| `make curate` | Curate, standardize, aggregate, **freeze splits** | ~1 min |
| `make train` | Grouped-CV selection, fit, evaluate once | ~8 min |
| `make verify` | Independent re-audit of rows and metrics | ~1 min (network) |
| `make bundle` | Publish dashboard JSON bundles | ~30 s |
| `make test` | Python suite + frontend typecheck | ~15 s |

---

## Verification

`make verify` deliberately does **not** import the training code it checks. It re-reads the
exported CSVs and recomputes everything from scratch, so one bug cannot hide behind itself.

1. **Live source audit.** Ten randomly chosen curated compounds have their source activity
   records re-fetched from the ChEMBL API, their labels re-derived and their structures
   re-standardized. All 10 matched to 4 decimal places.
2. **Independent metric recomputation.** Every reported MAE, RMSE and R² is recomputed from
   `predictions.csv` with plain NumPy arithmetic. All matched.
3. **Split integrity.** Compound, scaffold *and* InChIKey overlap between all split pairs
   re-derived from the exported CSV: all zero.
4. **Selection hygiene.** Confirms the dummy was never selected and that selection used
   grouped CV on the training split only.
5. **Run-id consistency.** Confirms the metrics, manifest, artifacts and frozen splits all
   refer to one run.

The test suite (`make test`) covers the assertions the brief requires: pIC50 conversion
(1 nM → 9, 1000 nM → 6), invalid and censored values, SMILES parsing and canonicalization,
duplicate representation handling (salts, tautomeric spellings, enantiomer separation),
deterministic fingerprints, scaffold extraction including the acyclic case, absence of
parent/scaffold overlap, proof that no preprocessing is fitted on held-out data, and API
behaviour for valid, invalid, oversize, out-of-domain, rate-limited and model-unavailable
inputs.

A negative control is included: a deliberately broken split must raise `LeakageError`,
so the leakage detector is proven to actually fire.

---

## Repository layout

```
src/moleculelab/     scientific core (pure, typed, tested)
  config.py          every scientific constant in one place
  chembl.py          paginated API client, caching, assay eligibility
  curate.py          pIC50 conversion, standardization, aggregation
  features.py        Morgan fingerprints, Bemis-Murcko scaffolds, Tanimoto
  splits.py          scaffold grouping, grouped CV, leakage assertions
  models.py          estimator zoo, grouped-CV selection
  evaluate.py        metrics, group bootstrap, novelty-binned error
  applicability.py   domain assessment, nearest analogs, conformal intervals
  provenance.py      run manifests, content hashes, strict JSON
scripts/             fetch · curate_dataset · train · verify · bundle
api/main.py          FastAPI prediction service
app/                 React + TypeScript + Vite dashboard
tests/               176 tests
artifacts/           versioned run outputs + manifest.json
data/                raw snapshots (gitignored) + curated CSVs
docs/                feasibility audit
reports/             scientific report, verification record
```

---

## Reproducibility

Every run is identified by a `run_id` that encodes both the timestamp and a digest of the
configuration, so two runs with different filters can never collide and a stale bundle
cannot be mistaken for a current one. Each run records tool versions, platform, git commit
and dirty state, the SHA-256 of every input snapshot and output artifact, and the exact
filters used.

Determinism is tested, not assumed: one identical standardized SMILES yields the same
prediction to within 1e-9, and the training script fails if that check does not pass.

Raw ChEMBL snapshots are **not** redistributed here. ChEMBL data is licensed CC BY-SA 3.0,
and the responsible thing for a third-party project is to ship the retrieval script and the
content hashes rather than a copy of someone else's database. `make fetch` regenerates the
exact snapshots; the recorded digests let you confirm you obtained the same bytes.

---

## Known limitations

These are design decisions with consequences, not bugs. Each is argued in `DECISIONS.md`.

- **Censored measurements are discarded, not modelled.** Because censoring happens almost
  exclusively at the weak end, the dataset is enriched for measurable, more potent
  chemistry. The model is therefore better calibrated on actives than on inactives and
  **must not be used to reject weak compounds.** Tobit / censored regression is the correct
  treatment and is listed as a next step rather than hand-waved.
- **Conformal coverage degrades under scaffold shift** (72.5% vs 90% nominal on the most
  novel band). Reported per band rather than as one reassuring global number.
- **Tautomers are not canonicalized.** RDKit's canonicalization is slow and can select a
  form differing from the one assayed; the marginal benefit over grouping by standardized
  parent was judged smaller than the risk. Effect unquantified.
- **`BAO_0000019` ("assay format" unspecified, 617 assays) is excluded** for safety. Some
  may be legitimate biochemical assays, so the dataset is conservative rather than maximal.
- **Inter-laboratory variability remains** after matching assay format, target confidence
  and mutation status. The replicate-spread distribution is an approximate floor on
  achievable accuracy — no model can be more accurate than its labels.
- **Single target, single endpoint.** Nothing here demonstrates that the novelty–error
  relationship transfers to other targets.

---

## Next steps

1. Censored (Tobit) regression to use the `>`/`<` measurements instead of discarding them.
2. A temporal split on publication year, as a second and arguably more realistic
   generalisation test — `document_year` is already captured in the curated data.
3. Aggregate SHAP or substructure attribution, interpreted non-causally, to characterise
   which substructure classes drive the largest errors.
4. A second, independently scoped target to test whether the novelty–error relationship
   transfers.

---

## Sources and licences

- **ChEMBL 37** (released 2026-05-01), retrieved via
  <https://www.ebi.ac.uk/chembl/api/data/>. Data licensed **CC BY-SA 3.0**.
  Zdrazil B, et al. *The ChEMBL Database in 2023: a drug discovery platform spanning
  multiple bioactivity data types and time periods.* Nucleic Acids Res. 2024;52(D1):D1180–D1192.
- **Target:** [CHEMBL203](https://www.ebi.ac.uk/chembl/target_report_card/CHEMBL203/) ·
  [UniProt P00533](https://www.uniprot.org/uniprotkb/P00533)
- **RDKit** (BSD) — parsing, standardization, fingerprints, scaffolds, depictions
- **scikit-learn** (BSD) — estimators, pipelines, grouped cross-validation
- [ChEMBL web-service documentation](https://chembl.gitbook.io/chembl-interface-documentation/web-services/chembl-data-web-services)
- [scikit-learn cross-validation guide](https://scikit-learn.org/stable/modules/cross_validation.html)

Code in this repository is licensed under the MIT Licence (see `LICENSE`). The code licence
does **not** cover the ChEMBL data, which retains its own CC BY-SA 3.0 terms.

---

## Attribution

Built by the repository owner as an independent learning project, with AI assistance
(Claude) used for implementation, code review and documentation drafting. The scientific
decisions recorded in `DECISIONS.md` are the owner's to understand, defend and revise —
see [`docs/interview_guide.md`](docs/interview_guide.md) for the reasoning behind each one.
