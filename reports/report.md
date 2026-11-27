# Predicting biochemical EGFR inhibition from molecular fingerprints

**A retrospective QSAR study with scaffold-aware validation and a measured applicability domain.**

- Training run: `20261127T122115Z-2c2594b3`
- Curation run: `20261127T122049Z-2c2594b3`
- Generated: 2026-11-27T12:21:15Z
- Git commit: `not recorded` (working tree dirty)

> Independent educational project. A predicted pIC50 estimates one biochemical quantity in one assay format against one wild-type protein. It is not cellular potency, selectivity, permeability, safety, efficacy, or a recommendation to synthesise or use any compound.

---

## Abstract

Molecular fingerprints are the standard baseline representation for small-molecule activity prediction, but their reported accuracy depends heavily on how the evaluation is split. We assembled 6,421 comparable biochemical IC50 measurements for human EGFR (CHEMBL203 / P00533) from 18,123 ChEMBL activity records, requiring exact equality, nanomolar units, a direct single-protein target assignment, a biochemical assay format and wild-type protein. After RDKit standardization and median aggregation of replicates this yielded 4,831 compounds across 1,840 Bemis–Murcko scaffolds. Whole scaffold groups were assigned to a 70/15/15 split with zero overlap, frozen before any modelling. A random forest selected by scaffold-grouped cross-validation achieved a held-out test MAE of 0.603 log units (95% CI 0.535–0.683, bootstrap over 275 scaffold groups), R² 0.617 and Spearman ρ 0.782 on 725 compounds, against 1.089 for a median baseline. The headline average hides the principal finding: test error rises monotonically with distance from training chemistry, from 0.41 log units on near-duplicate compounds (n=86) to 1.05 on genuinely novel scaffolds (n=40), with a bias of 0.48 toward over-predicting potency. Conformal prediction intervals degrade in step, from 95.3% to 72.5% measured coverage against a 90% nominal target, which is the expected consequence of scaffold shift breaking exchangeability. An otherwise identical random split would have reported MAE 0.486 and R² 0.714.

## 1. Question

How well can molecular fingerprints predict measured biochemical activity for a defined protein target on chemically distinct scaffolds — that is, on chemistry the model has not seen?

The question is deliberately narrow. A single, well-defined endpoint at a single well-characterised target is the only setting in which a performance number means anything concrete, and the scaffold-split framing is the one that corresponds to the decision a medicinal chemist actually faces: not "can you interpolate within a series we have already explored?" but "does this hold on a series we have not?"

## 2. Data

**Source.** ChEMBL_37, released 2026-05-01, retrieved 2026-11-27T00:31:18Z from `https://www.ebi.ac.uk/chembl/api/data`. Licensed CC BY-SA 3.0.

**Target identity, verified against the live API rather than assumed:**

| Field | Value |
|---|---|
| `target_chembl_id` | CHEMBL203 |
| `pref_name` | Epidermal growth factor receptor |
| `target_type` | SINGLE PROTEIN |
| `organism` | Homo sapiens |
| UniProt accession | P00533 |

- PASS — target_type is SINGLE PROTEIN
- PASS — organism is Homo sapiens
- PASS — UniProt P00533 present

**Endpoint definition.** Exact biochemical IC50 in nM against wild-type protein. Concretely, a record is used only if every one of the following holds:

| Requirement | Value | Why |
|---|---|---|
| `standard_type` | `IC50` | Never pooled with Ki, Kd or EC50; these are different quantities and are convertible only with assay parameters ChEMBL does not record. |
| `standard_relation` | `=` | Censored values bound the result rather than measuring it. |
| `standard_units` | `nM` | Single unit system; value must be finite and positive. |
| `confidence_score` | `9` | *Direct* single protein assignment. Score 8 is a *homologous* protein attributed by inference. |
| `relationship_type` | `D` | Direct, not inferred. |
| `bao_format` | `BAO_0000357` | Single protein format, i.e. biochemical rather than cell-based. |
| `assay_type` | `B` | Binding. |
| mutation annotation | absent | Mutant EGFR is a different biological question. |
| `data_validity_comment` | null | Excludes ChEMBL's own data-quality flags. |

### 2.1 Two-stage retrieval

`bao_format` and `confidence_score` live on the assay record, and the API rejects them as activity filters:

```
GET /activity.json?...&bao_format=BAO_0000357
→ {"error_message": "The 'bao_format' field does not allow filtering."}
```

Eligibility therefore cannot be expressed in one query. The pipeline downloads all 5,966 assays for the target, keeps the 1,478 that measure the defined endpoint, and inner-joins on `assay_chembl_id`. Rejections:

| Reason | Assays rejected |
|---|---|
| non-biochemical assay format | 2,762 |
| mutant protein variant | 967 |
| not a direct target assignment | 729 |
| not a binding assay | 30 |

This step is the single most consequential piece of curation in the project. A pipeline that filters on `assay_type=B` alone silently keeps cell-based measurements, whose IC50 is typically 10–100× the biochemical value because it convolves target inhibition with permeability, efflux and intracellular ATP concentration.

### 2.2 Exclusion funnel

| # | Step | Kept | Dropped | Reason |
|---|---|---|---|---|
| 1 | ChEMBL activity snapshot | 18,123 | — | records returned by the server-side activity filters |
| 2 | Eligible assay join | 6,430 | 11,693 | assay must be confidence_score=9 (direct), relationship D, assay_type B and bao_format BAO_0000357 (single protein / biochemical) |
| 3 | Wild-type only | 6,430 | — | activity records annotated with a mutation (e.g. T790M, L858R) are a different biological endpoint |
| 4 | Exact measurements only | 6,430 | — | censored values (>, <, >=) bound the result but do not measure it; coercing them biases labels |
| 5 | Valid positive nM value | 6,430 | — | value must be a finite positive number reported in nM |
| 6 | pIC50 within physical range | 6,430 | — | pIC50 must lie in [0.0, 12.0] |
| 7 | RDKit standardization | 6,421 | 9 | parse, clean, strip salts, neutralise, whitelist elements; stereochemistry retained |
| 8 | Replicate aggregation (median per structure) | 4,875 | — | 6421 measurements grouped by standardized canonical SMILES into 4875 distinct structures (records != compounds) |
| 9 | Discordance filter | 4,831 | 44 | compounds whose replicate pIC50 range exceeds 1.5 log units are not measuring one quantity; excluded from the primary set, retained for sensitivity analysis |

### 2.3 Structure curation and replicate aggregation

Each SMILES is parsed and sanitized, cleaned with RDKit's standardizer, reduced to its largest organic fragment (counter-ions are not the pharmacophore), neutralised, element-whitelisted, and canonicalised **with stereochemistry retained**. Flattening stereochemistry is the most common silent error in tutorial QSAR pipelines: it merges enantiomers that can differ by orders of magnitude in kinase potency, and it inflates apparent duplicate agreement.

Labels are converted as `pIC50 = 9 − log10(IC50 in nM)`, computed by us rather than read from ChEMBL's `pchembl_value`, then cross-checked against it:

- records compared: 6,430
- largest absolute difference: 0.0055 log units
- tolerance: 0.011 — within tolerance

Measurements are grouped by standardized canonical SMILES — not by ChEMBL molecule ID, since one parent is registered under several IDs as different salts and separate depositions, and grouping on the ID would leave duplicates free to straddle the train/test boundary. Replicates are aggregated by **median**, never by taking the most potent value, which would be selection on the dependent variable.

- distinct structures: 4,875
- with more than one measurement: 947
- median replicate spread: 0.000 log units
- discordant (spread > 1.5 log units), excluded: 44
- **compounds in the primary dataset: 4,831**

The discordance threshold was pre-specified in configuration and never tuned. Inter-laboratory reproducibility for the same compound and target is empirically around 0.5 log units; a spread above 1.5 log units (>30×) means the two numbers are not measuring the same thing.

## 3. Methods

**Features.** Morgan / ECFP-like circular fingerprint, radius 2, 2048 bits, chirality included, computed with `rdkit.Chem.rdFingerprintGenerator.GetMorganGenerator`. Mean bits set per molecule: 66.2 of 2048.

A folded fingerprint bit is a hashed substructure environment and the mapping is many-to-one, so no individual bit is a chemical group and none is interpreted mechanistically anywhere in this project.

**Splitting.** Bemis–Murcko scaffolds were computed for all compounds (1,840 distinct, 0 acyclic pooled into one explicit group). Whole scaffold groups were assigned largest-first to whichever split was furthest below quota, so a group is never divided and realised fractions are approximate:

| Split | Compounds | Scaffolds | Mean pIC50 | SD |
|---|---|---|---|---|
| train | 3,381 | 1,290 | 7.22 | 1.25 |
| valid | 725 | 275 | 7.14 | 1.25 |
| test | 725 | 275 | 7.05 | 1.26 |

Zero compound overlap, zero InChIKey overlap and zero scaffold overlap between every pair of splits, asserted in code and re-verified independently from the exported CSV. The split manifest was frozen before any model was fitted.

The split's claim was also checked chemically rather than taken on trust:

| Split | Median max Tanimoto to train | 10th percentile | Fraction below 0.40 |
|---|---|---|---|
| valid | 0.771 | 0.571 | 4.7% |
| test | 0.716 | 0.481 | 5.5% |

**Model selection.** 17 configurations across five families (median dummy, Ridge, Tanimoto k-NN, RandomForest, HistGradientBoosting) were scored by grouped-CV mean MAE (log10 units) over 5 scaffold-grouped folds **on the training split only**. Every estimator is wrapped in a scikit-learn `Pipeline`, so any learned preprocessing is fitted inside its fold and never sees held-out data. Selection used MAE rather than R² because MAE is on the scale of the quantity, is robust to the few extreme-potency compounds, and does not move when a fold's label variance changes.

| Model | CV MAE | ± SD | CV RMSE | CV R² | Best parameters |
|---|---|---|---|---|---|
| random forest **(selected)** | 0.5968 | 0.0556 | 0.8063 | 0.5760 | `{"max_features": 0.1, "min_samples_leaf": 1, "n_estimators": 500}` |
| hist gbdt | 0.6049 | 0.0679 | 0.8289 | 0.5506 | `{"learning_rate": 0.05, "max_iter": 300, "max_leaf_nodes": 63}` |
| knn | 0.6075 | 0.0415 | 0.8737 | 0.5055 | `{"n_neighbors": 3, "weights": "distance"}` |
| ridge | 0.8940 | 0.0864 | 1.2463 | -0.0093 | `{"alpha": 100.0}` |
| dummy median *(baseline)* | 1.0312 | 0.0515 | 1.2568 | -0.0157 | `—` |

The dummy is scored and reported but is never selectable: it is the reference point that turns an R² into a claim about beating the data's own variance.

**Seeds.** Split seed and model seed are pinned in `config.py` and recorded in the run manifest. Determinism is tested, not assumed: one identical standardized SMILES yields the same prediction to within 1e-9, and the training script fails if that check does not pass.

## 4. Results

All errors are in log₁₀ pIC50 units. The test split was evaluated exactly once, after selection was complete.

| Split | n | MAE | RMSE | R² | Spearman ρ | Bias |
|---|---|---|---|---|---|---|
| Train (in-sample) | 3,381 | 0.174 | 0.245 | 0.961 | 0.985 | 0.012 |
| Validation | 725 | 0.559 | 0.764 | 0.624 | 0.804 | 0.038 |
| **Test** | 725 | 0.603 | 0.782 | 0.617 | 0.782 | 0.060 |
| Median baseline (test) | 725 | 1.089 | 1.296 | -0.052 | undefined | 0.288 |

The model's typical error is 0.603 log units versus 1.089 for always predicting the training median — a reduction of 0.485 log units (a factor of 4.0x typical error in IC50 terms).

**Uncertainty.** nonparametric bootstrap over scaffold groups, 2,000 resamples over 275 scaffold groups, 95% intervals: MAE [0.535, 0.683], RMSE [0.704, 0.870], R² [0.529, 0.687]. Scaffold groups rather than individual compounds are resampled because errors within an analogue series are correlated: fifty analogues of one scaffold do not carry fifty independent pieces of evidence.

### 4.1 The applicability domain is the main result

Novelty bands were fixed in configuration before evaluation and never tuned.

| Band | Max Tanimoto to train | n | MAE | Bias | Mean measured pIC50 |
|---|---|---|---|---|---|
| very novel | 0.0–0.4 | 40 | 1.053 | 0.479 | 5.93 |
| novel | 0.4–0.55 | 87 | 0.828 | 0.334 | 6.40 |
| related | 0.55–0.7 | 215 | 0.660 | 0.081 | 6.82 |
| close analogue | 0.7–0.85 | 297 | 0.492 | -0.091 | 7.51 |
| near-duplicate | 0.85–1.0 | 86 | 0.408 | 0.058 | 7.24 |

Error roughly 4.4× larger in IC50 terms on the most novel band than on the most familiar one, and the bias turns positive as novelty increases (0.058 → 0.479): the model systematically **over-predicts potency** for unfamiliar chemistry, which is the direction that wastes synthesis effort.

### 4.2 Residuals

- mean 0.060, SD 0.780, skew 0.151
- median absolute error 0.459 log units
- within 0.5 log units: 53.9%
- within 1.0 log units: 81.0%
- 1st–99th percentile: -1.669 to 1.974

### 4.3 Prediction intervals and where they fail

Split-conformal intervals calibrated on 725 validation compounds give a half-width of ±1.328 log units for a nominal 90% coverage. Measured coverage on the test split is 89.8% overall — which looks correct and conceals the problem:

| Band | n | Measured coverage | Meets nominal |
|---|---|---|---|
| very novel | 40 | 72.5% | no |
| novel | 87 | 82.8% | no |
| related | 215 | 87.9% | yes |
| close analogue | 297 | 93.9% | yes |
| near-duplicate | 86 | 95.3% | yes |

Marginal coverage holds only if calibration and query molecules are exchangeable. Scaffold shift violates this, so coverage degrades for novel chemistry — see coverage_by_bin. The table above is that failure measured rather than asserted, which is why the interval is never displayed without its band.

### 4.4 What a random split would have claimed

| Split strategy | n | MAE | RMSE | R² |
|---|---|---|---|---|
| Random (contrast only) | 724 | 0.486 | 0.678 | 0.714 |
| Scaffold (headline) | 725 | 0.603 | 0.782 | 0.617 |

Optimism from random splitting: 0.097 R² and 0.118 log units of MAE, for the same model family and the same features. The random split reports better performance for the same model family and features. The gap is not model quality: it is the benefit of having near-identical analogues of each test compound in the training set. Only the scaffold-split number estimates performance on genuinely new chemistry.

## 5. Verification

Independent verification (`scripts/verify.py`) deliberately does not import the training code it checks; it re-reads the exported CSVs and recomputes from scratch. Overall result: **all checks passed**.

**Live source audit.** 10 randomly chosen curated compounds had their source activity records re-fetched from the ChEMBL API, their labels re-derived and their structures re-standardized — all matched.

| Compound | Source records | Source IC50 (nM) | Recomputed pIC50 | Stored pIC50 | Match |
|---|---|---|---|---|---|
| `CHEMBL5846813` | 2 | 1.6, 1.6 | 8.7959 | 8.7959 | yes |
| `CHEMBL5860263` | 2 | 5500, 1050 | 5.6192 | 5.6192 | yes |
| `CHEMBL5836257` | 1 | 4030 | 5.3947 | 5.3947 | yes |
| `CHEMBL5864713` | 2 | 55, 55 | 7.2596 | 7.2596 | yes |
| `CHEMBL606964` | 1 | 545 | 6.2636 | 6.2636 | yes |
| `CHEMBL5288276` | 1 | 0.86 | 9.0655 | 9.0655 | yes |
| `CHEMBL5612514` | 1 | 286.9 | 6.5423 | 6.5423 | yes |
| `CHEMBL6053138` | 1 | 8 | 8.0969 | 8.0969 | yes |
| `CHEMBL5965776` | 1 | 4 | 8.3979 | 8.3979 | yes |
| `CHEMBL5991947` | 1 | 3 | 8.5229 | 8.5229 | yes |

**Metric recomputation.** Every reported MAE, RMSE and R² recomputed from `predictions.csv` with plain NumPy arithmetic: all matched.

**Split integrity, re-derived from the exported CSV.** Compound overlap {'test|train': 0, 'test|valid': 0, 'train|valid': 0}; scaffold overlap {'test|train': 0, 'test|valid': 0, 'train|valid': 0}; InChIKey overlap {'test|train': 0, 'test|valid': 0, 'train|valid': 0}.

**Selection hygiene.** random_forest selected from 17 configurations over 5 grouped folds on 3,381 training compounds; passed.

The automated test suite additionally covers pIC50 conversion against reference values (1 nM → 9, 1000 nM → 6), rejection of invalid and censored values, SMILES parsing and canonicalization, duplicate-representation handling (salts, alternative spellings, enantiomer separation), fingerprint determinism, scaffold extraction including the acyclic case, proof that no preprocessing is fitted on held-out data, and API behaviour for valid, invalid, oversize, out-of-domain, rate-limited and model-unavailable inputs. A negative control asserts that a deliberately broken split raises `LeakageError`, so the leakage detector is itself proven to fire.

## 6. Limitations

- **Censored measurements are discarded rather than modelled.** Records with `>` or `<` relations were excluded instead of coerced to their bound, which avoids a false spike of labels at each assay's detection limit. The cost is that censoring happens almost exclusively at the weak end, so the dataset is enriched for measurable, more potent chemistry. The model is consequently better calibrated on actives than on inactives and must not be used to reject weak compounds. Tobit or censored regression is the correct treatment and is not implemented here.

- **Conformal coverage degrades under scaffold shift by construction.** Split conformal guarantees marginal coverage only under exchangeability between calibration and query molecules, which scaffold-novel chemistry violates. Reported per band rather than as one global figure.

- **Tautomers are not canonicalized.** RDKit's tautomer canonicalization is slow and can select a form differing from the one assayed; grouping by standardized parent plus ChEMBL's own parent registration was judged to capture most of the benefit at lower risk. The residual effect is unquantified.

- **Assays with an unspecified `bao_format` are excluded.** Some of the 617 `BAO_0000019` assays are probably legitimate biochemical measurements, so the dataset is conservative rather than maximal.

- **Inter-laboratory variability remains** after matching assay format, target confidence and mutation status. The replicate-spread distribution is an approximate floor on achievable accuracy: no model can be more accurate than its labels.

- **Single target, single endpoint.** Nothing here demonstrates that the novelty–error relationship transfers to other targets or other assay types.

- **Retrospective only.** Every compound was published before the model existed. No prospective prediction has been tested, and a held-out compound from the literature is not the same as a compound nobody has made.

## 7. Next steps

- Censored (Tobit) regression, to use the `>`/`<` measurements instead of discarding them — the single change most likely to improve both coverage of chemical space and calibration on inactives.
- A temporal split on publication year as a second generalisation test; `document_year` is already captured in the curated data, so this is a small change with a different and arguably more realistic notion of "unseen".
- Aggregate SHAP or substructure attribution, interpreted explicitly non-causally, to characterise which substructure classes drive the largest errors.
- A second, independently scoped target, to test whether the novelty–error relationship is a property of this model class or of this dataset.

## 8. Reproducibility

```bash
make setup
make fetch
make curate
make train
make verify
make bundle
make test
```

**Tool versions**

| Component | Version |
|---|---|
| python | 3.12.16 |
| platform | macOS-26.5.1-arm64-arm-64bit |
| machine | arm64 |
| rdkit | 2025.03.6 |
| numpy | 2.5.5 |
| pandas | 3.1.1 |
| scikit-learn | 1.9.1 |
| scipy | 1.18.1 |

**Content digests**

| Artifact | SHA-256 |
|---|---|
| ChEMBL activities snapshot | `5ff9b88a06c3f8095bde281312fb5de8ea332705fa4c7ddb1442eb21db757a52` |
| ChEMBL assays snapshot | `3c6dc401ffd5456fc4b10ff16281b2b96e522e767d789fa3cbea548c8caaaf62` |
| predictions.csv | `396ed64090b6b4af447d9843d285964a9e174feaa3ac5bdbf67635a72e7ab8f9` |
| metrics.json | `809116873cbcaf51ad384c0604fabce1685b3e2b357aec6a971b539006062ad8` |
| model.pkl | `79fe519bf1a9060855a52fa392902975a7453f89a43392c7febd49969a85560e` |

**Key configuration**

| Parameter | Value |
|---|---|
| `split_seed` | 20260127 |
| `model_seed` | 20260127 |
| `cv_folds` | 5 |
| `morgan_radius` | 2 |
| `morgan_nbits` | 2048 |
| `morgan_use_chirality` | True |
| `discordance_log_threshold` | 1.5 |
| `conformal_alpha` | 0.1 |
| `required_confidence_score` | 9 |
| `required_bao_format` | BAO_0000357 |

## 9. Data dictionary

`data/curated/compounds.csv` — one row per standardized structure:

| Column | Type | Units | Meaning |
|---|---|---|---|
| `standardized_smiles` | string | — | Canonical SMILES after standardization, stereochemistry retained. The grouping key. |
| `inchikey` | string | — | InChIKey of the standardized structure; independent duplicate check. |
| `pic50` | float | log₁₀ | Median pIC50 across replicates. The regression target. Higher = more potent. |
| `n_measurements` | int | count | Source activity records aggregated into this row. |
| `pic50_min / pic50_max` | float | log₁₀ | Range of replicate values. |
| `pic50_range` | float | log₁₀ | max − min; the discordance criterion. |
| `pic50_std` | float | log₁₀ | Sample SD of replicates; null for a single measurement. |
| `is_discordant` | bool | — | True if range exceeded the pre-specified threshold. |
| `molecule_chembl_ids` | string | — | Semicolon-separated source molecule IDs. |
| `activity_ids` | string | — | Semicolon-separated source activity IDs — the audit trail. |
| `assay_chembl_ids` | string | — | Semicolon-separated contributing assays. |
| `document_chembl_ids` | string | — | Semicolon-separated source publications. |
| `earliest_document_year` | int | year | Earliest publication year; enables a temporal split. |
| `scaffold` | string | — | Bemis–Murcko scaffold SMILES, or `__ACYCLIC__`. The split grouping key. |
| `generic_scaffold` | string | — | Scaffold with all atoms carbon and bonds single. |
| `split` | string | — | train / valid / test under the scaffold-group split. |
| `random_split` | string | — | Assignment under the random split, for contrast only. |
| `mol_weight` | float | g/mol | Molecular weight. |
| `logp_crippen` | float | dimensionless | Wildman–Crippen cLogP. |
| `tpsa` | float | Å² | Topological polar surface area. |
| `num_h_donors / num_h_acceptors` | int | count | Hydrogen-bond donors / acceptors. |
| `num_rotatable_bonds` | int | count | Rotatable bonds. |
| `num_aromatic_rings` | int | count | Aromatic rings. |
| `fraction_csp3` | float | fraction | Fraction of sp³-hybridised carbons. |
| `heavy_atom_count` | int | count | Non-hydrogen atoms. |

`artifacts/20261127T122115Z-2c2594b3/predictions.csv` — one row per compound per split: `split`, `standardized_smiles`, `molecule_chembl_id`, `scaffold`, `measured_pic50`, `predicted_pic50`, `baseline_pic50`, `residual` (predicted − measured), `max_tanimoto_to_train`, `novelty_bin`, `n_measurements`. All pIC50 values are in log₁₀ units.

## 10. References

- Zdrazil B, Felix E, Hunter F, et al. The ChEMBL Database in 2023: a drug discovery platform spanning multiple bioactivity data types and time periods. *Nucleic Acids Research* 2024;52(D1):D1180–D1192. doi:10.1093/nar/gkad1004
- Bemis GW, Murcko MA. The properties of known drugs. 1. Molecular frameworks. *Journal of Medicinal Chemistry* 1996;39(15):2887–2893.
- Rogers D, Hahn M. Extended-connectivity fingerprints. *Journal of Chemical Information and Modeling* 2010;50(5):742–754.
- Cheng Y, Prusoff WH. Relationship between the inhibition constant (Ki) and the concentration of inhibitor which causes 50 per cent inhibition (I50) of an enzymatic reaction. *Biochemical Pharmacology* 1973;22(23):3099–3108.
- Vovk V, Gammerman A, Shafer G. *Algorithmic Learning in a Random World.* Springer, 2005. (Conformal prediction and the exchangeability assumption.)
- Pedregosa F, et al. Scikit-learn: Machine Learning in Python. *Journal of Machine Learning Research* 2011;12:2825–2830.
- RDKit: Open-source cheminformatics. <https://www.rdkit.org>
- ChEMBL web services documentation. <https://chembl.gitbook.io/chembl-interface-documentation/web-services/chembl-data-web-services>

---

*Report generated automatically from run `20261127T122115Z-2c2594b3` by `scripts/report.py`. Every figure above is read from the run artifacts; none is typed in by hand.*
