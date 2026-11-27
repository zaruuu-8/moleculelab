# Agent brief 02 — MoleculeLab | AI Drug Discovery Prediction

**Mission:** Build a scientifically honest molecular machine-learning workbench for retrospective prediction of small-molecule biochemical activity at one well-defined human protein target. Show the entire evidence chain from ChEMBL assay records to a validated model and interactive inference. Target audience: AI biotech and drug discovery teams (Turbine, Cytocast, Chai Discovery, Isomorphic Labs). MVP: 2–4 weeks part-time; CPU-first. No wet-lab protocols, synthesis instructions, dosing, clinical claims or optimization for harm.

## 1. Question and scope

How well can molecular fingerprints predict measured activity for a defined target on chemically distinct scaffolds? Choose **human EGFR** as a candidate oncology-relevant target (verify the ChEMBL target ID and UniProt mapping; candidate CHEMBL203 / P00533) or another well-characterized, non-sensitive target with sufficient consistent data. The target is a proposed choice, not a verified result. Pick one endpoint, preferably exact biochemical IC50 in nM for a defined wild-type single-protein target. Do not mix mutant proteins, cell-based assays, Ki, Kd, or EC50 with that endpoint. If insufficient comparably measured data, transparently change target or narrow scope and document it before training. A predicted biochemical activity is not drug efficacy, selectivity, safety, pharmacokinetics or a recommendation to synthesize/use a compound.

## 2. Data and curation

Official ChEMBL docs: https://chembl.gitbook.io/chembl-interface-documentation/web-services/chembl-data-web-services ; API root: https://www.ebi.ac.uk/chembl/api/data/ ; RDKit: https://www.rdkit.org/docs/ ; scikit-learn grouped CV: https://scikit-learn.org/stable/modules/cross_validation.html .

- Query target details and activity records via official paginated API. Store release/date, exact filters, returned row counts, document/assay IDs, units, relation, target confidence, mutation/context notes and retrieval hash. Join assay and molecule records as needed. Honor API limits and licenses; cache the response. Use an audited activity dataset rather than handpicked example labels.
- Require human single-protein target, high direct target confidence (verify confidence score semantics), binding/biochemical assay context consistent with selected endpoint, `standard_type=IC50`, exact equality, valid positive nM standard value and appropriate validity flags. Inspect assay descriptions for mutant/cell-based/ambiguous measurements. Do not assume `assay_type=B` alone guarantees comparable conditions. Report each filter and count. Use compatible pChEMBL values if applicable or calculate `pIC50 = 9 - log10(IC50_nM)`; check units and relation, reject censored values for simple regression. Higher pIC50 means lower IC50. Explain remaining inter-assay variability.
- RDKit parse and standardize molecules with explicit salt/fragment, charge, tautomer and stereochemistry decisions. Keep original identifiers and mapping. Reject invalid and ambiguous structures; avoid silently stripping stereochemistry. Group duplicated parent identities including alternative representations before splitting; median aggregate compatible repeated pIC50 measurements, report replicate count and dispersion; flag or exclude strongly discordant compounds with prespecified rule and sensitivity. Do not select whichever measurement looks most potent.
- Compute Morgan/ECFP-like fingerprints (radius 2, 2048 bits as initial baseline), optional simple descriptors (MW, logP, TPSA, etc.) with units and definitions. Fit any learned preprocessing only within training folds. Generate Bemis–Murcko scaffolds. Explicitly handle acyclic empty scaffolds without creating misleading leakage claims; document chosen grouping or exclude them from primary evaluation with counts.
- Freeze data split manifest before model selection. Prefer scaffold-group train/validation/test split (e.g. approximate 70/15/15) and grouped CV within training; if feasible reserve an assay/document or temporal validation slice as additional stress test. Assert no standardized parent or scaffold overlap. Keep test set untouched until selection complete. A random split may be displayed as secondary comparison, not the main performance claim. Record group sizes and chemical similarity distributions across splits.

## 3. Model and evaluation

- Baselines: train median/mean dummy regressor and fingerprint-based Ridge or k-nearest-neighbor model. Compare with a tree-based model (RandomForest or gradient boosting) and optionally a compact neural network only if justified. Tune with training-group CV; never optimize against test. Pin seeds and model parameters. A strong simple model is sufficient.
- Regression outputs pIC50; report MAE and RMSE in log10 units, R² and Spearman rank correlation with sample sizes. Include scaffold-group bootstrap intervals when feasible and explain small groups; do not force a good R². Report performance against baseline and errors by novelty/similarity and assay variability. If performance is poor, present the honest negative result; the workbench remains useful.
- Applicability domain: maximum Tanimoto similarity to training fingerprints, with clearly defined empirical novelty bins selected without test tuning; show nearest training analogs with measured values and source links. Optional uncertainty: calibrated split conformal intervals using independent validation data, noting assumptions can fail on scaffold-shifted molecules; otherwise report novelty and residual distributions, not fake confidence intervals. Do not use tree variance as a calibrated probability. Do not conflate similarity with confidence.
- Save model artifact safely (trusted local artifact only; do not unpickle user files), metadata, feature spec, split assignments, predictions, residuals, metrics, dataset/model card and provenance. One identical standardized SMILES must yield the same prediction within numerical tolerance. No generative design or candidate-ranking/optimization beyond bounded illustrative predictions for ordinary public examples.

## 4. Interface — interactive AI discovery pipeline

This should be the most visually distinctive project. Design an advanced research instrument rather than a chatbot. Deep midnight/navy canvas, cyan/teal accent for active stages, pale slate text, restrained amber for limitations, white-background molecular depictions for readability. Typography and chart layout should be clean. Main view emphasizes a real, explorable graph rather than decorative neon circuitry.

**Signature screen: Pipeline Studio.** Use React Flow or accessible SVG, with labeled directed connections and branch points:

```
ChEMBL records → assay/endpoint filtering → structure curation
                                         ↓
                          molecular fingerprints + scaffolds
                                         ↓
                            grouped train / validation / test
                                         ↓
                       baselines → selected ML model → held-out evaluation
                                         ↓
                         prediction + nearest-analog evidence
```

Every node displays actual record counts, parameters, artifacts, status and an expandable explanation. Click a node to open a contextual panel: assay records, exclusion funnel, molecule before/after, bit-vector visualization, scaffold table, train/test distribution or performance chart. The workflow graph is driven by the run manifest. Animated edges only if a computation is truly running; otherwise snapshot status. Add an alternate linear pipeline list for keyboard/mobile users. Allow the user to inspect how one public molecule travels through standardization and features; do not claim individual fingerprint bits are causal mechanisms.

**Dataset Explorer:** actual ChEMBL record table, filter audit funnel, pIC50 distribution, molecule gallery rendered via RDKit SVG, assay/source and duplicate information. Show record/compound count distinction. Search by ChEMBL molecule ID. Detail panel links to exact records.

**Model Arena:** baseline vs models table with separate validation and final test views; predicted vs measured scatter with identity line and units, residual chart, novelty-binned errors, scaffold split overview and overlap audit. Explain why scaffold generalization is harder. Model card includes assumptions and out-of-domain restrictions.

**Prediction Lab:** choose a verified public example or enter bounded SMILES. Validate length and parse/sanitize server-side; report invalid input, unsupported elements/context, timeout and novelty warning. Show 2D structure, standardized SMILES, predicted pIC50 (optionally convert to indicative nM with appropriate rounding), closest training analogs, max similarity, and limitations. If input is an exact training record, label as such; it is not prospective validation. Live predictions must be computed from the saved model via FastAPI or an equivalent tested runtime; static demo mode must clearly restrict to precomputed examples and not pretend arbitrary inputs work. Do not execute training or expensive inference in browser on every click.

**Evidence & Export:** download split manifest, curated data where permitted, held-out predictions, metrics, model card, reproducible run config. Include a concise scientific report and source links. No claims of real-world screening efficacy.

## 5. Required verification

- Unit test pIC50 conversion (1 nM -> 9, 1000 nM -> 6), invalid/censored values, SMILES parsing, duplicate representation handling, deterministic fingerprints, and scaffold extraction including acyclic cases. Test no parent/scaffold overlap and no preprocessing trained on test. Inspect at least ten randomly selected curated rows against source assays and document audit results.
- Verify grouped CV and untouched holdout; compute metrics independently from exported predictions. If intervals implemented, report actual coverage and width by similarity group. Compare against dummy baseline with honest interpretation. Persist split seed and group assignments. Check all training metrics and UI numbers use matching run IDs.
- API tests valid/invalid/oversize inputs, model unavailable, deterministic prediction, timeout, rate limits; no arbitrary URLs or uploads. Test UI for unknown compounds, exact training hits, missing analog data and error messages. Ensure predictions on frontend match API or snapshot to displayed precision. Smoke test production deploy.

## 6. Build sequence

A: target/data feasibility audit; owner signs off on endpoint, target and filters. B: curated dataset and scaffold splits, baselines, validated model and report. C: snapshot dashboard then live prediction endpoint. D: polish graph interactions, test and deploy. Optional: a time-split validation, a separately scoped target benchmark or SHAP for aggregate feature exploration with clear noncausal interpretation. No docking/AlphaFold bolted on unless independently validated and genuinely necessary.

Portfolio success: a reviewer follows an actual assay record through the workflow, understands leakage prevention, inspects held-out error and gets a reproducible prediction with a transparent novelty warning. Even a modest model is credible if rigorously evaluated.

---

## Operating instructions for the implementation agent

You are the lead scientific software engineer, computational biology mentor, product designer and QA engineer for this independent portfolio project. Build a genuinely working, reproducible research application, not a landing page, slide deck, mock dashboard or collection of disconnected notebooks. The owner is a first-year BSc Biochemical Engineering student at the University of Szeged (Hungary), with programming/AI interests and a long-term goal of genomics, bioinformatics and AI-enabled drug discovery. They want evidence of scientific and software competence for academic laboratories, funded research internships and biotech startups. This is an independent educational project, not an institutional collaboration, clinical product or claim of affiliation. The owner must be able to explain every key scientific decision in an interview.

Work in English throughout the repository, UI and scientific report. Assume a Mac with Apple Silicon and 16 GB RAM; avoid paid APIs, mandatory GPUs, giant datasets and costly infrastructure. Prefer open data and permissively licensed dependencies. Do not require a paid LLM API. If an optional AI feature is proposed, keep it clearly separate from scientific computation and do not make it a dependency of the core experience.

### Working protocol

1. Inspect the repository and local environment before changes. Do not overwrite unrelated work. Create `PLAN.md` with milestones, `DECISIONS.md` with assumptions and trade-offs, and `SOURCES.md` with official URLs, dataset versions, access dates, licenses and citations. Verify all dataset/API details against official documentation and actual returned records; a suggested ID is not proof of suitability. Record unresolved issues explicitly.
2. Implement the smallest scientifically sound end-to-end pipeline first. Run it on genuine data and save a versioned result bundle. Use synthetic fixtures only for unit tests, never as the default research result. Do not invent numbers, sample sizes, biological observations, metrics, references or screenshots. If a download fails, show an error or use a previously verified, clearly labelled cached snapshot. Do not silently substitute fake data.
3. Validate the analysis before designing the presentation. Build the UI from real output contracts. Every graph, metric, diagram node and downloadable table must trace to a real analysis artifact. Keep calculation logic in tested modules, separate from rendering.
4. Build the application, inspect it in a browser, exercise all core flows, run tests, fix regressions and document actual limitations. Use incremental commits and stop for owner review at major scientific decisions; when a choice is reversible, choose a sensible default and record it. Do not claim completion of a step that was not executed.
5. Teach the owner along the way: explain the rationale, mathematical/statistical assumptions, what each input/output means, how to reproduce the result, and how to defend it in an interview. Include a short self-check quiz and an interview guide with questions and answers grounded in the actual implementation. Explicitly distinguish owner contributions from AI assistance in the repository.

### Engineering baseline (adapt only with a documented reason)

- Scientific core: Python 3.11/3.12 with locked compatible dependencies; project-specific R or command-line tools where necessary. Prefer small pure functions, typed data contracts, explicit validation and deterministic seeds. Use environment locks (`uv.lock`, `renv.lock`, or an equivalent reproducible environment). Test Apple Silicon installation; provide a Linux CI path. Docker is optional unless needed for scientific tools.
- Web frontend: React + TypeScript (Vite or Next.js), accessible components, Tailwind or a small tokenized CSS system, Plotly/ECharts/Vega-Lite as appropriate; use a specialized viewer where scientifically necessary. Keep dependencies minimal. Avoid unnecessary microservices.
- Data delivery: precompute the heavy science, publish compact JSON/CSV/Parquet-derived JSON bundles with a manifest and schema version; a static frontend is a valid production architecture. If live predictions or data fetches require a service, use FastAPI with typed inputs, resource bounds, rate limiting and caching. No untrusted arbitrary URL execution or arbitrary uploaded code. Never ship secrets. Build a clear offline demonstration path based on a real cached snapshot.
- Suggested repository: `src/` (science), `scripts/` (download/run), `app/` (frontend), `tests/`, `data/README.md`, `artifacts/manifest.json`, `reports/`, `docs/`, `.github/workflows/`, `README.md`, `LICENSE`, `CITATION.cff`. Ignore large raw data; retain retrieval scripts and hashes. Include only data excerpts/bundles whose redistribution is permitted; otherwise regenerate locally. Separate code license from data licenses.
- Expose reproducible commands such as `make setup`, `make fetch`, `make analyze`, `make test`, `make dev` (or documented equivalents); one clean-clone walkthrough must work. CI runs unit/integration tests and a production build. Make failures visible. Report tool versions, data hashes, configuration, date, run ID and output schema.

### Product and visual quality bar

Create a serious scientific workbench suitable for an EMBL/biotech research portfolio. Think instrument panel + editorial scientific report, not a generic SaaS template. The first screen should make the research question, dataset, primary finding or workflow, and key limitation legible within 10 seconds. A reviewer should reach an actual result within two clicks. Design at desktop 1440 px and test at 390 px mobile; complex charts may use clearly labelled horizontal scrolling. Include a visible Methods & Provenance area.

Use a coherent design system: restrained off-white or deep navy canvas, legible sans-serif typography, monospace for identifiers/units, one primary accent, 8-point spacing, crisp borders, minimal shadows, and purposeful data-density. Use accessible contrasts, redundant labels for color-coded states, keyboard navigation, focus states, reduced motion, meaningful alt text and chart descriptions. Scientific chart palettes must convey data semantics (e.g. diverging for signed effects). Include axis labels, units, thresholds, legends, sample sizes/denominators, source and figure captions. Do not use gratuitous glassmorphism, gradients, arbitrary score gauges or decorative molecules unrelated to data.

The signature component is an interactive pipeline map (SVG or React Flow): real data input -> real processing -> real output. Nodes expose input/output counts, status, parameters, evidence, and links to the underlying table or figure. For a cached analysis use `Computed snapshot`, not animated fake progress; if executing a job live, show real job states. Provide a useful table alternative. Each view needs loading, empty, missing-data, error and retry states as appropriate. Tooltips and filters must work; distinguish filtering displayed results from recomputing the science. Provide exports that match the selected data scope; do not merely render decorative download buttons.

### Portfolio deliverables and finish gate

- Public-facing GitHub repository (owner decides publication), polished README with research question, demo link, honest results, architecture diagram, methods, limits, citations, setup, reproduction commands and screenshots of the actual running app. Include a 60–90 second screen-recording script and three screenshots (hero/workflow, detailed result, evidence/validation). No fictitious endorsements or affiliations.
- A short research report in Markdown (and optionally rendered HTML/PDF), structured as abstract, question, data, methods, results with actual figures, limitations, next steps, references. Include a concise data dictionary, test report and reproducibility manifest. Add a model card where ML is used.
- A one-paragraph CV description and two bullets using measured outcomes only. Do not invent improvement percentages, scientific discoveries or publication status. Include a 5-minute walkthrough and interview prep.
- Done means: genuine source data, deterministic analysis or documented stochastic tolerance, tested core calculations, working UI and exports, error handling, reproducibility from a clean environment, CI passing, documented sources/licenses/limitations, and a browser-verified deployment or explicit deployment blocker. Never deploy or publish without owner authorization where credentials or external actions are required. Give the owner exact remaining steps if credentials are unavailable.

Prioritize scientific correctness > reproducibility > functional interaction > visual polish > optional features. Do not sacrifice any of the first four for an ambitious extension. End your work with a factual handover: commands executed, tests actually run, artifacts produced, metrics actually observed, known issues, and next steps.
