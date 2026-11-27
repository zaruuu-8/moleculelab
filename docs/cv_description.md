# CV / portfolio copy

Use only the measured outcomes below. Do not add improvement percentages, discovery claims
or publication status — none exist for this project.

---

## One-paragraph description

**MoleculeLab — scaffold-aware QSAR workbench (Python, RDKit, scikit-learn, FastAPI,
React/TypeScript).** Built an end-to-end, reproducible pipeline predicting biochemical IC50
at human EGFR from ChEMBL assay records, with an interactive dashboard that exposes the
full evidence chain from source record to prediction. Curation enforces a single comparable
endpoint by joining assay-level metadata the ChEMBL activity endpoint cannot filter on,
removing cell-based assays mislabelled as binding and mutant-variant measurements that make
up 23% of raw records. Evaluation uses Bemis–Murcko scaffold-grouped splits with
programmatically asserted zero leakage, verified independently from exported artifacts.
Held-out test MAE 0.603 log units (95% CI 0.535–0.683) against a 1.089 median baseline,
R² 0.617 on 725 compounds; the project's main result is the measured applicability domain,
showing error rising from 0.41 to 1.05 log units as chemical novelty increases and conformal
interval coverage falling from 95% to 73% against a 90% nominal target.

---

## Two CV bullets

- Built a reproducible QSAR pipeline (ChEMBL → RDKit → scikit-learn → FastAPI → React)
  achieving **0.603 log-unit held-out MAE** against a 1.089 median baseline on 725
  scaffold-disjoint EGFR compounds, with 178 automated tests and independent re-verification
  of every reported metric from exported artifacts.
- Quantified the cost of evaluation shortcuts in molecular ML: identified that **23% of raw
  ChEMBL EGFR IC50 records are mutant-variant assays** and that 1,710 cell-based assays
  carry a "binding" label, then showed a random split overstates R² by 0.097 versus a
  scaffold split on identical features and model.

---

## LinkedIn / portfolio blurb (shorter)

Built a molecular machine-learning workbench that predicts biochemical EGFR inhibition and,
more importantly, measures when not to trust its own predictions. Held-out error of 0.60
log units — but 0.41 on familiar chemistry versus 1.05 on novel scaffolds, with prediction
intervals whose coverage degrades from 95% to 73% exactly where the underlying statistical
assumption breaks. The interface shows the whole chain from ChEMBL assay record to
prediction, so a reviewer can audit any number on screen.
