# DECISIONS.md

Every scientific choice, the alternative rejected, and the reason. The project owner must be
able to defend each of these in an interview without re-reading the code.

---

## D1 — Target: human EGFR (CHEMBL203 / P00533)

**Decision.** Single protein, Homo sapiens, verified against the live API (see
`docs/feasibility_audit.md` A2).

**Why.** Three properties matter for a retrospective QSAR benchmark: enough consistently
measured data, chemical diversity spanning multiple scaffold classes, and a well-understood
biology so that errors are interpretable. EGFR has all three.

**Trade-off.** EGFR is heavily studied, so the chemistry is dominated by a few privileged
scaffold families (4-anilinoquinazolines above all). That makes a *random* split look
excellent and a *scaffold* split much harder. This is a feature for our purposes: it exposes
the gap that this project exists to measure.

**Rejected.** A less-studied target would make the leakage lesson weaker and the dataset
thinner. A kinase *family* target would violate the single-protein requirement.

---

## D2 — Endpoint: biochemical IC50 only, wild-type, single-protein format

**Decision.** `standard_type=IC50`, `standard_units=nM`, `standard_relation='='`,
`assay_type=B`, `bao_format=BAO_0000357`, `confidence_score=9`, `relationship_type=D`,
`assay_variant_mutation` null, no `variant_sequence`, `data_validity_comment` null,
`standard_value > 0`.

**Why each clause:**

- **IC50 only, never mixed with Ki/Kd/EC50.** Ki is an equilibrium dissociation constant; IC50
  is an operational half-inhibition concentration that depends on substrate/ATP concentration
  and enzyme concentration through the Cheng–Prusoff relationship. They are convertible only
  with assay parameters ChEMBL does not record per record. Pooling them adds a target-specific
  offset that masquerades as chemical signal.
- **`confidence_score=9`.** Score 8 is a *homologous* protein assignment (verified, A3).
- **Wild-type only.** 23.3% of records are mutant-variant assays (A5). A compound's wild-type
  and L858R/T790M potencies differ by orders of magnitude; pooling them puts contradictory
  labels on one structure.
- **`bao_format=BAO_0000357`.** `assay_type=B` admits 1,710 cell-based assays (A5). Cellular
  IC50 convolves target engagement with permeability and efflux.
- **Exact equality.** Censored values (`>`, `<`) are excluded, not coerced — see D3.
- **`standard_value > 0`.** A zero or negative IC50 is physically impossible and breaks the log.

**Trade-off.** These filters are aggressive and discard most of the 58,847 raw records. We
accept a smaller, internally comparable dataset over a large, incoherent one. The exclusion
funnel is surfaced in the UI so a reviewer can see exactly what was paid for the consistency.

---

## D3 — Censored measurements are excluded, not imputed

**Decision.** Drop records whose `standard_relation` is not `=`.

**Why.** ">10,000 nM" means "we stopped testing at 10 µM and saw less than half inhibition".
The true value could be 11 µM or 11 mM. Substituting the boundary creates a dense spike of
artificial labels at the assay's detection limit, and because censoring is almost always at
the *weak* end, the bias is directional: the model learns that a region of chemical space is
exactly 5.0 pIC50 when it is really "somewhere below 5".

**Honest limitation.** This makes the dataset *selectively* non-random — we keep the
measurable, therefore more potent, compounds. The model is consequently better calibrated on
active chemistry than on inactives, and it cannot be used as a virtual screen that needs to
reject weak compounds. This is stated in the model card and the UI.

**Proper alternative, not implemented.** Tobit / censored regression, or a survival-analysis
likelihood, uses the inequality information correctly. That is the scientifically better
answer and is listed in "next steps" rather than hand-waved.

---

## D4 — pIC50 as the regression target

**Decision.** `pIC50 = 9 − log10(IC50 in nM)`, computed by us from `standard_value` rather
than read from ChEMBL's `pchembl_value`.

**Why log.** Potency spans ~7 orders of magnitude. In linear nM space, squared error is
dominated entirely by a handful of weak compounds, and a 1 nM vs 2 nM difference (biologically
large) is numerically invisible next to 9,000 nM vs 10,000 nM (biologically irrelevant).
pIC50 is also linear in binding free energy (ΔG = −RT·ln K), so equal pIC50 steps are equal
energetic steps, which is what a regressor should treat as equal.

**Why recompute.** `pchembl_value` is present on most records but not all, and deriving it
ourselves keeps one auditable code path with unit tests (1 nM → 9, 1,000 nM → 6). The pipeline
*cross-checks* against ChEMBL's value where present and reports the max discrepancy.

**Direction.** Higher pIC50 = lower IC50 = more potent. Stated on every axis in the UI.

---

## D5 — Structure standardization: explicit choices

**Decision.** For each record: parse SMILES → `rdMolStandardize.Cleanup` → largest organic
fragment → `Uncharger` → canonical SMILES **with stereochemistry retained**. Reject anything
that fails to parse or sanitize.

**Why each:**

- **Largest fragment.** ChEMBL stores salts as registered (hydrochlorides, mesylates). The
  counter-ion is not the pharmacophore and the same base appears as several different salts;
  keeping them splits one compound into several rows.
- **Uncharge.** Removes registration artefacts so one base is one structure.
- **Stereochemistry retained.** Deliberately *not* stripped. Enantiomers can differ by orders
  of magnitude in kinase potency. Flattening stereo is the single most common silent error in
  tutorial QSAR pipelines: it merges genuinely different molecules and inflates apparent
  duplicate agreement. The cost is that racemates and resolved enantiomers remain distinct
  rows; we accept that and report the count.
- **Tautomers not canonicalized.** RDKit's tautomer canonicalization is slow and can pick a
  form that differs from the one assayed. Since we group by standardized parent and the
  `parent_molecule_chembl_id` already unifies ChEMBL registrations, the marginal benefit is
  small relative to the risk of silently altering structures. Documented as a known limitation.

---

## D6 — Replicate aggregation: median, with a pre-specified discordance rule

**Decision.** Group by standardized canonical SMILES. Aggregate repeated pIC50 by **median**.
Flag a compound as *discordant* if its replicate range exceeds **1.5 log units**; exclude
discordant compounds from the primary dataset and report a sensitivity analysis including them.

**Why median.** Robust to a single mis-transcribed or outlying assay, which is exactly the
failure mode in aggregated literature data. The mean would be dragged by one bad record.

**Why 1.5 log units.** Inter-laboratory reproducibility for the *same* compound and target is
empirically around 0.5 log units; ~0.5–1.0 is normal assay spread. A >1.5 log (>30×) spread
means the two numbers are not measuring the same thing — different ATP concentration, a
different construct, or an error. The threshold is set **before** seeing model performance and
is a config constant, never tuned.

**Critically: never "take the most potent value."** That is selection on the dependent
variable. It makes the dataset look cleaner, biases every label in one direction, and is a
real practice in published work.

---

## D7 — Scaffold-group split as the headline, random split as a foil

**Decision.** Primary evaluation is a Bemis–Murcko scaffold-grouped 70/15/15 split. Grouped
k-fold CV within training for selection. A random split is computed and displayed **only** as
a labelled comparison.

**Why.** A random split on this dataset is leakage by construction. With ~N compounds sharing
the 4-anilinoquinazoline core, a random split puts near-identical analogues on both sides; the
model interpolates within a series and scores well while having learned nothing transferable.
The question a drug-discovery team actually asks is "does this hold on a scaffold we have not
tested?" — only a scaffold split answers it.

**Expected consequence.** Scaffold-split R² will be substantially lower than random-split R².
That gap is a headline *result*, not a bug, and the UI shows both side by side to make the
point quantitatively.

**Acyclic scaffolds.** Bemis–Murcko returns an empty string for molecules with no ring system.
These are pooled into one explicit group `__ACYCLIC__` rather than each becoming its own
"unique scaffold", which would otherwise let chemically unrelated acyclic compounds scatter
across splits and understate leakage. The count is reported.

---

## D8 — Model family: strong-simple before deep

**Decision.** Compare median dummy → Ridge → k-NN (Tanimoto-like) → RandomForest →
HistGradientBoosting on identical features and folds. Select on grouped-CV validation
performance. No neural network.

**Why.** With a few thousand compounds and a 2,048-bit sparse binary feature vector, a neural
net has no information advantage and many more ways to fail silently. The brief explicitly
permits a strong simple model. The *dummy* baseline is the one that matters most: it converts
"R² = 0.6" from a number into a claim about beating the data's own variance.

**Seeds.** All pinned in `config.py`. Reported in the manifest.

---

## D9 — Applicability domain: similarity is reported, not sold as confidence

**Decision.** Report max Tanimoto similarity to the training set, bin it into pre-specified
bands, report measured error per band, and show the nearest training analogues with their real
measured values and ChEMBL links. Optional split-conformal intervals calibrated on the
validation split.

**Why.** A prediction for a molecule unlike anything in training is an extrapolation. The
honest presentation is "here is how wrong this model was historically on molecules this novel",
which is an empirical, falsifiable statement.

**What we refuse to do.** Report RandomForest tree variance as a probability (it is a measure
of ensemble disagreement, not calibrated uncertainty). Report an interval without stating its
coverage assumption. Conformal intervals assume exchangeability between calibration and test
data — **scaffold shift violates this**, so coverage is reported *per novelty band* where the
degradation is visible, not as one reassuring global number.

**Bin edges** are fixed in config before evaluation, never tuned on test.

---

## D10 — Architecture: precomputed bundles + a thin live-inference API

**Decision.** All heavy science runs offline and is published as versioned JSON bundles with a
manifest. The frontend is static. A small FastAPI service loads the saved model for live
single-molecule prediction.

**Why.** Separates "the science, computed once, reproducibly, from a pinned environment" from
"the presentation". The dashboard works with no backend; only the Prediction Lab needs the
service, and it degrades to precomputed examples with an explicit notice rather than pretending
arbitrary input works.

**Security.** The model artifact is loaded from a trusted local path only; no user-supplied
pickle is ever unpickled. SMILES input is length-bounded, parsed server-side, element-whitelisted
and timed out. No arbitrary URL fetches, no uploads.

---

## D11 — What this project does not claim

A predicted pIC50 is a retrospective estimate of one biochemical quantity in one assay format
against one wild-type protein. It is **not** cellular potency, selectivity, permeability,
metabolic stability, toxicity, efficacy, or a recommendation to make or use any compound.
No generative design, no candidate ranking, no docking.

---

## Open issues

- Tautomer canonicalization not applied (D5); effect unquantified.
- Censored data discarded rather than modelled (D3); Tobit regression is the proper fix.
- Conformal coverage degrades under scaffold shift by construction (D9); reported per band.
- `BAO_0000019` ("assay format" unspecified, 617 assays) is excluded for safety; some may be
  legitimate biochemical assays, so the dataset is conservative rather than maximal.
