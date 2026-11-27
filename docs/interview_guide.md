# Interview guide

Questions a reviewer at an academic lab or an AI-biotech startup is likely to ask about
this project, with answers grounded in what the code actually does. Every number here is
from the run described in `reports/report.md`; if you re-run the pipeline, re-read that
file rather than quoting these from memory.

The goal is not to memorise answers. It is to be able to reconstruct the reasoning, which
means knowing *why the alternative was rejected* in each case.

---

## Part 1 — The 90-second summary

> **"Tell me about this project."**

I built a retrospective QSAR workbench that predicts biochemical IC50 at human EGFR from
molecular fingerprints. The interesting part is not the model, it is the evaluation: I
split the data by Bemis–Murcko scaffold so that no test compound has a close analogue in
training, and then measured how the error changes with chemical distance from the training
set.

The headline test MAE is about 0.60 log units against a median baseline of 1.09. But that
average hides the real finding: error rises from about 0.41 log units on near-duplicate
chemistry to about 1.05 on genuinely novel scaffolds, and the bias turns positive, meaning
the model over-predicts potency exactly where you would be relying on it most. An
otherwise identical random split would have reported 0.49 MAE and R² 0.71 instead of 0.62 —
that gap is leakage, not model quality.

The second thing I would point at is the data curation. Of 18,123 "EGFR IC50" records in
ChEMBL, 23% are measured against mutant EGFR, and 1,710 of the confidence-9 `assay_type=B`
assays are actually cell-based. Filtering those out is most of the scientific work.

---

## Part 2 — Data and curation

> **"Why EGFR?"**

Three properties: enough consistently measured data for one endpoint, chemical diversity
spanning multiple scaffold families, and biology well-understood enough that errors are
interpretable. The trade-off is that EGFR is heavily studied, so the chemistry is dominated
by a few privileged scaffolds — the top Bemis–Murcko scaffold, the 4-anilinoquinazoline
core, accounts for 287 compounds on its own. That makes a random split look excellent and a
scaffold split hard, which for this project is a feature: it exposes exactly the gap I set
out to measure.

> **"How did you know CHEMBL203 was the right target ID?"**

I did not assume it. The brief proposed it as a candidate, and `scripts/fetch.py` verifies
three things against the live API before writing any data: `target_type == SINGLE PROTEIN`,
`organism == Homo sapiens`, and UniProt `P00533` present in the target components. If any
check fails the script exits non-zero and writes nothing. A suggested ID is not proof.

> **"Walk me through your filters."**

In order, with the measured count at each step — the full funnel is in
`docs/feasibility_audit.md`:

| Filter | Why |
|---|---|
| `standard_type=IC50` only | Never pooled with Ki, Kd or EC50 |
| `standard_relation='='` | Excludes censored values |
| `standard_units=nM`, value > 0 | Single unit system; a zero IC50 is impossible |
| `confidence_score=9` | Direct single-protein assignment, not homologous |
| `bao_format=BAO_0000357` | Biochemical, not cell-based |
| No mutation annotation | Wild type only |
| `data_validity_comment` null | Excludes ChEMBL's own quality flags |

18,123 records → 6,421 comparable measurements → 4,875 distinct structures → 4,831
compounds after excluding 44 discordant ones.

> **"Why not just pool IC50 and Ki? You'd get more data."**

Because they are different quantities. Ki is an equilibrium dissociation constant. IC50 is
an operational half-inhibition concentration that depends on substrate and ATP
concentration and on enzyme concentration, through the Cheng–Prusoff relationship. You can
convert between them only if you know those assay parameters, and ChEMBL does not record
them per record. Pooling adds an assay-specific offset that the model would learn as if it
were chemical signal.

> **"What's the `bao_format` thing, and why does it matter?"**

This is the finding I am most pleased with. `assay_type=B` means "Binding" and is a coarse
curator label. Among assays for this target with `confidence_score=9` and `assay_type=B`,
2,445 have `bao_format=BAO_0000357` ("single protein format", i.e. a purified biochemical
assay) but 1,710 have `BAO_0000219` — **cell-based format**. A cellular IC50 convolves
target inhibition with membrane permeability, efflux, serum protein binding and
intracellular ATP; it is typically 10–100× the biochemical value and has a different error
structure. Keeping both would put two different quantities under one label.

The awkward part is that `bao_format` lives on the *assay* record, and the activity
endpoint refuses it as a filter — it returns
`{"error_message": "The 'bao_format' field does not allow filtering."}`. So I download the
whole assay table for the target separately and inner-join locally. A pipeline that does
not do this keeps every cell-based measurement.

> **"Why exclude mutants? Isn't that throwing away a quarter of your data?"**

Yes, 4,227 of 18,123 records. But wild-type and mutant EGFR are different biological
questions. The entire rationale for the later generations of EGFR inhibitors is that a
compound can be potent on L858R or T790M and weak on wild type, or vice versa. Pooling them
puts contradictory labels on one SMILES, and the model learns the average of two different
questions. A better project than this one would model them as separate tasks, or
multi-task — that is a real next step, not a dodge.

> **"Why throw away censored values instead of using the bound?"**

">10,000 nM" means "we stopped testing at 10 µM and saw less than half inhibition". The
true value could be 11 µM or 11 mM. If I substitute 10,000 I create a dense artificial
spike of labels exactly at each assay's detection limit, and because censoring happens
almost entirely at the weak end, the bias is directional.

I am explicit that this has a cost, and it is in both the README and the model card: the
dataset is now enriched for measurable, therefore more potent, chemistry. The model is
better calibrated on actives than inactives and **must not be used to reject weak
compounds**. The proper fix is Tobit or censored regression, which uses the inequality
correctly. I did not implement it, and I list it as the top next step rather than pretending
the issue does not exist.

> **"Why pIC50 and not IC50?"**

Two reasons. First, potency spans about seven orders of magnitude; in linear nM space
squared error is dominated entirely by a handful of weak compounds, and a 1 nM vs 2 nM
difference — biologically large — is numerically invisible next to 9,000 vs 10,000 nM.
Second, pIC50 is linear in binding free energy, since ΔG = −RT·ln K, so equal pIC50 steps
are equal energetic steps. That is what a regressor should treat as equally important.

I compute it myself as `9 − log10(IC50 in nM)` rather than trusting ChEMBL's
`pchembl_value`, because it gives me one auditable code path with unit tests — and then I
cross-check against `pchembl_value` anyway. The largest disagreement across 6,430 records
was 0.0055 log units, which is rounding.

> **"Why median for replicates, and why 1.5 log units for discordance?"**

Median because it is robust to a single mis-transcribed or outlying assay, which is exactly
the failure mode in aggregated literature data; the mean would be dragged by one bad
record. The threshold is 1.5 log units because inter-laboratory reproducibility for the
same compound and target is empirically around 0.5 log units, so 0.5–1.0 is normal spread,
but a spread above 1.5 log — more than 30× — means the two numbers are not measuring the
same thing.

The important part is that the threshold is a config constant set before I looked at any
model performance. If I had tuned it to improve my R², that would be a form of fitting to
the test set.

> **"What would you never do here?"**

Take the most potent replicate value. It makes the dataset look cleaner, it biases every
label in one direction, and it is selection on the dependent variable. It also happens in
published work.

---

## Part 3 — Representation

> **"Explain Morgan fingerprints as if I didn't know them."**

For each atom you look at its neighbourhood out to a given bond radius — here radius 2 —
and hash that local environment to an integer. Collect all those integers for a molecule
and fold them into a fixed-length bit vector, here 2,048 bits. A set bit means "some
circular substructure environment that hashes here is present". Typical occupancy for these
molecules is about 60 of 2,048 bits, so the matrix is sparse and binary.

> **"Can you tell me which bit means what?"**

No, and I am careful not to claim it anywhere in the UI. The folding is many-to-one, so
several chemically unrelated environments can collide onto one bit. The Prediction Lab
shows which atom environment set a given bit, labelled as "what set this bit" rather than
"why this molecule is predicted potent", and the API response carries a note saying the
mapping is not mechanistic.

> **"Why keep stereochemistry? Most tutorials strip it."**

Because enantiomers are different molecules and can differ by orders of magnitude in
kinase potency. Flattening stereo merges them, which both corrupts labels and inflates
apparent duplicate agreement — you get a dataset that *looks* more self-consistent because
you destroyed the thing that distinguished the rows. The cost is that racemates and
resolved enantiomers stay as separate rows, which I accept and report. There is a test
specifically asserting that R- and S-alanine do not collapse to one structure.

> **"What about tautomers?"**

Not canonicalized, and I flag it as a known limitation. RDKit's tautomer canonicalization
is slow and can pick a form that differs from the one actually assayed. Since I already
group by standardized parent and ChEMBL's own `parent_molecule_chembl_id` unifies most
registrations, I judged the marginal benefit smaller than the risk of silently altering
structures. I have not quantified the residual effect, and I say so rather than implying I
have.

---

## Part 4 — Splitting and leakage (expect the most pressure here)

> **"Why a scaffold split?"**

Because a random split on this dataset is leakage by construction. With 287 compounds
sharing the 4-anilinoquinazoline core, a random split puts near-identical analogues on both
sides. The model interpolates within a series it has already seen and scores well while
having learned nothing transferable. The question a discovery team asks is "does this hold
on a scaffold we have not tested?", and only a scaffold split answers it.

> **"Quantify that."**

Same model family, same features, same hyper-parameters: random split gives test MAE 0.486
and R² 0.714; scaffold split gives 0.603 and 0.617. That is 0.097 R² and 0.118 log units of
pure optimism. I report both in the UI side by side, with the random split explicitly
labelled "secondary comparison only", because the contrast *is* a result.

> **"How do you know your split actually has no leakage?"**

Three layers. First, the splitter assigns whole scaffold groups and raises `LeakageError`
if any scaffold or compound appears in two splits — it is an exception, not a warning, so a
leaking split cannot reach evaluation. Second, `scripts/verify.py` re-derives the overlap
independently from the exported CSV, including an InChIKey check that would catch a
duplicate differing only in SMILES spelling; all three overlaps are zero. Third, there is a
negative-control test that constructs a deliberately broken split and asserts the detector
fires — otherwise I would only know the detector never complains, not that it works.

> **"Your split is 70/15/15 — did you hit that exactly?"**

Almost: 3,381 / 725 / 725, which is 70.0 / 15.0 / 15.0 percent. But that is approximate by
construction, because whole scaffold groups move together and cannot be divided. I assign
groups largest-first to whichever split is furthest below quota; placing the big groups
first is what lets the small ones fine-tune the proportions. Assigning groups randomly would
routinely drop a 287-compound group into the test split and blow 15% to 40%. The manifest
records realised counts, not target fractions, and the evaluation quotes the realised ones.

> **"How do I know the test compounds are really chemically distant, and not just
> labelled that way?"**

I measured it rather than asserting it. The median maximum Tanimoto similarity from a test
compound to its nearest training compound, and the fraction below 0.40, are both computed
and shown in the Model Arena. That turns "scaffold split" from a claim into a number.

> **"Where exactly could preprocessing have leaked, and how did you prevent it?"**

Every estimator is wrapped in a scikit-learn `Pipeline`, so any learned step — the scaler
for Ridge, in practice — is fitted inside each CV fold and never sees the fold it is scored
on. I also test it empirically: I fit on the same training rows twice while corrupting all
the held-out rows in between, and assert the fitted scale is identical. And the CV uses
scaffold-*grouped* folds, so even hyper-parameter selection is judged on unseen scaffolds;
plain KFold there would select whichever hyper-parameters interpolate best.

---

## Part 5 — Model and evaluation

> **"Why RandomForest? Why not a neural network or a graph neural network?"**

With roughly 3,400 training compounds and a 2,048-bit sparse binary feature vector, a
neural network has no information advantage and many more ways to fail silently. I compared
a median dummy, Ridge, a Tanimoto k-NN, RandomForest and HistGradientBoosting under
identical grouped folds — 17 configurations — and selected on mean CV MAE. RandomForest
won. If a GNN were the goal I would need far more data and a reason to believe the graph
structure carries information the fingerprint does not; I would also need to re-run this
entire evaluation to show it actually helps on scaffold-split data, which is often where
such claims evaporate.

> **"Why is k-NN in there?"**

Because Jaccard distance on binary vectors is exactly 1 − Tanimoto, so k-NN is a genuine
chemical-similarity lookup table. It is the most honest "did you just memorise the
training set?" baseline available. If a sophisticated model cannot beat nearest-neighbour
similarity search, it is not learning structure–activity relationships, it is doing
retrieval.

> **"Why select on MAE rather than R²?"**

MAE is on the scale of the quantity — "typically wrong by X log units" — is robust to the
handful of extreme-potency compounds, and does not move when a fold's label variance
changes. R² is a ratio against the variance of that particular sample, so it shifts when the
sample does, which makes it a poor selection criterion across folds with different
compositions.

> **"Your test R² is 0.617. Is that good?"**

It is honest, which matters more here. The number to compare against is the median dummy at
MAE 1.089: my 0.603 is a 45% reduction in typical error, so the model is clearly learning
something real. But I would not quote R² without the novelty breakdown, because R² is
measured against the test split's own label variance, and a scaffold-split test set can
have a narrower potency range than training, which shrinks the denominator and lowers R²
even when absolute errors are unchanged. That is why MAE and RMSE in log units are my
primary numbers.

> **"Why bootstrap over scaffold groups rather than compounds?"**

Because errors within an analogue series are strongly correlated: 50 analogues of one
scaffold do not carry 50 independent pieces of evidence. Resampling individual compounds
would badly understate the uncertainty. The scaffold group is the unit of independence, so
it is the unit I resample. The resulting 95% CI for test MAE is 0.535–0.683, which is wide,
and that width is the honest message.

---

## Part 6 — Applicability domain and uncertainty

> **"How does a user know whether to trust a prediction?"**

I do not give them a confidence score. I give them three things: the maximum Tanimoto
similarity to the training set, the novelty band that falls into, and **the model's measured
historical error on held-out compounds in that band**. So instead of "85% confident" the
user sees "this molecule is 0.82 similar to its nearest training compound; on held-out
compounds in that band the model's measured MAE was 0.49 log units over 297 compounds".
That is an empirical, falsifiable statement. They also get the five nearest training
compounds with their real measured values and ChEMBL links, so they can sanity-check
against real data.

> **"Why not report the RandomForest's tree variance as uncertainty?"**

Because it measures ensemble disagreement, not calibrated probability. Trees can agree
confidently and be confidently wrong, particularly out of domain, which is exactly when you
need the uncertainty estimate to work. I deliberately do not do it, and `DECISIONS.md` says
so.

> **"You do report conformal intervals. What's the guarantee?"**

Split conformal: take absolute residuals on the validation split, which the model never
trained on, and use their 90th percentile as a fixed half-width — here ±1.33 log units. The
guarantee is marginal coverage of 90% **under exchangeability** between the calibration
data and future queries.

And that assumption is precisely what a scaffold split breaks. So I measured coverage per
novelty band instead of quoting one number: 95.3% on near-duplicates, 93.9% on close
analogues, 87.9% on related, 82.8% on novel, and 72.5% on the most novel band. Overall it
is 89.8%, which looks fine and conceals the failure. That is why the UI never shows the
interval without its band.

> **"So your intervals don't work?"**

They work where their assumption holds and degrade predictably where it does not, and I
show exactly where that is. An interval presented without its assumption would be worse
than no interval, because it would be trusted.

---

## Part 7 — Engineering

> **"How is this reproducible?"**

Every run has a `run_id` encoding both a timestamp and a digest of the configuration, so
two runs with different filters cannot collide and a stale bundle cannot be mistaken for a
current one. Each run records tool versions, platform, git commit and dirty flag, the
SHA-256 of every input snapshot and output artifact, and the exact filters used. The split
manifest is written before any model is fitted. `make all` reproduces the whole thing from
a clean clone.

Determinism is tested, not assumed: identical standardized SMILES must give identical
predictions to within 1e-9, and the training script exits non-zero if that check fails.

> **"Why don't you ship the raw data?"**

ChEMBL is CC BY-SA 3.0. The responsible thing for a third-party project is to ship the
retrieval script and the content hashes rather than a copy of someone else's database.
`make fetch` regenerates the exact snapshots, and the recorded digests let you confirm you
got the same bytes.

> **"What are the security considerations in the API?"**

The model artifact loads only from a trusted local path, and the environment override is
checked to be inside the repository so it cannot be used for traversal; no user-supplied
data is ever unpickled. SMILES input is length-bounded, control-character-checked,
parsed server-side, element-whitelisted and heavy-atom-capped before it reaches the model.
There are no file uploads, no arbitrary URL fetching and no code execution. Rate limiting
is per client, and errors return typed JSON rather than a stack trace.

> **"Tell me about a bug you found."**

Browser verification caught one that no Python test would have. Python's `json.dumps`
writes a bare `NaN` token for non-finite floats, which Python can read back but
`JSON.parse` rejects outright — so the whole dashboard failed to load with "Unexpected
token 'N'". The NaN was legitimate: the median dummy predicts a constant, so its Spearman
correlation is genuinely undefined. The fix was a `json_safe` sanitiser mapping non-finite
values to `null`, plus `allow_nan=False` so an unsanitised value becomes a loud error
instead of a file that only breaks in someone's browser, plus a regression test and a CI
step that validates every bundle with a strict parser.

The second was a layout bug: grid items default to `min-width: auto`, so a panel containing
a wide table refused to shrink and pushed the whole page into horizontal scroll on a phone
— the inner scroll container never got the chance to scroll because its parent simply grew.

---

## Part 8 — Honest weaknesses

Have these ready. Being asked "what's wrong with it?" and having nothing is worse than
having a list.

1. **Censored data discarded.** Biggest scientific weakness. Tobit regression is the fix.
2. **Single target, single endpoint.** No evidence the novelty–error relationship transfers.
3. **Retrospective only.** A held-out literature compound is not a compound nobody has made.
4. **Mutants dropped rather than modelled.** A multi-task formulation would use that 23%.
5. **Tautomers not canonicalized**, effect unquantified.
6. **No cellular, selectivity or ADMET endpoint**, so nothing here speaks to whether a
   compound is a useful drug.
7. **`BAO_0000019` assays excluded for safety**, so the dataset is conservative, not maximal.
8. **Conformal coverage fails out of domain** — documented and measured, but still a
   limitation of the method as applied.

---

## Part 9 — Self-check quiz

Answer without looking. If you cannot, re-read the linked section.

1. What is pIC50 for an IC50 of 50 nM? *(→ §Data)*
2. Why is 1 nM a pIC50 of 9 and not 6?
3. What does `confidence_score=8` mean, and why is it excluded?
4. What fraction of raw EGFR IC50 records are mutant assays?
5. Name the one filter that removes cell-based assays, and say where that field lives.
6. Why can't that filter be applied in a single API call?
7. What is a Bemis–Murcko scaffold, and what does it return for ethanol?
8. Why are acyclic compounds pooled into one group instead of each being its own?
9. State the difference between a random split and a scaffold split in one sentence, and
   give the measured R² gap.
10. Why resample scaffold groups rather than compounds in the bootstrap?
11. What exactly does a 90% conformal interval guarantee, and under what assumption?
12. Why does that assumption fail here, and what is the measured coverage on the most novel
    band?
13. Why is MAE preferred to R² as the selection criterion?
14. What does a positive bias in the "very novel" band mean practically for a chemist?
15. Why is k-NN with Jaccard distance a meaningful baseline rather than a throwaway?
16. Give one reason not to strip stereochemistry and one cost of keeping it.
17. Why is the median used for replicates, and what would taking the most potent value be
    called?
18. What is the dataset's approximate noise floor, and how would you estimate it?
19. Name three things this model must not be used for.
20. If a reviewer said "your R² is only 0.62, that's weak" — what is your answer?

**Answer key for the two most likely to trip you up:**

*(1)* pIC50 = 9 − log10(50) = 9 − 1.699 = **7.30**.

*(18)* The replicate-spread distribution: compounds measured more than once disagree by a
median of about 0 and a 90th percentile well under the 1.5 log discordance cutoff. No model
can be systematically more accurate than the labels it learns from, so that spread is an
approximate floor on achievable error — which is worth saying when someone asks why the MAE
is not lower.

---

## Part 10 — Five-minute live walkthrough

1. **Overview (45 s).** Research question, 4,831 compounds, test MAE 0.603 vs baseline
   1.089, then immediately the novelty gradient. Lead with the limitation; it establishes
   that the rest of the numbers are trustworthy.
2. **Pipeline Studio (60 s).** Click the assay-filtering node. Show that counts come from
   the run manifest, and explain the `bao_format` join and why it needs two queries.
3. **Dataset (60 s).** The exclusion funnel, then the scaffold table — point at the
   4-anilinoquinazoline group with 287 compounds and say "this is why a random split would
   be meaningless".
4. **Model Arena (90 s).** The predicted-vs-measured scatter coloured by novelty; note that
   red points sit above the diagonal. Then the conformal coverage table: 95.3% down to
   72.5%. Then the random-vs-scaffold contrast.
5. **Prediction Lab (45 s).** Predict a molecule. Point at the novelty band, the historical
   MAE for that band, and the nearest analogues with real measured values. If the analogues
   span a wide potency range, say "that's an activity cliff — the prediction here is
   fragile".
6. **Close (30 s).** "The model is a RandomForest on fingerprints, which is deliberately
   unexciting. The work is in the curation and the evaluation, and the result I would defend
   is the novelty–error curve, not the headline MAE."
