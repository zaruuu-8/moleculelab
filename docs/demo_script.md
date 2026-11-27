# 60–90 second screen-recording script

Record at 1440×900, light-off room, no cursor trails. Keep the API running
(`make api`) so the Prediction Lab is live. Total target: 80 seconds.

---

**[0:00–0:12] Overview — the question and the honest answer**

> "This is MoleculeLab. It asks one question: how well do molecular fingerprints predict
> biochemical EGFR inhibition on scaffolds the model has never seen?"

*Screen: the Overview hero. Let the four stat tiles land.*

> "4,831 compounds from ChEMBL. Held-out test error of 0.60 log units against a baseline
> of 1.09."

---

**[0:12–0:26] The limitation, deliberately first**

*Scroll slightly to the amber "honest headline" panel, then to Figure 1.*

> "But the average hides the finding. On chemistry that's nearly identical to training, the
> model is wrong by 0.41 log units. On genuinely novel scaffolds, 1.05 — and it
> over-predicts potency, which is the direction that wastes a chemist's time."

---

**[0:26–0:40] The leakage contrast**

*Scroll to Figure 2.*

> "Same model, same features, random split instead of scaffold split: 0.49 error and R²
> 0.71. That gap isn't model quality. It's near-identical analogues of each test compound
> sitting in the training set."

---

**[0:40–0:56] Pipeline Studio — the curation**

*Click Pipeline Studio. Click the "Assay / endpoint filtering" node.*

> "Every count here comes from the run manifest, not hard-coded. This node is the real
> work: ChEMBL's assay_type=B label admits 1,710 cell-based assays for this target, and
> 23% of the records are mutant EGFR. Neither can be filtered in a single API call, because
> those fields live on the assay record — so the pipeline downloads the assay table and
> joins locally."

---

**[0:56–1:12] Prediction Lab — a live prediction**

*Click Prediction Lab, click an example's "Predict this".*

> "Live inference from the saved model. You never get a bare number: you get the similarity
> to the nearest training compound, the band that falls into, and the model's measured
> historical error in that band. Plus the five nearest training compounds with their real
> measured values."

*Point at the analogue table.*

> "Here those analogues span four log units — an activity cliff. The prediction in this
> region is fragile, and the interface says so."

---

**[1:12–1:22] Close**

> "The model is a random forest on fingerprints, which is deliberately unexciting. The work
> is in the curation and the evaluation. Everything is reproducible from a clean clone, and
> every number on screen traces to one run ID."

*End on the Evidence tab showing the content digests.*
