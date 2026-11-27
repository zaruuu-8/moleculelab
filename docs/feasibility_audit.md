# Milestone A — Target and data feasibility audit

All numbers below were obtained from live ChEMBL web-service calls. Nothing here is
estimated or recalled from memory. Re-run with `make audit` to regenerate.

- **ChEMBL release:** `ChEMBL_37`, release date `2026-05-01`
- **API root:** `https://www.ebi.ac.uk/chembl/api/data/`
- **Audit date:** 2026-11-27
- **Status endpoint:** `UP`, 24,527,044 activities, 2,921,148 distinct compounds

## A2 — Target identity

`GET /target/CHEMBL203.json`

| Field | Value |
|---|---|
| `target_chembl_id` | `CHEMBL203` |
| `pref_name` | Epidermal growth factor receptor |
| `target_type` | `SINGLE PROTEIN` |
| `organism` | Homo sapiens |
| `species_group_flag` | `False` |
| component accession | `P00533` (UniProt) |

The brief proposed CHEMBL203 / P00533 as a *candidate*. Both halves of that mapping are
confirmed, and the target is a single protein rather than a complex or family, which is a
precondition for treating the records as one biochemical endpoint.

## A3 — Confidence score semantics (verified, not assumed)

Queried the assay endpoint per score rather than trusting documentation from memory:

| `confidence_score` | `confidence_description` | `relationship_type` | assays for CHEMBL203 |
|---|---|---|---|
| 9 | Direct single protein target assigned | `D` | 5,237 |
| 8 | Homologous single protein target assigned | `H` | 729 |
| 7–0 | — | — | 0 |

**Consequence:** score 8 means the activity was measured against a *homologous* protein and
attributed to human EGFR by inference. Mixing it with directly-assigned measurements would
silently blend species/paralogue data into a "human EGFR" label. We require **score 9 only**.

## A4 — Activity filter funnel (live counts)

Applied cumulatively to `/activity.json`, `target_chembl_id=CHEMBL203`:

| Step | Filter added | Records remaining |
|---|---|---|
| 1 | (all EGFR activities) | 58,847 |
| 2 | `standard_type=IC50` | 26,600 |
| 3 | `standard_units=nM` | 25,244 |
| 4 | `standard_relation='='` | 19,646 |
| 5 | `assay_type=B` | 18,381 |
| 6 | `standard_value > 0` | 18,380 |
| 7 | `data_validity_comment is null` | 18,123 |
| 8 | `target_organism='Homo sapiens'` | 18,123 |

Step 4 removes 5,598 censored records (`>`, `<`, `>=`…). These are *not* missing data — they
are real measurements whose value is only bounded. Treating ">10000 nM" as "10000 nM" would
inject a systematic bias toward apparent potency, so they are excluded from the regression
rather than coerced. Step 7's `data_validity_comment` catches ChEMBL's own flags such as
"Potential author error" and "Outside typical range".

## A5 — Contamination that `assay_type=B` does **not** remove

This is the central data-quality finding of the audit, and it contradicts the naive recipe
used by many tutorials.

**Mutant variants.** Of the 18,123 records surviving step 8:

| `assay_variant_mutation` | Records | Share |
|---|---|---|
| null (wild-type context) | 13,896 | 76.7% |
| non-null (e.g. T790M, L858R, del19) | 4,227 | **23.3%** |

Nearly a quarter of "EGFR IC50" records are measured against *mutant* EGFR. A compound can
be potent on L858R and weak on wild-type — that is the entire basis of the EGFR inhibitor
generations. Pooling them produces one SMILES carrying contradictory labels and a model that
learns the average of two different biological questions.

**Assay format.** Among assays with `confidence_score=9` **and** `assay_type=B`:

| `bao_format` | `bao_label` | Assays |
|---|---|---|
| `BAO_0000357` | single protein format | 2,445 |
| `BAO_0000219` | **cell-based format** | **1,710** |
| `BAO_0000019` | assay format (unspecified) | 617 |
| `BAO_0000221` | tissue-based format | 8 |

`assay_type=B` ("Binding") is a coarse curator label and admits 1,710 cell-based assays.
A cellular IC50 convolves target inhibition with membrane permeability, efflux, serum-protein
binding and intracellular ATP concentration; it is typically 10–100× the biochemical value and
has a different error structure. We therefore require `bao_format = BAO_0000357`.

## A6 — Required two-stage retrieval

`bao_format` and `confidence_score` live on the **assay** record and the API rejects them as
activity filters:

```
GET /activity.json?...&bao_format=BAO_0000357
→ {"error_message": "The 'bao_format' field does not allow filtering."}
```

So eligibility cannot be expressed in a single query. The pipeline instead:

1. fetches every assay for the target and keeps those with `confidence_score=9`,
   `assay_type=B`, `bao_format=BAO_0000357`, `relationship_type=D`, no `variant_sequence`;
2. fetches activities with the filters that *are* supported server-side;
3. inner-joins on `assay_chembl_id` and drops any record whose assay is not eligible.

Both snapshots are written to disk with a SHA-256 digest so the join is reproducible.

## Feasibility verdict

**Proceed with CHEMBL203 / P00533, biochemical IC50, wild-type, single-protein format.**

The audit's acceptance thresholds (≥1,500 records, ≥800 compounds after curation) are met
with substantial margin — see `reports/report.md` for the realised post-curation counts. No
target substitution or scope narrowing was required.
