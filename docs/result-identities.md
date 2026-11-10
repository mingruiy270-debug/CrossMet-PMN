# Result identities and evidence limits

Choose the example by the biological task and the expression input. The software version is 0.7.0. For a given study, a supplied expression checkpoint and a fresh CEL fit have different input provenance.

| Identity | Ranking rows / dossiers | Meaning |
|---|---:|---|
| frozen_crc41258 |75,012 /69| Author-processed research input, not new CEL/RMA |
| frozen_pa1_main |257,026 /174| Frozen source task with applicable PD1 labels |
| frozen_op1_gse6988 |117,715 /876| Available-moderated external expression; complete ties retained |
| raw_crc_rma |75,012 /70| Separate actual refit; default labels absent |
| raw_pdac_rma |257,026 /174| Separate refit; no automatic frozen PA1 conclusions |
| raw_brca_specimen |86,730 /93| Specimen exploration; no formal donor inference or labels |

The three frozen examples total 449,753 rankings and 1,119 dossiers; repeated runs/methods do not add studies. Full paths, task, references, supported environment and redistribution states are in `../catalog.tsv`. Paths are relative to the project/distribution root, not an author's drive. Locally existing files are not automatically publicly distributed.

Identity fields include case_id, input_layer, schema_version, profile, references and admission/provenance. A refit receipt records an upstream fit; prepare does not independently reexecute that fit. Scientific inference is separate from candidate scores and eligibility.

## Receiver selection and binding evidence

The receiver average uses organ expression for the receptor units admitted to a ligand’s reference set. A unit can be one receptor or a required complex. Experimental evidence helps curate the set; confirmed binding does not add a numerical bonus. In the frozen CRC example, the `action` in a source record applies to the **named unit on that row**.

| Record | Experimental evidence | Treatment in the receiver average |
| --- | --- | --- |
| MXRA5 with AGER or AXL | The reviewed dental-pulp study measured cell proliferation and migration and left receptor identity unresolved. | Both network predictions remain among 14 units for MXRA5. The experimental study adds no separate term. |
| GDF15 with GFRAL and RET | GDF15 binds GFRAL. RET is required for signalling. | The GDF15 model uses GFRAL/RET as one required unit. Standalone GFRAL and RET entries are excluded to count the system once. |
| GDF15 with ERBB2 | The evidence cited for the GFRAL/RET system does not establish whether GDF15 binds ERBB2. | ERBB2 was excluded by the GDF15-specific restriction to the characterised system. |

**Reading the frozen records.** The supplied source snapshots retain the original row-level field `direct_binding_verified`. On the standalone GDF15–GFRAL row it reads `False`; the accepted GFRAL/RET unit reads `True`. The experimental binding target in both rows is GFRAL. Read these values together with `action` and `evidence_basis`. A removed standalone unit is not a negative binding assay. Supplementary Table S1d separates the experimental finding from the scoring action. The CRC–lung example gives MXRA5 an E2 classification and eligible rank 53; GDF15 qualifies as E1 even though its lung receiver contribution is zero.

## Evidence and reproducibility

Computed facts, rules, selected curated assertions and unreviewed evidence differ. A score bound is conditional on missing evidence under the frozen calculation, not a confidence interval or guarantee of rank after a future resource update. E1/E2 is not a causal label. Labels absent, known-empty labels and zero hits are different.

The CLI recomputes scores and shortlist metrics for the supplied processed inputs. The supporting tables provide the recorded simulation, resource-sensitivity, LCM and recurrence results with their units and source locators.

LCM measures epithelial versus stromal expression. Protein detection identifies measured material, and the recurrence signature compares patient groups in the specified cohort. The breast example tests specimen-level scoring using a fixed lung background.
