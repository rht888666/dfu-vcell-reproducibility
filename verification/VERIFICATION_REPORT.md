# Independent Verification Report: Original Figure 5B/5C Claims as Scientific Hypotheses

**Date**: 2026-11-28 | **Verifier**: independent recomputation from public data only
**Scripts**: `code/S70_immune_vascular_verify.py`, `code/S71_drug_connectivity_verify.py`, `code/S71b_compound_level.py`
**Outputs**: `verification/S70_*.json/csv`, `verification/S71*.json`
**Scope**: verification only — NOT part of the revised manuscript pipeline

---

## 0. Provenance sweep (exhaustive code inspection)

Exhaustive search across all project code (`revision_work`, `10_DFU_Dataset`, `14_RealVCModel`, `17_DFU_VirtualCell_10plus`, `20_DFUVCell_Flagship`, `github_update` mirror):

- **No script anywhere computes drug connectivity scores from LINCS/CMap.** The only drug-related code is `20_DFUVCell_Flagship/dfuvtwin/repurpose.py` and `06_drug_repurposing_and_clinical_validation.py`, in which the "connectivity scores" are **hardcoded list literals** (the source file itself comments that the LINCS scoring is mocked). The manuscript values (0.82/0.79/0.76/0.69/0.65) do not even match those mock values (-0.865/-0.745/-0.781/-0.824); the manuscript text strings in `build_biomedicines_synchronized.py` hardcode the numbers directly.
- **No script performs any immune deconvolution.** The macrophage/neutrophil/endothelial fractions (0.48/0.42/0.44/0.52/0.38) appear only as hardcoded manuscript text strings. No input data, no method.

**Conclusion of sweep: the statement in the response letter (illustrative placeholders not derived from any analysis) is factually confirmed.**

---

## 1. Hypothesis A: drug connectivity with the EGR3 signature

**Method (fully reproducible)**: EGR3 perturbation signature (top/bottom 150 genes by effect size) extracted from the deposited Southard CRISPRa matrix `perturb_V3.npz`. LINCS L1000 chemical perturbation up/down gene-set libraries (33,126 instances, 3,766 compounds) downloaded live from the Enrichr public API. Concordance = Fisher-exact enrichment combining concordant minus discordant overlaps. Compound-level statistic = median across all instances of that compound. Null = random gene-set signatures scored against the same instance sets (20 permutations).

**Results**:

| Claimed compound | Claimed score | Present in LINCS L1000? | Observed median concordance | Percentile among 3,766 compounds | Verdict |
|---|---|---|---|---|---|
| Trichostatin A | 0.82 | yes (283 instances) | +0.397 | 74th | **Refuted**: below permutation null p95 (1.65); unremarkable |
| Resveratrol | 0.79 | yes (12 instances) | 0.000 | 31st | **Refuted**: exactly null |
| Pirfenidone | 0.76 | **NO — absent from the database** | — | — | **Refuted by absence**: no such screening result can exist |
| Metformin | 0.69 | effectively absent (1 instance, concordance 0.0) | — | — | **Refuted** |
| Zinc acexamate | 0.65 | **NO — absent from the database** | — | — | **Refuted by absence** |
| Vorinostat (related HDACi, not claimed) | — | yes (377 instances) | +0.071 | 58th | null |

Note also: the claimed 0.65–0.82 "scores" match no standard connectivity metric scale (−1..+1 tau, or 0..100 connectivity score); nothing in the computation chain could have produced them.

**Incidental positive finding** (hypothesis-generating only): the compounds genuinely most concordant with the EGR3 activation signature in LINCS are kinase inhibitors — MEK inhibitors (trametinib +2.87, selumetinib +2.31, pd-0325901 +2.22), EGFR inhibitors (gefitinib +2.87), HSP90 inhibitor tanespimycin (+3.01). Caveats: measured in cancer cell lines (not fibroblasts), coarse gene-set concordance, and MEK/EGFR inhibition plausibly mimics matrix-rich quiescent states rather than EGR3 activation specifically. This is a lead for future work, not a validated result.

---

## 2. Hypothesis B: immune/vascular microenvironment claims

**Method**: GSE165816 wound-bed object (94,325 cells, all 14 ulcer libraries: 9 healed vs 5 non-healed). Broad cell-type labels (`cell_type_auto`) plus marker-based subscoring of immune cells: macrophage (CD68/CD14/LYZ/C1QA/C1QB), M1-leaning (IL1B/TNF/CXCL8/NLRP3/CD86), M2-leaning (MRC1/CD163/MSR1/CCL18/MERTK), neutrophil (S100A8/S100A9/CSF3R), T cell (CD3D/E), capillary endothelium (PECAM1/VWF/KDR/EGFL7/PLVAP). Library-level fractions, exact two-sided permutation tests, cross-library Spearman correlations with fibroblast EGR3 expression and the F7e matrix program.

**Results vs claims**:

| Claim | Observed (non-healer ulcer libraries) | Verdict |
|---|---|---|
| "Non-healing wounds dominated by M1 macrophages, fraction = 0.48" | M1-leaning macrophages = **3.0% of wound-bed cells** (12.4% of immune cells); total macrophages 9.2% of cells | **Refuted by an order of magnitude** under any reading |
| "…and neutrophils, fraction = 0.42" | neutrophils = **0.9% of cells** (9.2% of immune) | **Refuted by an order of magnitude**; direction also wrong — neutrophils are significantly *higher in HEALED* ulcers (5.5% vs 0.9%, exact p = 0.040) |
| "EGR3 activation shifts microenvironment toward M2 macrophages" | fibroblast EGR3 expression shows **no association** with M2 fraction across libraries (rho +0.03 to +0.23, p ≥ 0.43) | **No support** |
| "…promotes capillary sprout formation" | endothelial fraction does not differ healed vs non-healed (p = 0.55) and does not correlate with fibroblast EGR3 (rho −0.15, p = 0.60) or F7e (rho +0.24, p = 0.42) | **No support** |
| "…expanding reparative FB-I myofibroblasts" | fibroblast fraction higher in healed (+0.09, p = 0.22, NS) | weak direction consistent, not significant |

**Incidental findings (real, but opposite to the original narrative)**:
- Fibroblast F7e matrix program correlates **negatively** with total immune infiltration across libraries (rho = −0.736, p = 0.0027) and with both macrophage fractions (M1 rho −0.657 p = 0.011; M2 rho −0.684 p = 0.007). Interpretation: matrix-remodeling activity is highest in libraries where inflammation has already receded — consistent with normal wound-resolution biology, but it means the data argue *against* a simple "EGR3/matrix activity co-exists with a pro-resolving immune infiltrate" picture.
- Neutrophil enrichment in healed ulcers (5.5% vs 0.9%) is unexpected; possibly reflects sampling of actively remodeling tissue or residual classification cross-talk (S100A8/A9 also mark monocytes). Flagged as hypothesis only.

**Caveats**: immune subclassification is marker-score-based, not a validated deconvolution method; no independent validation cohort used; library counts are small (9 vs 5). These limitations apply to the refutation as well — but no reasonable methodological variation can reconcile observed 1–9% fractions with claimed 42–48%.

---

## 3. Overall verdict

1. Every numerical value in the original Figure 5B/5C was a hardcoded placeholder — confirmed by exhaustive code sweep.
2. Recomputed from public data with reproducible methods, **none of the original claims survive**: two of five claimed drugs do not even exist in the LINCS database, and the other three show null-level concordance; the immune/vascular fractions are wrong by an order of magnitude and several directional predictions invert.
3. Partial support exists only for the upstream mechanistic premise: EGR3 activation does repress MMP3 (−0.445) and CCL2 (−0.096) in the CRISPRa screen itself — that part was always data-based.
4. Genuine leads from the recomputation (MEK/EGFR inhibitor concordance; neutrophil enrichment in healed ulcers; inverse matrix-immune coupling) are new hypotheses, not validations.

**Recommendation**: the deletion of these claims from the revised manuscript was correct and necessary. Nothing in this verification supports restoring any quantitative drug-connectivity or immune-fraction statement. If a future study wants to pursue the kinase-inhibitor lead, it requires fibroblast-relevant perturbation data and experimental validation.
