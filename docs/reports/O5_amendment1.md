# O5 Amendment 1 — original vs subtype-centered networks

Rule (pre-declared in docs/O5_network_protocol.md): adopt subtype-centered iff
(a) higher median cross-fold containment AND (b) lower SD of module counts across LODO folds.

|                  |   final_modules |   final_grey | fold_module_counts   |   sd_module_counts |   median_containment |   min_fold_median_containment |
|:-----------------|----------------:|-------------:|:---------------------|-------------------:|---------------------:|------------------------------:|
| original         |              17 |         1712 | [15, 19, 20, 6]      |            6.37704 |             0.668341 |                      0.630081 |
| subtype_centered |              10 |         3137 | [13, 10, 12, 4]      |            4.03113 |             0.735939 |                      0.700914 |

(a) containment higher: **True**; (b) module-count SD lower: **True**
→ **Decision: `subtype_centered`**

## Caveats (recorded after applying the rule; decision unchanged)
1. **Explanation only partly right.** The fold holding out GSE341672 is still the coarsest
   (4 modules vs 10–13). Subtype mix was not the only cause; that fold also has only one
   fresh-frozen study (with two FFPE), so data quality likely contributes.
2. **Criteria partly mechanical.** Containment rises when fold modules are coarser, and the SD of
   module counts shrinks with fewer modules overall. Coefficient of variation of module counts
   is about equal (original 0.42, centered 0.41). The pre-declared rule did not anticipate this.
3. **More unassigned genes:** 3,137 of 5,000 grey (vs 1,712). Removing between-subtype differences
   leaves weaker co-expression.
4. **By design, subtype-defining programs disappear** (ER/luminal, basal keratins); subtype enters
   the models as a covariate (R1). Cost: within-HR+ variation in ER signalling has no module —
   acceptable because HR+/HER2- results are descriptive only (16 pCR events).

Centered final modules (top hubs): immune (NCKAP1L, ITGAL, LCK), proliferation (CEP55, BUB1,
KIF14), EMT/stroma (ZEB1, FHL1), cilia (CFAP69, DNAAF1), CAF (FAP, ADAMTS12, CDH11),
fibroblast (OLFML3, SNAI2; CLEC11A, ID3), endothelium (CD34, TIE1, FLT4), interferon /
inflammatory (CXCL11, TNF, IDO1).
