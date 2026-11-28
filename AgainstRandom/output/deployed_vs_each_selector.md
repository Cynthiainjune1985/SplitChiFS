## Deployed against each selector, head-to-head

Paired by cancer, Wilcoxon signed-rank; Holm across the 6 selectors. This replaces comparison against a class aggregate: the MEAN is dragged down by the weakest selectors and the BEST-of-N is an oracle no user has. The cohort-quality gate is applied to every panel.

| selector | n | mean diff | ours ahead | p | Holm |
|---|--:|--:|:--:|--:|:--:|
| FBED | 19 | +0.0281 | 15/19 | 0.0014 | PASS |
| Random-Forest | 19 | +0.0430 | 15/19 | 0.0017 | PASS |
| RFE | 19 | +0.0215 | 12/19 | 0.0361 | fail |
| Univariate-Cox | 19 | +0.0199 | 12/19 | 0.0401 | fail |
| SES | 19 | +0.0165 | 13/19 | 0.0446 | fail |
| LASSO-Cox | 19 | +0.0169 | 12/19 | 0.1336 | fail |

**2 of 6 survive Holm.** The deployed panels are ahead of every selector on mean external C -- all 6 differences are positive -- but significantly so against only FBED and Random-Forest, and each selector beats them in at least one cancer.

**The aggregate comparison hid this.** The +0.024 against the class mean (14/19 cancers) drew its significance from the selectors the deployed panel beats by most. Against LASSO-Cox -- the standard a methods reviewer cares most about -- the difference is +0.017 in 12 of 19 cancers at p=0.13.

So the supportable claim is: ahead of all of the 6 on average, significantly ahead of FBED and Random-Forest, and not significantly ahead of RFE, Univariate-Cox, SES and LASSO-Cox. "Outperforms standard feature selection" is not supported by this table.

SurvMarker is not in this table: its scores (`output/survmarker_vs_ours.tsv`) are produced by `run_survmarker.py`, which needs `AgainstRandom/panels/`, and that folder is not in this package. An earlier run with those inputs reported SurvMarker at +0.080, 9/11, p = 0.0068; it cannot be regenerated from the package as shipped.

