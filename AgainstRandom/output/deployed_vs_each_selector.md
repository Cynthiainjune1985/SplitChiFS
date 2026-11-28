## Deployed against each selector, head-to-head

Paired by cancer, Wilcoxon signed-rank; Holm across the seven selectors. This replaces comparison against a class aggregate: the MEAN is dragged down by the weakest selectors and the BEST-of-seven is an oracle no user has.

| selector | n | mean diff | ours ahead | p | Holm |
|---|--:|--:|:--:|--:|:--:|
| Random-Forest | 19 | +0.0472 | 14/19 | 0.0028 | PASS |
| FBED | 19 | +0.0320 | 14/19 | 0.0028 | PASS |
| SurvMarker | 11 | +0.0803 | 9/11 | 0.0068 | PASS |
| RFE | 19 | +0.0248 | 12/19 | 0.0446 | fail |
| Univariate-Cox | 19 | +0.0229 | 12/19 | 0.0602 | fail |
| SES | 19 | +0.0196 | 12/19 | 0.1134 | fail |
| LASSO-Cox | 19 | +0.0204 | 11/19 | 0.1956 | fail |

**3 of 7 survive Holm.** The deployed panels are ahead of every selector on mean external C -- all seven differences are positive -- but significantly so against only Random-Forest, FBED, SurvMarker, and each of the seven beats them in at least one cancer.

**The aggregate comparison hid this.** The +0.026 against the class mean drew its significance from Random-Forest and FBED, the two weakest selectors. Against LASSO-Cox -- the standard a methods reviewer cares most about -- the difference is +0.018 in 11 of 19 cancers at p=0.33.

So the supportable claim is: ahead of all seven on average, significantly ahead of three, and not significantly ahead of LASSO-Cox, univariate Cox, RFE or SES. "Outperforms standard feature selection" is not supported by this table.

SurvMarker runs on fewer arms because it stops where no principal component is survival-associated; its subset is plausibly favourable and its margin should be read with that in mind.

