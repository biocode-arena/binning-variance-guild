# Design card: variance-guild (binning-v2)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty.

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| MetaBAT2 | 0.095 | 0.071 |
| VAMB | 0.231 | 0.214 |
| SemiBin2 | 0.091 | 0.071 |
| QuickBin | 0.332 | 0.371 |
| CONCOCT | 0.261 | 0.214 |

QuickBin explains the largest share of this tool's components alone (0.371).

## Outside the library

RUS is 0.414: the slot-weighted share of this tool's components whose method no reference tool uses.

The reference tools score 0.429 to 0.714 against each other; this tool is below that range. Leave-one-out RUS of each reference, scored against the other references: MetaBAT2 0.429, VAMB 0.625, SemiBin2 0.438, QuickBin 0.714, CONCOCT 0.500. Each reference is scored against the other 4 references and this tool against all 5, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.000, related_in_field 0.000, textbook 0.367, none_recorded 0.048. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Components that no reference tool explains:

| Slot | Concept | Prior-art tier | Basis | Evidence |
|---|---|---|---|---|
| composition_features | `composition_features/linear_transform/discriminant_projection/within_contig_whitened` | textbook | Linear discriminant analysis (Fisher 1936); the between-class and within-class eigenproblem for several classes is credited to Rao (1948). | binner.py:48-48; binner.py:53-53; model.py:70-72; features.cpp:53-53; binner.py:51-51 |
| noise_model | `noise_model/depth_uncertainty/sampling_error_of_mean/delta_method_log` | textbook | Standard error of a mean and the delta method (standard statistics). | model.py:74-74; model.py:290-290; model.py:291-292; model.py:292-292 |
| noise_model | `noise_model/composition_uncertainty/length_dependent_variance/input_calibrated` | textbook | Multinomial sampling variance of k-mer frequencies falls with sequence length (standard statistics). | cluster.cpp:81-81; model.py:86-86; cluster.cpp:149-149; cluster.cpp:155-155; binner.py:52-52 |
| noise_model | `noise_model/composition_uncertainty/within_contig_covariance/unlisted` | none_recorded | - | features.cpp:64-64; model.py:82-82; model.py:83-83; model.py:240-240 |
| distance | `distance/noise_normalised_statistic/variance_weighted_sum/shift_shape_decomposition` | textbook | Chi-square type distance, squared differences divided by their variances (standard statistics). | cluster.cpp:76-76; cluster.cpp:78-80; cluster.cpp:88-88; cluster.cpp:90-90; cluster.cpp:14-14; cluster.cpp:12-12 |
| distance | `distance/noise_normalised_statistic/thresholded_test_statistics/per_df_z_tests` | textbook | z-tests against fixed thresholds (standard statistics). | model.py:146-146; model.py:151-151; model.py:147-147; model.py:150-150 |
| refinement | `refinement/merge/statistical_merge_test/threshold_tests` | textbook | Model selection by the Bayesian information criterion (Schwarz 1978). | model.py:471-475; model.py:155-155; model.py:187-190; model.py:196-196; model.py:177-177 |
| refinement | `refinement/split/mixture_model_split/two_component_em` | textbook | Splitting a cluster in two when a two-component Gaussian model has a better Bayesian information criterion, as in X-means (Pelleg and Moore 2000). | model.py:482-484; model.py:214-214; model.py:229-229; model.py:233-233; model.py:61-61 |

## Not measured

No unmapped items.

Slots in which the mapping found no component: graph_construction.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: claude-opus-5-5, prompt version extraction_v1, 259 anchors checked against the source.
- Mapper: claude-opus-5-5, prompt version mapping_v1.
- Ontology: ontology_v2.yaml, version 2, sha256 5a37c13c698f.
- Reference library: binning_sota_v2 (MetaBAT2, VAMB, SemiBin2, QuickBin, CONCOCT).
- Prior-art file: prior_art_v2.yaml, version 2, status draft.
