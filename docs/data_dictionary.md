# Data dictionary

The [atlas downloads](../data/atlas/) and [supplementary CSVs](../manuscript_final/supplementary/) use the fields below. Fields with identical definitions are grouped. A blank cell means missing or not applicable. Source text identifiers and assay-specific metadata may retain a legacy literal such as nan or not_applicable. Booleans are True/False. CSV stores ratios and exponents without presentation rounding, while the workbook applies display formats.

An input variant record is one source CSV row. Eligible assays pass the A–C coverage and data-support criteria. Representative proteins are one selected eligible assay per UniProt identifier. Full-length rarity extrapolates across the full reference, regional rarity across the annotated or resolved experimental region, and positional rarity gives one site's contribution. Per-residue rarity divides full-length rarity by reference length. Primary labels are supplied by ProteinGym. The q10–q75 definitions use strict within-assay score cutoffs. Assay uncertainty derives from measurement and gap draws. Protein confidence intervals resample protein representatives.

## Inventory and identifiers

| Column(s) | Type and units | Definition and domain | Source / origin |
|---|---|---|---|
| dataset | text | Input collection, substitutions or indels | Phase 1 metadata |
| DMS_index | text | ProteinGym metadata row identifier | ProteinGym |
| assay_id | text | Stable ProteinGym DMS identifier | ProteinGym DMS_id |
| uniprot_id, protein_id | text | Metadata UniProt identifier and the atlas key assigned to that identifier | ProteinGym UniProt_ID / Phase 3 |
| protein_name | text | Metadata molecule name | ProteinGym |
| organism, taxon | text | Source organism and coarse taxon | ProteinGym |
| first_author, title, year | text, text, integer year | Study metadata | ProteinGym |
| study | text | First author and year for the β-lactamase table | Final join |
| sequence_hash | text, SHA-256 | Digest of the reference sequence | Phase 1 derived |
| sequence | text | Reference sequence field; blank in the committed reporting inventory | Phase 1 metadata |
| length_full, length_region | positive integer, residues | Length of full reference and resolved experimental region | Phase 1 derived |
| region_start, region_end | positive integer, residues | Inclusive one-based resolved bounds | Parser and Phase 1 |
| metadata_region | text | Region as recorded in metadata | ProteinGym |
| region_expanded | Boolean | Observed coordinates expanded the metadata interval | Parser derived |
| assay_type, assay_category | text | Activity, Binding, Expression, Fitness or Stability | Phase 1 category map |
| coarse_selection_type | text | Original coarse phenotype label, including OrganismalFitness | ProteinGym |
| selection_assay, experimental_phenotype, selection_type | text | Selection assay metadata (experimental_phenotype repeats selection_assay) and selection type | ProteinGym |
| raw_phenotype, raw_directionality | metadata text or number | Raw phenotype name and original score directionality annotation | ProteinGym |
| n_variants | nonnegative integer, rows | All assay input rows before parser filtering, for the selected assay in a protein row | Parser |
| n_unique_annotations | nonnegative integer, rows | Distinct accepted mutation strings tracked by the parser | Parser |
| n_single_mutants, n_single_mutants_region | nonnegative integer, substitutions | Retained unique site/alternate single substitutions overall and within region | Parser / Phase 1 |
| n_multiple_mutants | nonnegative integer, rows | Accepted rows with more than one parsed substitution token | Parser |
| n_single_positions, n_single_positions_region | nonnegative integer, sites | Unique observed single-substitution positions overall and within region | Phase 1 |
| n_observed_positions, n_observed_positions_region | nonnegative integer, sites | Unique positions represented in accepted single or multiple rows overall and within region | Phase 1 |
| n_complete_positions | nonnegative integer, sites | Intended 19-alternative count. The Phase 1 field in S2 counts occurrences in an array of unique positions and is zero. For complete-site counts, use the position records or Phase 2, which check the number of observed alternate residues directly. The S2 field does not determine eligibility or estimates. | Phase 1 inventory; implementation discrepancy documented |
| max_depth, n_distinct_depths | nonnegative integer, substitutions or depth levels | Maximum parsed depth and count of positive-count depths | Parser / Phase 1 |
| depth_counts | JSON object | Parsed depth to accepted row count | Phase 1 derived |
| functional_threshold, threshold_method | number in score units, text | Supplied metadata cutoff and binarization method. Primary uses the supplied class directly. | ProteinGym |
| binary_labels_present | Boolean | Inventory flag for supplied binary field | Phase 1 |
| n_functional_total, n_nonfunctional_total | nonnegative integer, rows | Count of valid positive score/label rows before annotation checks, and all rows minus that count | Parser / Phase 1 |
| functional_fraction | number [0,1] | n_functional_total divided by all variant rows | Phase 1 |
| n_functional_single, n_nonfunctional_single | nonnegative integer, substitutions | Positive and negative retained single substitutions | Phase 1 |
| single_functional_fraction | number [0,1] | Functional fraction among retained singles for the designated criterion | Phase 1 or Phase 2 |
| position_coverage_region, position_coverage_full, position_coverage | number [0,1] | Any accepted mutation coverage over region or full reference. Unsuffixed coverage is regional. | Phase 1 / model table join |
| single_position_coverage_region, single_position_coverage_full | number [0,1] | Coverage by single-substitution positions over region or full reference | Phase 1 |
| substitution_coverage_region, substitution_coverage_full | number [0,1] | Number of retained singles divided by 19 times region or reference length | Phase 1 |
| substitution_coverage | number [0,1] | Regional substitution coverage in assay/protein tables. At a position it is n_tested/19. | Phase 1 / Phase 2 |
| scan_scope | text | complete if single sites cover at least 95% of length, otherwise partial_region | Phase 1 |
| includes_multiple_mutants | Boolean | Multiple-mutant metadata indicator | ProteinGym |
| duplicate_single_annotations | nonnegative integer, records | Valid single-site/alternate duplicates skipped | Parser |
| invalid_annotations, invalid_examples | nonnegative integer, text | Rejected score/label or annotation rows and examples | Parser |
| sequence_checks, sequence_mismatches | nonnegative integer, records | Reconstructed sample and disagreement counts | Parser |
| beta_lactamase | Boolean | Case-insensitive lactamase substring in molecule name | Phase 1 |
| pdb_file, pdb_range | text | Associated structure file and range where supplied | ProteinGym |
| eligibility_tier, eligibility_reason | text | A–D ordered tier and rule explanation. Published eligible tables use A–C. | Phase 1 |
| duplicate_group, duplicate_group_size, is_duplicate_condition | text, integer, Boolean | Condition key (UniProt/region/coarse selection), number of matching assays, and size >1 flag | Phase 1 |
| n_assays_eligible, assay_ids_eligible | integer, text | Number and semicolon-separated identifiers of eligible assays for the representative protein | Phase 3 |
| representative_rank, is_selected_representative, is_primary_for_protein | positive integer, Boolean, Boolean | Eligible assay rank, rank-one indicator, and equivalent selection flag on the β-lactamase table | Final reporting / Phase 4 |

## Model outputs

R fields use base-ten log rarity units. Domain is nonnegative unless noted for differences. Assay intervals use 2.5% and 97.5% endpoints. Fields populated only for alternate models can be blank in the product table.

| Column(s) | Type and units | Definition and domain | Source / origin |
|---|---|---|---|
| rarity_model, model_status, model_description | text | Estimator ID, role and description; product is the primary assay model | Phase 3 |
| R_full, primary, R_region | number, R | Median assay draws for full reference (including primary alias) and resolved region | Product estimator / phase joins |
| R_ci_lower, R_ci_upper, R_full_ci_lower, R_full_ci_upper | number, R | Full-length assay uncertainty bounds | Product estimator |
| R_region_ci_lower, R_region_ci_upper | number, R | Regional assay uncertainty bounds | Product estimator |
| R_per_residue | number, R per residue | Full-length R / reference length | Product estimator |
| R_full_plugin, R_product_plugin, R_region_plugin | number, R | Product plug-in full and regional totals, before assay draw medians | Product estimator / Phase 3 |
| R_pooled_full, R_pooled_full_median | number, R | Full-length homogeneous pooled rarity from mean p, plug-in and replicate median | Product estimator |
| R_alphabet_full, R_alphabet_plugin, alphabet_product_difference | number, R | Alphabet-equivalent plug-in R and absolute numerical difference from the product plug-in | Phase 3 comparator |
| R_entropy_full, R_entropy_plugin_full | number, R | Entropy effective-alphabet comparison outputs, second field plug-in | Phase 3 comparator |
| R_multimutant_full, R_multimutant_model, R_multimutant_ci_lower, R_multimutant_ci_upper | numeric R, text, numeric R bounds | Selected depth-model comparison, model label and associated interval when available | Phase 3 comparator |
| decay_parameters, multi_selection, library_consistency_ratio, validation_score | text/JSON, text, number, number | Alternate model fit parameters, selection rule, library consistency and validation score where populated. Blank for product rows. | Phase 3 comparator |
| geometric_tolerance, mean_tolerance | number [0,1] | Geometric and arithmetic means of per-position uniform functional probability | Product estimator |
| mean_q | number [0,1] | Mean alternate-state tolerance | Product estimator |
| mean_functional_alphabet, geometric_functional_alphabet | number, effective letters | Arithmetic and geometric effective alphabet sizes for entropy-model comparison; blank in product assay rows | Phase 3 comparator |
| mean_substitution_coverage | number [0,1] | Mean n_tested/19 over observed positions | Phase 2 |
| extrapolation_horizon | nonnegative number, ratio | 0.95 times full length divided by max(1, maximum depth) | Phase 3 |
| n_positions, n_positions_region, n_unmeasured_full | nonnegative integer, sites | Observed positions overall and in region, and missing full-length sites | Phase 2 product |
| q10, q25, q50, q75 | number, R | Full-length assay rarity using score cutoffs at the indicated percentiles | Phase 2 sensitivity |
| threshold_label, threshold, threshold_a, threshold_b | text | One of q10, q25, primary, q50, q75. Paired change orders A then B. | Sensitivity configuration / reporting |
| threshold_description | text | Functional class definition description | Phase 2 |
| threshold_value | number, assay score | Quantile cutoff, or supplied metadata cutoff for primary | Phase 2 |
| uses_supplied_labels | Boolean | Definition uses ProteinGym binary labels | Phase 2 |
| n_single, bootstrap_n | nonnegative integer | Retained singles and replicate number | Phase 2 |
| R_ge_77, above_axe_full, above_axe_150 | Boolean | Inclusive 77 threshold at full length or respective scale | Phase 4 / final reporting |
| axe_delta_full, axe_delta_150, axe_ratio_full | number, signed R or ratio | Full-length or projected R minus 77, or full-length R divided by 77 | Phase 4 |
| R_150_projection, R_region_150_projection | number, R | 150 times full-length or regional rarity per residue | Phase 3 / Phase 4 |
| R_150_ci_lower, R_150_ci_upper | number, R | Full-length interval multiplied by 150/L | Final reporting |
| atlas_percentile, percentile_full, percentile_150 | number, percent [0,100] | Inclusive empirical atlas rank of the queried rarity at matching scale | Derived atlas / Phase 4 |

## Position tables

| Column(s) | Type and units | Definition and domain | Source / origin |
|---|---|---|---|
| example | text | TEM β-lactamase, GFP or ubiquitin profile label | Final reporting |
| position, reference_aa | integer (one-based residue), text | Reference coordinate and residue | Phase 2 |
| n_tested, n_functional | integer [0,19], letters | Alternate residues measured and functional | Phase 2 counts |
| q_alt, q_lower, q_upper, q_sd | number [0,1] | Fitted alternate tolerance, beta interval and estimated SD | Original position estimator |
| p_uniform, p_sd | number [0,1] | Uniform functional letter probability and SD | Original position estimator |
| R_position, k_alphabet | number, R or effective letters | Negative log10(p_uniform) and 1 + 19q_alt | Original position estimator |
| complete_coverage, in_region | Boolean | 19 alternatives tested and within resolved bounds | Phase 2 |
| n_observed, sum_observed_R, median_position_R | integer, number, number | Number of observed in-region sites, total and median of their R contributions | Final position summaries |
| gini | number [0,1] | Gini coefficient of observed position contributions | Final position summaries |
| top_10_pct_contribution_pct, top_20_pct_contribution_pct, top_50_pct_contribution_pct | number, percent | Interpolated cumulative rarity share at top fraction of positions | Final position summaries |

## Summary statistics, tests and reporting

| Column(s) | Type and units | Definition and domain | Source / origin |
|---|---|---|---|
| category, category_a, category_b | text | Phenotype, overall when used as scope, or ordered comparison phenotypes | Final grouping |
| n, n_a, n_b, n_proteins, denominator | nonnegative integer, records | Sample sizes or denominator for the test or proportion | Final aggregation / original Phase 4 |
| n_assays, n_nonzero | nonnegative integer | Number of TEM assays or nonzero within-protein paired contrasts | Final aggregation |
| n_ge_77, n_ge_77_a, n_ge_77_b, n_below_77 | nonnegative integer | Counts at or above cutoff by scope, or below cutoff | Final aggregation |
| atlas_denominator, atlas_ge_77_denominator | nonnegative integer | Atlas size and total cutoff-positive atlas size | Final aggregation |
| pct_ge_77, pct_atlas, pct_of_atlas_ge_77 | number, percent [0,100] | Share meeting threshold, share of entire atlas, or share of all atlas proteins meeting threshold | Final aggregation |
| wilson_lower, wilson_upper | number, percent | Wilson 95% intervals on R ≥ 77 share | Final aggregation |
| pct_ci_lower, pct_ci_upper | number, percent | Original Phase 4 bootstrap proportion interval | Phase 4 |
| median_R, mean_R, sd_R, q10_R, q25_R, q75_R, q90_R, IQR_R | number, R | Descriptive distribution statistics. Paired table uses signed differences; SD uses population divisor. | Final aggregation |
| median_R_full, q25_R_full, q75_R_full, median_R_pooled | number, R | Original full-length median and quartiles or pooled-model median summary | Phase 4 |
| median_delta_R | number, signed R | Median paired R_B − R_A | Final aggregation |
| median_R_per_residue, per_residue_ci_lower, per_residue_ci_upper | number, R per residue | Median R/L and protein-bootstrap interval endpoints | Phase 4 or final aggregation |
| median_ci_lower, median_ci_upper | number, R | Protein-bootstrap median interval, including paired differences where applicable | Phase 4 or final aggregation |
| outcome, variable, metric | text | Model outcome, explanatory variable or summary identifier | Analysis/reporting |
| estimate | number, metric-specific | Original summary point value | Phase 4 |
| rho, spearman_rho, pearson_r | number [-1,1] | Rank or Pearson correlation coefficients | SciPy |
| ci_lower, ci_upper | number, metric-specific | Interval endpoints for the matching estimate or correlation | Bootstrap or source summary |
| test, method | text | Test name and computation branch where applicable | Final reporting |
| statistic, df | number, integer | Named test statistic and degrees of freedom where applicable | Final reporting / SciPy |
| p_value, p_value_holm, spearman_p, pearson_p | number [0,1] | Raw or Holm-adjusted significance probability | SciPy and final adjustment |
| epsilon_squared, cramers_v, cliffs_delta | number | Rank omnibus effect, contingency association and signed rank dominance in [-1,1] for Cliff's delta | Final reporting |
| odds_ratio_conditional, odds_ci_lower, odds_ci_upper | nonnegative number | Conditional odds ratio A vs B and exact conditional interval | SciPy |
| min_expected, enumerated_tables, valid_bootstrap_draws | nonnegative number or integer | Minimum expected cell, fixed-margin table count, and nonconstant Spearman resample count | Final reporting |
| R_min, R_median, R_max, R_mean, R_sd | number, R | Full-length TEM descriptive summaries; sample SD | Final reporting |
| projected_min, projected_median, projected_max, projected_mean, projected_sd | number, R | TEM 150-residue descriptive summaries; sample SD | Final reporting |
| result_id, section, figure_panel, source_table, unit | text | Key Numbers row ID, manuscript section, panel, relative source path and value units | Results generator |
| value, sample_size | numeric | Key Numbers estimate and sample size for its declared metric | Results generator |
| reference_value, recomputed_value, difference | number, metric-specific | Expected headline, recalculated headline and signed difference | Reconciliation |
| status, source_file, notes | text | Headline reconciliation outcome, originating path and interpretation | Reconciliation |

[Methodology](methodology.md) · [Source snapshots and checksums](data_provenance.md)

## Supplementary tables S9–S12

The [S9–S12 captions](../manuscript_final/supplementary/DISCUSSION_SUPPLEMENTARY_CAPTIONS.md) define each worksheet and the complete calculation and missing-value conventions. In paired columns, prefixes a_ and b_ attach the corresponding definitions to the first and second assay.

| Column(s) | Type and units | Definition and domain |
| --- | --- | --- |
| R_80 | R | 80 times the full-length rarity per residue |
| IQR, minimum, median, maximum | R or R per residue | Upper minus lower quartile, minimum, median and maximum of the named summary metric |
| uniprot_accession, publication_doi, binding_construct | text | Resolved UniProt accession, publication identifier and recorded domain or construct |
| is_72_residue_example, is_representative, is_tsuboyama_2023 | Boolean | Membership in the five selected 72-residue domains, the protein-level atlas and the Tsuboyama stability series, respectively |
| assay_a, assay_b | text | Ordered ProteinGym identifiers of the two assays |
| a_uniprot_id, b_uniprot_id, a_uniprot_accession, b_uniprot_accession, a_protein_name, b_protein_name, a_assay_type, b_assay_type, a_sequence_hash, b_sequence_hash | text | Side-specific frozen protein keys, resolved accessions, names, categories and target hashes |
| a_representative, b_representative, same_region_bounds | Boolean | Side-specific representative membership and equality of both resolved scan boundaries |
| a_selection_assay, b_selection_assay, a_raw_phenotype, b_raw_phenotype, a_raw_directionality, b_raw_directionality, a_discussion_assay_description, b_discussion_assay_description, a_functional_threshold, b_functional_threshold, a_threshold_method, b_threshold_method | metadata | Side-specific selection, imported readout, orientation, experimental description, cutoff and cutoff method |
| a_metadata_region, b_metadata_region, a_region_start, b_region_start, a_region_end, b_region_end, a_length_region, b_length_region, a_length_full, b_length_full | interval or residues | Side-specific original scan text, one-based scan bounds, scan length and reference length |
| a_n_positions_region, b_n_positions_region, a_single_position_coverage_region, b_single_position_coverage_region, a_substitution_coverage_region, b_substitution_coverage_region | count or fraction | Side-specific measured sites, fraction of region/sites observed, and fraction of single-substitution opportunities observed |
| a_R_full, b_R_full, a_R_region, b_R_region, a_R_per_residue, b_R_per_residue, a_q10, b_q10, a_q25, b_q25, a_q50, b_q50, a_q75, b_q75 | R or R per residue | Side-specific primary full, regional, per-residue and alternative-cutoff full-length rarity |
| delta_b_minus_a_R_full, delta_b_minus_a_R_per_residue, delta_b_minus_a_R_region, delta_b_minus_a_q10, delta_b_minus_a_q25, delta_b_minus_a_q50, delta_b_minus_a_q75 | signed R or R per residue | B minus A on the indicated scale and cutoff |
| shared_positions, positions_only_a, positions_only_b, shared_fraction_of_a, shared_fraction_of_b | count or fraction | Measured positions shared or exclusive to each side and the shared proportion of each side's measured set |
| shared_sum_R_a, shared_sum_R_b | R | Sum of the observed positional rarity across shared sites for the named side |
| paired_a1_b1, paired_a1_b0, paired_a0_b1, paired_a0_b0, shared_substitutions, discordant_substitutions | count | Both pass, only A passes, only B passes, neither passes, total and off-diagonal total for observed shared variants |
| discordant_fraction, comparability | fraction, text | Off-diagonal fraction among paired variants and experimental comparison limitations |
| scan_position, rarity_rank, cumulative_measured_rarity_pct, top_5_pct_contribution_pct | integer or percent | One-based scan coordinate, descending rank, cumulative observed sum as percentage, and fractionally interpolated top-five-percent share |
| depth, n_multi, all_depth_two_n, matched_double_n | count | Number of substitutions, validated multi-mutants, all GFP depth-two records and GFP doubles with both singles measured |
| observed, mean_predicted, calibration_ratio, absolute_gap_pp | fraction, ratio or percentage points | Observed pass rate, mean prediction, observed divided by predicted and absolute percentage-point gap |
| auc, brier, brier_baseline, brier_skill, log_loss, calibration_slope | numeric | ROC area, probability squared error, constant-prediction Brier baseline, skill against baseline, binary cross-entropy and logistic calibration slope |
| scope | text | GFP or pooled validation population |
| mutant, single_1, single_2, DMS_score_bin, passing_singles | identifier or count | Archived variant identifier, constituent single labels, observed double label and number of passing constituents |

## Companion assay metadata and positional profiles

| Column(s) | Type and units | Definition |
| --- | --- | --- |
| uniprot_accession_source, publication_doi_source | text | Source used to resolve the accession or DOI |
| publication_url, publication_year_correction | text or year | Resolved publication link and verified year correction when different from the metadata |
| binding_partner, binding_readout, binding_interface_evidence, binding_abundance_folding_control, assay_description | text | Documented interaction partner, measurement, structural evidence, abundance or folding controls, and experimental description |
| observed_pass_alternatives_plus_reference | count | Measured passing alternatives plus the reference state |
| cumulative_rarity_pct | percent | Sum of archived in-region position exponents through the given descending rank, divided by total measured positional rarity and multiplied by 100 |

## Multi-substitution analysis (S13)

| Column(s) | Type and units | Definition |
| --- | --- | --- |
| signed_gap_pp, absolute_gap_pp, predicted_to_observed | percentage points or ratio | 100 × (mean predicted minus observed functional fraction), its magnitude, and mean predicted divided by observed where observed is positive |
| n_unique_sequences, n_all_singles_measured, all_singles_measured_fraction, n_with_imputed_sites | counts or fraction | Distinct unordered substitution sets within assay; records with every exact constituent in the measured singles; its fraction; records with at least one site using the S12 fallback |
| observed_complete, predicted_complete | fractions | Observed and mean position-factorised functional retention restricted to records with all exact constituents measured |
| n_site_deletions, delete_site_observed_min, delete_site_observed_max, delete_site_predicted_min, delete_site_predicted_max, delete_site_gap_pp_min, delete_site_gap_pp_max | count, fractions, percentage points | Number of admissible reference-site deletions and extrema after dropping every record touching one such site. At least half the records must remain. |
| depth_from, depth_to, n_from, n_to, n_depths, minimum_records | counts | Starting and ending mutation depth, record counts at each end, number of eligible depths and minimum record count per depth |
| gap_from_pp, gap_to_pp, change_pp, median_change_pp, mean_protein_change_pp, slope_pp_per_depth | percentage points or percentage points per substitution | Signed gaps at two depths, their difference, median change over assays, mean of protein-level changes and unweighted linear slope across eligible depths |
| weighting, coverage_subset, n_positive, n_negative, protein_sign_p | text, count or probability | Aggregation unit, coverage restriction, number of positive and negative assays and two-sided sign test on protein means excluding exact ties |
| both_singles_pass, n_discordant, n_constituent_group, conditional_fraction, is_discordant | Boolean, count or fraction | Whether both singles pass, number with double outcome differing from the both-pass rule, records in the constituent class, fraction conditional on that class, and discordance indicator |
| single_a, single_b, score_a, score_b, double_score, median_abs_score_margin | text or native score units | Single identifiers, their stored scores, double score and median absolute distance of the double score from the nominal ProteinGym cutoff |

## Continuous score and matched-cohort analysis (S14)

| Column(s) | Type and units | Definition |
| --- | --- | --- |
| n_both, n_other, losses, retentions, net_deficit | counts | Matched doubles with two passing singles, complementary matched doubles, unexpected losses, unexpected retentions and losses minus retentions |
| loss_rate, retention_rate, conditional_gap_pp, net_deficit_pp | fraction or percentage points | Losses divided by n_both, retentions divided by n_other, 100 times their difference and 100 times net deficit divided by all matched doubles |
| n_protein_positive, n_protein_negative | counts | Number of protein keys with a positive or negative mean of the named metric |
| null_model, anchor_source, eligibility_note, score_limitations | text | Tested score null, provenance of the scale-compatible WT anchor, reason for exclusion where applicable, and relevant score limitations |
| reference_score, reference_score_spread, floor_score | native score units | WT score or score-space anchor, reported GFP WT spread and published GB1 censoring floor or GFP single-score background proxy |
| n_evaluable_doubles, n_with_source_spread, n_discordant_with_source_spread, n_excluded | counts | Doubles with joined scores, GFP doubles with all source spread estimates, GFP discordants with all spreads and records excluded by a particular score screen |
| fold_cut, effect_cut, effect_unit, margin_fold, margin_score, uncertainty_rule | ratios, native units or text | Effect-size fold change and its equivalent in the score units, effect units, nominal cutoff margin on fold and native scales and threshold uncertainty screen |
| mean_residual, median_residual, q05_residual, q25_residual, q75_residual, q95_residual, delete_site_mean_min, delete_site_mean_max | native score units | Observed minus additive-null residual summary and extrema of its mean after deleting all records involving a single site, retaining at least half the records |
| n_substantial_negative, n_substantial_positive, negative_fraction, positive_fraction, substantial_negative_fraction, substantial_positive_fraction | counts or fractions | Counts and proportions beyond specified effect-size cutoffs and proportions by residual sign |
| classification, expected_score, residual | text or score units | Threshold decomposition outcome, null prediction and observed minus predicted score |

## Depth-scaling analysis (S15)

| Column(s) | Type and units | Definition |
| --- | --- | --- |
| additional_R | log10 ratio | Log10 predicted divided by observed retention. Blank if observed is zero; the zero count still contributes to likelihood fits. |
| minimum_depths, dependence_rho, fit_scope | integer, fraction or text | Minimum qualifying depth cells, stipulated within-cell dependence discount, and analysis or sensitivity scope |
| target, model | text | Observed retention or actual position-factorised target, and mathematical candidate |
| coefficient_1, coefficient_2, coefficient_1_min, coefficient_1_max, coefficient_2_min, coefficient_2_max | model-specific | Coefficient estimates and extrema of leave-one-depth-out fits. Exponential λ uses natural log; the rarity coefficients use log10. For the combined model the coefficients are linear and pairwise, in that order. |
| beta, beta_min, beta_max, boundary_fit, shape_identifiable | numeric or Boolean | Shape exponent, its leave-one-depth-out range, numerical or probability-bound flag, and whether the full fit is interior with nonzero amplitude |
| mean_cv_excess_loss, fitted_excess_loss, cv_excess_loss, fitted_fraction, median_cv_excess_loss, generalised_cv_gain | nats per record or fraction | Depth-averaged held-out excess log loss, weighted fitted excess loss, held-out loss at one depth, fitted probability, median protein predictive loss, and the improvement of generalised over exponential prediction |
| n_identified, n_accelerating, n_stable_acceleration, n_observed_lower, n_observed_higher, n_beta_larger, n_beta_smaller, n_cv_wins | counts of protein keys | Interpretable paired shape estimates, observed shape above one, observed shape above one in all deletion fits with an interior full fit, mean signed discrepancy above and below zero, observed shape above and below the reference shape, and lowest held-out loss for the model |
