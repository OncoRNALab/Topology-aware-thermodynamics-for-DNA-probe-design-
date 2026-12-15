README — supplementary tables (S1–S19)
======================================

One CSV per supplementary table of the manuscript. Column names are written in
plain language; every table is also described in the manuscript's "Supporting
information captions" list. Temperatures are in degrees Celsius (temp_C), salt
concentrations in millimolar (salt_mM), free energies in kcal/mol, and R² is
the squared correlation between a model's score and the measured log10
selectivity. Seeds: bootstrap 42 (2,000 resamples), tie-break draws 7 (1,000),
Monte Carlo 11 (200).

S1_sensitivity_partA.csv
  Part A: the primary R², calibration slope and probe-ranking agreement (Spearman)
  recalculated under alternative scoring conventions. Each row states in plain
  language what it tests: keeping only the most stable island, where the initiation
  cost is charged, and how many outermost base pairs of each island are discounted
  (terminal fraying).
S1_sensitivity_partB_resampling.csv
  Part B: the primary R² over 200 random perturbations of the NN stacking parameters
  (uncertainty 0.1 kcal/mol per motif, seed 11); the 95% interval and the rank
  agreement with the nominal scores show no conclusion changes.
S2_evidence_map.csv
  For every reanalysed dataset: where it came from, what was measured, what was
  held constant, and which manuscript section uses it.
S3_definitions.csv
  Every symbol and term used in the manuscript and the tables, one-line definitions.
S4_deng_even_random_aggregate.csv
  Deng/Zhou 50-mer data: relative signal (mismatch / perfect match) for evenly
  versus randomly distributed mismatches, per mismatch count.
S5_deng_mpdnn_improvement.csv
  The same study: measured signal with and without its position-aware correction.
S6_implementations_partA.csv
  R² of each independent scoring program against measured selectivity, with
  bootstrap 95% confidence intervals.
S6_implementations_partB_pairwise.csv
  How strongly the scoring programs agree with one another (pairwise correlations).
S6_implementations_partC_scalar_reproduction.csv
  Check that the published NN model reproduces the scalar free-energy column
  shipped with the panels, under each optional correction.
S6_implementations_partD_register_constrained.csv
  The folding program forced to the designed alignment register instead of its
  own choice: correlations with the published NN column and R² versus measurement.
S6_partC_residual_check.csv
  Per-duplex residuals behind the part C reproduction check.
S6_partD_per_probe_KRAS.csv, S6_partD_per_probe_BRAF.csv
  Per-probe folding free energies (mutant and wildtype targets, kcal/mol), the
  designed-register free-energy change, the published NN model's free-energy
  change, and the measured log10 selectivity.
S7_seringhaus_reconstruction.csv
  Seringhaus 36-mer tiling: centred versus staggered mismatch placement at the
  same mismatch count, with fitted relative signal loss (fraction of perfect-match signal).
S8_rennie_summary.csv
  Rennie 60-mer study: signal as a function of the longest unbroken matched run.
S9_mechanistic_thermodynamic_bridge.csv
  Scalar duplex free energy versus measured signal on unconstrained probe sets
  (the link between the two evidence layers).
S10_stringency_calibration.csv
  For each temperature/salt condition, the published mismatch count that reaches
  the practical low-signal criterion, and what it implies for the required
  minimum kept box length (k_eff).
S11_affymetrix_fixed_mismatch_rows.csv
  Per-probe intensities (log2), free energies (kcal/mol), retained cores and
  topology scores for the fixed-mismatch Affymetrix probes.
S12_affymetrix_correlation_summary.csv
  Pearson r of each predictor against measured intensity, per Affymetrix subset.
S13_HPV_edge_cases.csv
  Ambient-temperature HPV panel: probe and target sequences, matched-run lengths
  on and off target, topology scores on/off target, the S_ECI margin, the
  sequence-similarity off-target, the most stable NN off-target, and the
  exploratory free-energy margin (kcal/mol).
S14_single_model_primary.csv
  Single-model benchmark at the primary conditions: R², calibration slope and
  probe count per model per gene.
S15_model_classes_partA.csv
  R² per model class with bootstrap 95% confidence intervals, plus the
  bootstrap difference between Z_box,NN and each comparator.
S15_model_classes_partB_combined.csv
  The combined model (retained-box score plus folding free energy): R² with
  confidence interval, and the incremental F test of adding the folding term.
S16_stringency_sweep.csv
  16-condition sweep: R² per model per condition, and the partial correlation
  of Z_box,NN beyond the published NN free-energy column.
S17_top_quantile.csv
  Part A: how many of the 31 best-measured probes each model places in its own
  top 5% / 10% / 25% (median over tie-breaks), with confidence intervals and
  paired tests against Z_box,NN.
S17_top_quantile_partB_tiebreaks.csv
  Part B: the same summary over 1,000 random tie-breaks, with discordant counts
  and p-value quantiles.
S17_top_quantile_partC_paired_draws.csv
  Part C: every individual tie-break draw (discordant counts b, c and the exact
  paired p value) so part B can be recomputed.
S18_10target_generalization_R2.csv
  R² of the topology-only and retained-box scores for 600 probes against 10
  additional oncogene variants, with the winner per target.
S19_per_probe_predictions.csv
  Per-probe predictions at the primary conditions: measured log10 selectivity
  and every model's score.
