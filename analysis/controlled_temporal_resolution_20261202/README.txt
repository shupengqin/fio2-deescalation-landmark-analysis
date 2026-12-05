Supplementary Source Data: controlled temporal-resolution experiment in SICdb

This package supports main Figure 3 and core Supplementary Tables S17-S18. Classification denominators and high-coverage selection are reported in Tables S17C and S17D. It contains aggregate outputs and analysis code, without patient-level records. The experiment was post hoc and not preregistered.

Tables/core_results_table.csv reports percentages and percentage-point differences with 95% patient-cluster bootstrap intervals. Tables/cohort_summary_table.csv reports cohort sizes and offset ranges. Detailed proportion outputs in Data/ use a 0-1 scale; deterministic offset ranges are not confidence intervals.

Code/run_analysis.py requires authorized access to the source SICdb extracts and the previously reconstructed cohort. Set the environment variable SICDB_EXTRACT_DIR to the authorized extract folder before running; these private input files are not included. Code/validate_analysis.py checks original-cohort reproduction and internal consistency. The input representations and exact processing rules are described in the supplementary methods and analysis_plan.md.

The code enumerates all integer-minute offsets at 1, 5, 15, 30 and 60 minutes for mean, median and last-valid operators. Systematic thinning and trailing aggregation are separate experiments with different reference definitions. All comparisons retain other/unavailable exposure classes. No mortality model was fitted for this extension.

The public repository contains both the preceding study code and this controlled temporal-resolution extension. Additional file 3 contains the same extension files as analysis/controlled_temporal_resolution_20261202/ in the cited commit.

Reporting extension: Tables/classification_denominators.csv separates classifiability and retention denominators. Tables/high_coverage_comparison.csv describes the high-coverage selection. Code/refine_reporting.py reproduces these aggregate summaries from authorized original extracts and the aggregate files in Data/; it fits no new outcome models.

Figure 3 uses systematic thinning in A and D and trailing summaries in B and C. B reports conditional reduction retention among classifiable paired offsets. The trailing setting windows end p=0,...,k-1 minutes before each bin end; exact reference endpoints remain fixed. At k=60, p=0 retained 234/234 reference reductions with last-valid settings. The case-averaged result across estimable offsets is 67.63506066690638%. The coverage criterion determines classifiability. Figure 3 values and existing source data are unchanged. Audit/trailing_last_valid_offset_audit.csv reproduces all 60 offset-specific counts from the original minute arrays and matches the archived phase-specific outputs.

Package layout and execution (publication update, 6 December 2026)

Install Code/requirements.txt in an isolated environment. Set SICDB_EXTRACT_DIR to the private analysis-stage root holding the authorized retained SICdb extracts; this is the parent of audited_reanalysis_v2/, audited_revision_v4_20260916/ and audited_revision_v6_20260917/. It is not a folder of publicly redistributable patient records.

1. python Code/run_analysis.py
2. python Code/validate_analysis.py
3. python Code/refine_reporting.py
4. python Code/audit_trailing.py
5. python Code/plot_figure3.py

run_analysis.py writes aggregate outputs to Data/, run records to Validation/ and patient-level intermediates to the ignored private/ folder. The full validation uses that generated private cache. refine_reporting.py reads Data/ and writes Tables/. audit_trailing.py writes only aggregate offset checks to Audit/. plot_figure3.py uses the public aggregate files and writes a reproduction of the current Figure 3 to an ignored figures/ folder. Rendering can differ by platform; the numerical series and panel definitions are unchanged.

The publication update repairs file paths to follow this package layout and adds the previously executed offset-audit code. It does not change thresholds, estimators, offsets, bootstrap draws or archived numerical results. Validation/run_metadata.json records the environment and runtime of the original analysis, rather than the publication-update environment. The original source-data files in Data/ and Tables/ are retained unchanged.

Data-free verification: python Code/verify_package.py checks the SHA-256 manifest, aggregate denominators, one-sample operator identity, all 60 offset-audit rows, and the published 67.635% last-valid retention. It does not require source database access. Governed-data validation and reanalysis require the authorized extracts described above.
