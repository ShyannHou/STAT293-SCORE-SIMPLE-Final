STAT 293 final project
When does a shared cluster label hide a membership difference?
Xiaoyang Hou and Zach Nguyen

Contributors
  Xiaoyang Hou (ShyannHou) and Zach Nguyen (lmoswrld).
  SCORE_original/ is the intended location for the original SCORE analysis
  when Zach adds his files. The report uses the integrated SCORE_revised/ code.

Report and presentation
  FinalReport.Rmd / FinalReport.pdf    Joint report and knitted PDF.
  FinalPresentation.pdf             Deck used in the December presentation.

Run from this folder
  Rscript --vanilla 00_requirements.R
  Rscript --vanilla run_all.R
  Rscript --vanilla run_all.R --fresh

The first command installs missing R packages and loads them. The second runs
the analysis and knits the PDF in separate R processes for each analysis stage.
The third ignores saved condition caches and regenerates every simulation.
Install Pandoc (included in Quarto or RStudio) and XeLaTeX to knit the report.
Set RSTUDIO_PANDOC to the directory containing pandoc if R Markdown cannot
find it. To knit directly from the published results:
  Rscript --vanilla -e 'rmarkdown::render("FinalReport.Rmd")'

Directory and script guide
  common/network_models.R            Mixed memberships and DCMM generators.
  common/runtime.R                   Serial/parallel replicates and cache policy.
  common/report_results.R            Joins methods by graph, computes paired
                                     rates and book label/comparison summaries.
  11_refresh_shared_inputs.R         Builds results/network_manifest.csv from
                                     the SIMPLE controlled simulations.
  12_score_mixed_membership.R         SCORE assigned-label frequencies per
                                     mixed profile in settings 2, 5, 11 and 12.
  tests/check_simple.R               Covariance finite-difference test and
                                     invariance to sign and node reordering.
  tests/check_score.R                Label matching, K=2 and K=3 checks.
  SIMPLE_final/code/02_functions_simple_test.R   Spectral tests and covariance.
  SIMPLE_final/code/03_prepared_network.R        Reuses fitted quantities in
                                               repeated pair comparisons.
  SIMPLE_final/code/10_final_analysis.R         Separation and degree studies,
                                               GML cleaning, all book tests.
  SIMPLE_final/code/11_controlled_analysis.R    12 shared DCMM settings and the
                                               generating-variance comparison.
  SIMPLE_final/code/20_figures.R                Plots from the original design
                                               and generated LaTeX table rows.
  SIMPLE_final/code/21_controlled_figures.R     Controlled figures and Q–Q plot.
  SIMPLE_final/code/22_size_adjusted_power.R    Null calibration and bootstrap.
  SCORE_revised/code/01_generate_dcbm.R         Hard-membership generator.
  SCORE_revised/code/02_score_algorithm.R       SCORE ratios and k-means.
  SCORE_revised/code/03_evaluation.R           Label alignment, error and ARI.
  SCORE_revised/code/04_shared_network.R       Reads settings and calls the
                                               shared DCMM generator.
  SCORE_revised/code/10_run_dcbm_experiments.R  Hard-membership SCORE study.
  SCORE_revised/code/11_run_shared_experiments.R SCORE on all 6,000 shared graphs.
  SCORE_revised/code/12_political_books.R       Fits SCORE and compares tests
                                               within and between clusters.
  SCORE_revised/code/20_make_figures.R           SCORE plots and book heatmap.
  SIMPLE_final/data/raw/polbooks.gml           Original political-books data.
  SIMPLE_final/slides/*.tex                    Generated table fragments for
                                               the earlier SIMPLE slide build.
  results/ and each method's results/          CSVs for seeds, settings, raw
                                               metrics, and aggregate results.

Figures and tables in FinalReport.pdf
  Head-to-head pair decisions, sensitivity plot:
    FinalReport.Rmd and common/report_results.R. Inputs:
    SIMPLE_final/results/controlled_raw.csv
    SCORE_revised/results/SCORE_shared_raw.csv
  Mixed-profile assignments, dominant-community table:
    FinalReport.Rmd. Input: results/score_mixed_assignments.csv,
    produced by 12_score_mixed_membership.R.
  Generating vs. estimated variance table:
    FinalReport.Rmd. Input: SIMPLE_final/results/controlled_summary.csv.
  Null Q–Q figure: SIMPLE_final/code/21_controlled_figures.R reads
    SIMPLE_final/results/controlled_raw.csv and creates figures/null_qq.png.
  Threshold table and eigenvalue ratios: FinalReport.Rmd. Inputs:
    SIMPLE_final/results/controlled_dimension_counts.csv and controlled_diagnostics.csv.
  Calibrated power table: FinalReport.Rmd. Input:
    SIMPLE_final/results/size_adjusted_power.csv from code/22_size_adjusted_power.R.
  Hard-membership discussion: SCORE_revised/results/DCBM_summary.csv,
    from SCORE_revised/code/10_run_dcbm_experiments.R.
  Profile separation figure: FinalReport.Rmd. Input:
    SIMPLE_final/results/final_simulation_summary.csv from code/10_final_analysis.R.
  Book content crosstab and selected-book comparisons:
    FinalReport.Rmd and common/report_results.R. Inputs in SCORE_revised/results/:
    political_books_SCORE_labels.csv and political_books_joint_pairs.csv.
  Political-books heatmap: SCORE_revised/code/20_make_figures.R uses the same
    two CSVs to write SCORE_revised/figures/political_books_SCORE_ordered_heatmap.png.
  Book comparison table: FinalReport.Rmd. Input:
    SCORE_revised/results/political_books_SCORE_SIMPLE_comparison.csv.

Random seeds
  Original SIMPLE designs              29300000 + 10000 * setting + repetition
  Shared DCMM graphs                   293500000 + 10000 * setting + repetition
  Shared SCORE initial centers         393500000 + 10000 * setting + repetition
  Hard-membership SCORE graphs         293700000 + 10000 * setting + repetition
  Hard-membership SCORE initial centers 393700000 + 10000 * setting + repetition
  Calibrated-power bootstrap           293220
  Political-books SCORE                2932026
  SIMPLE covariance test               293040

Caches and runtime
  The original SIMPLE simulation uses SIMPLE_final/results/final_setting_*.csv,
  the shared DCMM study uses SIMPLE_final/results/controlled/, and the SCORE
  analyses use SCORE_revised/results/dcbm/ and SCORE_revised/results/shared/.
  The mixed-profile stage can also reuse results/score_mixed_assignments.csv.
  Use --fresh to bypass all caches, or remove only the setting CSV you intend
  to rerun. Rerun from the root to propagate any changes to figures and tables.
  The cached workflow took about 15 seconds in a clean clone. Allow tens of
  minutes for a full rerun, depending on hardware and parallel support.
  The replicate helper uses up to five or six workers on macOS and Linux,
  depending on the stage, and runs serially on Windows.

Covariance implementation
  SIMPLE uses refined eigenvalues for estimating edge residual variances
  and the raw sample eigenvalues in the perturbation coefficients. The shared
  edge's two coefficients are combined before building its covariance term.
