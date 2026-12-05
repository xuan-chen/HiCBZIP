# Simulation study

## Final Manuscript Plots

After extracting the processed-data archive into the release root:

```r
Sys.setenv(HICBZIP_ROOT = normalizePath(".", winslash = "/"))
rmarkdown::render("simulations/compare_sim3_ten_chr_261004.Rmd")
```

Requires `rmarkdown`, `tidyverse`, and `gridExtra`. The notebook loads
`data/processed/simulation/muS_combined_plot_both_fasthigashi_260613.RData`
and writes `results/simulation/manuscript_figures/`. Override these with
`HICBZIP_SIM_FIGURE_INPUT` and `HICBZIP_SIM_FIGURE_OUTPUT`. Plotting helpers
are in `_common/`; settings and plotting calculations match the final source.
Use the normalized heatmap candidate for Figure 2.

For the four supplementary theta diagnostic plots, use the base-R script:

```sh
Rscript simulations/plot_theta_diagnostics.R /path/to/results/chr1_rho0.4 /path/to/plots
```

Supply saved `N_GS/candidate_draws_postwarmup.rds`, both methods'
`parameter_diagnostics.csv`, and the N(M) files
`candidate_draws_pair0726_postwarmup.rds`,
`candidate_draws_pair1042_postwarmup.rds`, and
`candidate_draws_pair0001_postwarmup.rds` under `N_M/`.
These are cell-1 observed-positive, dropout-zero, and structural-zero examples.
The script exports trace, cumulative mean, density, and autocorrelation PDFs
and PNGs, with R-hat and bulk/tail ESS in the accompanying CSV. Draws are not
included in the software or data ZIP; posterior means alone cannot generate
these plots. No MCMC is run by this plotting script.

## Analysis Workflow

Ordered public workflow:

0. To regenerate processed simulation inputs from raw indexed-contact files:
   - Place the three source indexed-contact files under `data/raw/simulation/Raw_Data/`.
   - Run `00_prepare_simulation_source_contacts.R` to extract the ten chromosome windows.
   - Run SCL with `01_run_scl_for_simulation.sh`.
   - Run `02_generate_processed_simulation_inputs.R` to create the processed `true_muS` inputs.
1. Alternatively, place archived processed simulation RData inputs under `data/processed/simulation/input/`.
2. Run `03_run_HiCBZIP_GB_NB_simulation.R`.
3. Run `04_run_HiCBZIP_NGS_simulation.R`.
4. Run `05_run_HiCBZIP_NM_simulation.R`.
5. Add processed benchmark outputs under `data/processed/simulation/`, or inspect `benchmark_methods/` for the study-specific benchmark-method workflows.
6. Run `06_prepare_simulation_manuscript_summaries.R`.

Full manuscript-scale simulation workflows require the processed simulation archive listed in `../data/README.md`. The repository includes the scripts and expected paths, while large processed inputs and regenerated outputs are distributed outside Git.

Manuscript-scale MCMC settings are two chains with 500 warmup and 500 sampling iterations per chain for HiCBZIP-N(GS), and one chain per locus pair with 500 warmup and 500 sampling iterations for HiCBZIP-N(M). The environment variables documented in the run scripts can override these defaults.

Included manuscript summary notebooks:

- `summarize_simulation_metrics.Rmd`
- `summarize_simulation_clustering.Rmd`
- `make_simulation_heatmap_panels.Rmd`

Benchmark-method workflows are documented in `benchmark_methods/`. These scripts are separated from the main HiCBZIP workflow so the primary reproduction path remains clear when starting from the archived processed data.

## SCL preprocessing

SCL was used only to infer 3D chromosome coordinates for simulation input generation. The source folder used for this project was `SCL1.0_source_code`, from the public SCL paper site. Its README gives the build command:

```bash
cd SCL1.0_source_code/scripts/
g++ -o scl scl.cpp
```

The manuscript workflow uses:

```bash
SCL_BIN=/path/to/SCL1.0_source_code/scripts/scl bash simulations/01_run_scl_for_simulation.sh
```

The SCL source/executable record and hashes are stored in `environment/scl_source_record.txt`.
