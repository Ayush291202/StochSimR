# StochSimR 1.0.0

* Initial CRAN release.
* Classic process simulators: `sim_poisson()`, `sim_brownian()`, `sim_markov()`.
* Advanced process simulators: `sim_levy()`, `sim_jump_diffusion()`,
  `sim_hawkes()`, `sim_gbm()`, `sim_ou()`.
* Variance reduction: `vr_antithetic()`, `vr_control_variate()`,
  `vr_importance()`, `vr_stratified()`.
* Monte Carlo estimation with convergence diagnostics: `mc_estimate()`.
* Rare-event simulation via cross-entropy and multilevel splitting:
  `mc_rare_event()`.
* Parallel simulation via the `future` framework: `sim_parallel()`.
* Visualisation: `plot_paths()`, `plot_distribution()`, `plot_acf_paths()`.
* Summary statistics: `path_summary()`, `compare_methods()`.
* Introductory vignette with worked examples.
