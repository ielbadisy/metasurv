# Survival meta-analysis simulation

`survival_meta_simulation.R` evaluates bias, RMSE, confidence-interval coverage,
null rejection, heterogeneity estimation, and prediction-interval width across:

- 3, 5, and 10 studies;
- 60 and 200 participants per study;
- homogeneous and heterogeneous effects;
- null and beneficial treatment effects;
- proportional hazards and delayed treatment effects; and
- light and heavy independent censoring.

Run a quick reproducibility check with:

```sh
Rscript dev/validation/simulations/survival_meta_simulation.R 10
```

Use at least 1000 repetitions per scenario for a scientific report. Simulation
results are written to `dev/validation/results/survival_meta_simulation.csv`.
The non-proportional-hazards target is calibrated using a large simulated Cox
fit because a Cox coefficient under non-proportional hazards is a censoring-
dependent weighted average rather than a constant causal hazard ratio.
