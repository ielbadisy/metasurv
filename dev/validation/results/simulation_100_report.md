# Survival meta-analysis simulation: 100 repetitions

Run date: 2026-08-11

## Design

- 96 scenarios and 100 meta-analysis repetitions per scenario
- 3, 5, or 10 studies
- 60 or 200 participants per study
- true between-study SD of 0 or 0.2 on the generating log-HR scale
- null effect or HR 0.75
- proportional hazards or a delayed treatment effect
- censoring rates of 0.03 or 0.10
- REML random effects with modified Hartung-Knapp inference

All 9,600 simulated meta-analyses completed. No scenario-level fit was lost.
Runtime was 88.39 seconds and peak memory was approximately 307 MB.

## Overall performance

| Scenario | Mean absolute bias | Mean bias | Mean 95% CI coverage | Mean tau-squared | Mean PI width |
|---|---:|---:|---:|---:|---:|
| PH | 0.0100 | 0.0044 | 98.52% | 0.0389 | 2.870 |
| Delayed effect | 0.0119 | 0.0098 | 98.98% | 0.0249 | 2.503 |

Coverage was conservative overall. Median cell-level coverage was 99.5%; the
cell-level range was 93% to 100%.

## Coverage by number of studies

| Scenario | Studies | Mean absolute bias | Mean coverage |
|---|---:|---:|---:|
| PH | 3 | 0.0145 | 99.94% |
| PH | 5 | 0.0065 | 98.75% |
| PH | 10 | 0.0090 | 96.88% |
| Delayed effect | 3 | 0.0163 | 100.00% |
| Delayed effect | 5 | 0.0073 | 99.38% |
| Delayed effect | 10 | 0.0119 | 97.56% |

The three-study modified Hartung-Knapp intervals were extremely conservative.
Ten-study scenarios were substantially closer to the nominal 95% level.

## Type-I error under the null

| Scenario | Studies | Mean type-I error |
|---|---:|---:|
| PH | 3 | 0.13% |
| PH | 5 | 1.50% |
| PH | 10 | 2.88% |
| Delayed effect | 3 | 0.00% |
| Delayed effect | 5 | 0.75% |
| Delayed effect | 10 | 2.88% |

The maximum observed cell-level type-I error was 7%: 10 studies, 200
participants per study, true tau 0.2, PH, and censoring rate 0.03. With only 100
repetitions, a cell-level proportion near 5% has Monte Carlo standard error of
about 2.2 percentage points, so this isolated result is not conclusive.

## Power for HR 0.75

Average power increased with study count and sample size. Under PH it ranged
from nearly zero in conservative three-study cells to 100% for 10 studies of
200 participants with no heterogeneity and lighter censoring. Averaged across
heterogeneity and censoring levels:

| Scenario | Studies | Participants/study | Mean power |
|---|---:|---:|---:|
| PH | 3 | 60 | 0.25% |
| PH | 5 | 60 | 14.25% |
| PH | 10 | 60 | 50.50% |
| PH | 3 | 200 | 3.50% |
| PH | 5 | 200 | 50.50% |
| PH | 10 | 200 | 88.50% |
| Delayed effect | 3 | 60 | 0.00% |
| Delayed effect | 5 | 60 | 2.50% |
| Delayed effect | 10 | 60 | 18.25% |
| Delayed effect | 3 | 200 | 0.25% |
| Delayed effect | 5 | 200 | 14.00% |
| Delayed effect | 10 | 200 | 46.00% |

Delayed effects had lower Cox-model power because the treatment effect begins
after the prespecified delay and the fitted Cox HR averages periods with and
without an effect.

## Heterogeneity

| Scenario | True generating tau-squared | Mean estimated tau-squared |
|---|---:|---:|
| PH | 0.00 | 0.0233 |
| PH | 0.04 | 0.0544 |
| Delayed effect | 0.00 | 0.0220 |
| Delayed effect | 0.04 | 0.0279 |

REML tau-squared was upward biased at the zero boundary. Under delayed effects,
the generating heterogeneity is on the post-delay log-HR scale, while the Cox
estimate is a diluted weighted average; its effective between-study variance is
therefore not expected to equal 0.04 exactly.

## Interpretation

These results support numerical stability and show small average bias, but 100
repetitions per cell are insufficient for a publication-level coverage claim.
The strong conservatism for three studies is substantive and should be
documented. At least 1,000 repetitions per scenario are needed to reduce the
Monte Carlo standard error of 95% coverage to approximately 0.7 percentage
points.

Prediction-interval width was recorded, but prediction-interval coverage is not
yet evaluated by the current simulation program. That metric should be added
before using the simulation in a manuscript.
