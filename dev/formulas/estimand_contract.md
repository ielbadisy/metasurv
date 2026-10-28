# Survival estimand and dependence contract

## Purpose

A study-level estimate `y_i` and variance `v_i` are insufficient to establish
that two survival effects target the same quantity. Each effect therefore
retains outcome, population, adjustment status, treatment orientation, time
horizon/unit, and dependence identifiers.

## Canonical orientation

All effects are stored as experimental versus comparator. For log-ratio
measures and raw differences, a comparator-versus-experimental input is
multiplied by `-1`. On the natural ratio scale this is equivalent to taking the
reciprocal.

## Compatibility

Known values of outcome, population, adjustment status, and time unit must be
identical. RMST and fixed-time effects must additionally use an identical
numerical horizon. Overrides warn and are stored in the fitted object; they do
not make incompatible estimands scientifically exchangeable.

## Dependence

The V1 inverse-variance likelihood assumes independent effects. Repeated study
identifiers and shared-control identifiers are rejected by default. Supporting
these effects requires their sampling covariance matrix and a multivariate
model, which is deliberately outside V1.
