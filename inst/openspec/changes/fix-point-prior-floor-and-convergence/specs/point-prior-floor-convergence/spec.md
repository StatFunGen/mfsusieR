# Point-normal prior update, null floor and convergence

## ADDED Requirements

### Requirement: The default point-normal prior update SHALL use equal SNP weights

With `prior_variance_scope` in {`"per_scale_normal"`, `"per_scale_laplace"`} and
`point_prior_update = "ebnm"` (default), the per-scale point prior of each effect SHALL be
fitted by the ebnm point-prior solver on the SNPs retained by `alpha_thin_eps`, with equal
weights, warm-started from the previous prior unless it is the exact null.

#### Scenario: Default update does not depend on alpha

- **GIVEN** two models that differ only in `alpha[l, ]`
- **WHEN** `optimize_prior_variance.mf_individual` runs for effect `l` with default arguments
- **THEN** the returned `G_prior` MUST be identical

#### Scenario: Weighted update is available

- **GIVEN** `point_prior_update = "weighted"`
- **WHEN** the prior of effect `l` is updated
- **THEN** each SNP row MUST be weighted by `alpha[l, j]`

### Requirement: The default null floor SHALL keep the fitted slab scale

With `ebnm_null_prior_weight = f > 0` and `null_floor_mode = "clip"` (default), the point
prior SHALL be fitted without the floor and the null weight SHALL then be set to
`max(pi0, f)` with the fitted slab scale unchanged. A fitted slab mass below `1e-8` SHALL be
returned as the exact null (mass 0, scale 0).

#### Scenario: Clip keeps the scale

- **GIVEN** normal-means data with excess variance and `f = 0.99`
- **WHEN** the prior is fitted with `null_floor_mode = "clip"`
- **THEN** the slab mass MUST equal `1 - f`
- **AND** the slab scale MUST equal the scale of the fit without a floor
- **AND** each coefficient's log Bayes factor factor MUST lie between 0 and its value
  without a floor

#### Scenario: No excess variance gives the exact null

- **GIVEN** data whose variance is below the sampling variance
- **WHEN** the prior is fitted
- **THEN** the slab mass and scale MUST both be exactly 0

### Requirement: Default convergence SHALL use alpha and PIP only

With `convergence_method = "pip"` and `convergence_state = "alpha"` (default), the fit SHALL
be declared converged when, after at least two sweeps, the maximum absolute change of
`alpha` and of the PIPs is below `tol`. No copy of `mu` or `mu2` SHALL be kept between
sweeps. A detected cycle (the state matches one of the previous `pip_stall_window` states)
SHALL be reported in `cycle_detected` and SHALL NOT average `alpha` or count as convergence.

#### Scenario: A two-state cycle is not convergence

- **GIVEN** a model whose `alpha` alternates between two values
- **WHEN** `check_convergence` runs on successive sweeps
- **THEN** `converged` MUST be FALSE and `cycle_detected` MUST equal 2
- **AND** `alpha` MUST be returned unchanged

#### Scenario: Fixed alpha with moving posterior means converges

- **GIVEN** two successive sweeps with identical `alpha` and different `mu`
- **WHEN** `check_convergence` runs
- **THEN** `converged` MUST be TRUE with reason `"parameter_fixed_point"`
- **AND** the stored previous state MUST NOT contain `mu` or `mu2`

### Requirement: ELBO stopping SHALL require exact M steps

`mfsusie()` SHALL stop with an error when `convergence_method = "elbo"`,
`estimate_prior_variance = TRUE` and a point prior is used, unless
`point_prior_update = "weighted"` and, when `ebnm_null_prior_weight > 0`,
`null_floor_mode = "constrained"`.

#### Scenario: Default updates with ELBO stopping

- **GIVEN** `prior_variance_scope = "per_scale_normal"` and `convergence_method = "elbo"`
- **WHEN** `mfsusie()` is called with default update arguments
- **THEN** it MUST stop with an error that names `point_prior_update`

#### Scenario: Fixed prior with ELBO stopping

- **GIVEN** `estimate_prior_variance = FALSE` and `convergence_method = "elbo"`
- **WHEN** `mfsusie()` is called with a point prior
- **THEN** it MUST run without error
