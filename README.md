# Multicenter Cystatin C Analysis

An R methods demonstration of candidate reference intervals, age-sex associations and partition assessment across three fictional centers. The supplied CSV contains 15,000 independently simulated records. No original rows, barcodes, hospital identities, source ordering or patient identifiers are included. Values are illustrative, not clinically validated.

## Workflow

```mermaid
flowchart TD
 A[Synthetic records] --> B[Eligibility and descriptive analysis]
 B --> C[Full-sample candidate reference intervals]
 B --> D[Age-sex spline regression with center effects]
 B --> E[Stratified 70/30 split]
 E --> F[Development: four partition schemes]
 E --> G[Holdout records]
 F --> H[Fixed-limit holdout coverage]
 G --> H
 C --> I[Log-IQR sensitivity analysis]
 D --> I
```

## Methods

Eligible records have age 20 to 79 (20 inclusive, 80 exclusive), valid sex coding and positive finite CYSC. Sex is coded 0 for female and 1 for male. Age 60 defines the older stratum. Repeated measurement values are retained. Center labels are explicit, not inferred from row positions.

Candidate central 95% intervals use type-6 empirical quantiles, with 90% and 95% equal-tailed binomial order-statistic confidence intervals for each endpoint. Nonfinite endpoint bounds are reported as missing. Full-sample intervals are descriptive. Four prespecified schemes (unified, sex only, age only, sex and age) are compared using apparent coverage and a separate seeded 70/30 split stratified by center and age-sex group. All four schemes use pooled development limits for holdout assessment, including center-specific evaluation. Wilson intervals condition on the fitted limits. No scheme is selected using holdout results.

The association model is log(CYSC) regressed on a natural cubic spline of age (interior knots 40 and 60; boundaries 25 and 75), sex, their interaction and center fixed effects. HC3 covariance is used for Wald tests and planned contrasts. Joint tests identify terms through the model matrix assignment, not punctuation in coefficient names. Holm adjustment covers the four joint tests. Predictions standardize log means over observed center weights and exponentiate; they are geometric means, not reference limits. Contrasts are exploratory and their intervals are pointwise and unadjusted.

Sensitivity analysis excludes log-scale 1.5-IQR flags within center and age-sex strata, then recomputes intervals and refits the association model. The primary analysis retains all valid values.

## Run

```r
source("install_packages.R")
source("run.R")
```

Aggregate CSV tables, PNG figures and session information are written to `outputs/`. The fixed CSV is the reproducible input; its generator is not supplied. The full analysis was executed in Posit Cloud with R 4.5.3. The included aggregate tables and figures are unchanged outputs of that run.

## Limitations

The simulated records are independent by construction; real laboratory records may contain repeated patients, for which HC3 alone is insufficient. Same-source holdout is not external validation. Full-sample apparent coverage is descriptive, and Wilson intervals do not account for reference-limit estimation uncertainty. Age and sex partitions are prespecified rather than clinically established. The center model assumes a common age-sex relationship across centers. The full-sample regression and sensitivity analyses are separate descriptive analyses, not held-out prediction assessments. The supplied source workbook contains only the all-department dataset; the separate checkup workflow is not reproduced. No clinical conclusions are intended. Confirm distribution rights before publication; no redistribution license is asserted.

## Example results

All 15,000 simulated records met eligibility criteria. The stratified split yielded 10,494 development and 4,506 holdout records. The pooled candidate interval was 0.66–1.28. The age-by-sex joint Wald statistic was 124.41 (3 df, P < 0.001). The male-to-female geometric mean ratio was 1.062 at age 40 and 1.012 at age 70. Sensitivity analysis flagged 95 records (0.63%); planned contrast estimates changed little.

In pooled holdout subgroups, outside-limit percentages ranged from 3.78% to 6.50% for unified limits and 3.49% to 4.92% for sex-age limits. These are descriptive comparisons, not a formal test of superiority or a clinical recommendation.

### Selected figures

![Candidate reference intervals](figures/Reference_intervals.png)

![Age-sex geometric mean curves](figures/Age_sex_model.png)

![Holdout coverage](figures/Holdout_coverage.png)

![Center-specific reference intervals](figures/Hospital_reference_intervals.png)

All 14 figures are in `figures/`; the 16 aggregate CSV tables and session record are in `example_results/`.
