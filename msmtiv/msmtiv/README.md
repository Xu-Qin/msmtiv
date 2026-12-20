# msmtiv

MSMT-IV estimation of cumulative treatment effects in multisite multiphase
trials.

Multiphase interventions aim to produce lasting effects by delivering
treatment over several phases. When only the phase-1 treatment is randomized
within sites and participants may switch conditions in later phases, the
MSMT-IV strategy uses the within-site random assignment as an instrument to
estimate the cumulative average treatment effect of receiving the treatment in
every phase rather than the control condition throughout. It accommodates
noncompliance after phase 1, unmeasured pretreatment confounding, and measured
posttreatment confounding through the intermediate outcomes.

The current version handles three-phase interventions with full compliance in
phase 1. An extension to more than three phases is planned.

## Installation

```r
install.packages("remotes")
remotes::install_github("YOUR-USERNAME/msmtiv")
```

## Example: Project STAR

The package includes the data of the Project STAR application, `star3phase`:
3,547 students in 75 schools, followed from kindergarten through Grade 2.

```r
library(msmtiv)
fit <- msmtiv(star3phase, site = "school_id",
              covariates = c("gender", "race", "gkfreelunch", "age",
                             "gkrepeat", "gkspeced"),
              id = "student_id", ids = c("school_id_g1", "school_id_g2"))
fit$summary
```

Missing values are imputed with `mice` (10 imputations by default), and the
results are pooled with Rubin's rules. The full analysis takes several minutes;
imputed datasets are analyzed in parallel.

## Your own data

Supply a CSV file or a data frame with one row per unit, and name the columns
for each role:

```r
fit <- msmtiv("mydata.csv", site = "school", assignment = "small_k",
              treatment = c("small_g1", "small_g2"),
              outcome = c("score_k", "score_g1", "score_g2"),
              covariates = c("age", "female"))
```

Useful options include `impute_treatment` (drop or impute units with missing
treatment values), `critical` (`"z"` or `"t"` site-level jackknife intervals),
`m` and `seed` (imputations), `cores` (parallel analysis), and `output_root`
(write the results to files). See `?msmtiv` for details, including the
identification assumptions.

## References

Yang, F., Xu, Z., Qin, X., & Hong, G. What if everyone fully complies
throughout: Multisite IV for identifying the cumulative ATE. Manuscript.

Hong, G., Qin, X., Xu, Z., & Yang, F. (2026). Two-phase treatment with
noncompliance: Identifying the cumulative average treatment effect via
multisite instrumental variables. *Journal of the Royal Statistical Society
Series A: Statistics in Society*, qnag071.
https://doi.org/10.1093/jrsssa/qnag071

## License

GPL (>= 2). Maintainer: Xu Qin (xuqin@pitt.edu).
