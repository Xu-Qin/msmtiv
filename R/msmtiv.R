abort <- function(...) stop(..., call. = FALSE)

# Explanations appended to the estimation code's own error messages.
HINTS <- c(
  "not estimable|rank deficient" = paste("A site-level regression is not identified: some of its",
    "predictors (the site-level ITT effects and take-up rates) are exactly collinear across the",
    "sites used, which can also happen when the jackknife leaves one site out. MSMT-IV needs",
    "them to vary independently across sites (Assumption 4)."),
  "OLS contrast|Incomplete site jackknife|within-site estimate" = paste("Some site-level",
    "estimates could not be computed or are not finite; check sites with very few units and",
    "covariates that are collinear with the assignment."),
  "LASSO penalty" = paste("LASSO cross-validation failed; this can happen when the sites are",
    "nearly identical."),
  "control degrees of freedom|control SD" = paste("Effect sizes need the outcome to vary among",
    "phase-1 controls within sites, with at least one site having two or more controls."),
  "pooled variance" = paste("The jackknife variance is zero or not finite: leaving out any one",
    "site does not change the estimate. Check that the sites are not copies of one another."))
explain <- function(message) {
  hints <- HINTS[vapply(names(HINTS), grepl, logical(1), x = message)]
  if (length(hints) && !grepl("[.?!]$", message)) message <- paste0(message, ".")
  paste(c(message, hints), collapse = " ")
}

check_roles <- function(site, assignment, treatment, outcome, covariates, joint_treatment,
                        id = NULL) {
  roles <- list(site = site, assignment = assignment, treatment = treatment, outcome = outcome,
                covariates = covariates, joint_treatment = joint_treatment, id = id)
  size <- c(site = 1L, assignment = 1L, treatment = 2L, outcome = 3L, joint_treatment = 1L,
            id = 1L)
  for (arg in names(roles)) {
    x <- roles[[arg]]
    n <- size[arg]
    if (is.null(x) && arg %in% c("covariates", "joint_treatment", "id")) next
    if (!is.character(x) || anyNA(x) || !all(nzchar(x)) || (!is.na(n) && length(x) != n))
      abort("`", arg, "` must be ", if (is.na(n)) "a character vector of quoted column names" else
        if (n == 1L) "a quoted column name" else paste(n, "quoted column names"), ".")
  }
  used <- unlist(roles, use.names = FALSE)
  if (anyDuplicated(used))
    abort("Each column can play only one role: ",
          paste(unique(used[duplicated(used)]), collapse = ", "))
  roles
}

# Give the role columns the general names used by read_data() and impute_data():
# site, D1, D2, D3, Y1, Y2, Y3, and D2D3 for a named joint-receipt column.
general_names <- function(d, roles) {
  d <- as.data.frame(d)
  from <- c(roles$site, roles$assignment, roles$treatment, roles$outcome, roles$joint_treatment)
  to <- c("site", "D1", "D2", "D3", "Y1", "Y2", "Y3", if (length(roles$joint_treatment)) "D2D3")
  missing <- setdiff(from, names(d))
  if (length(missing)) abort("Columns not found in the data: ", paste(missing, collapse = ", "))
  clash <- intersect(setdiff(to, from), names(d))
  if (length(clash))
    abort("The data already have columns named ", paste(clash, collapse = ", "),
          ", which the analysis uses for other roles; rename those columns first.")
  names(d)[match(from, names(d))] <- to
  d
}

# Categorical covariates are factor, character, or logical columns.
is_categorical <- function(x) is.factor(x) || is.character(x) || is.logical(x)

# Replace each categorical covariate by 0/1 indicators of its categories, with
# the first category (first factor level, otherwise first in sorted order) as
# the reference. The same indicators are created in every dataset.
expand_categorical <- function(datasets, covariates) {
  first <- datasets[[1L]]
  categorical <- Filter(function(v) is_categorical(first[[v]]), covariates)
  if (!length(categorical)) return(list(datasets = datasets, covariates = covariates))
  dummies <- list()
  for (v in categorical) {
    values <- lapply(datasets, `[[`, v)
    if (any(vapply(values, anyNA, logical(1))))
      abort("Missing values in the categorical covariate ", v,
            ". Impute them first and pass the list of completed datasets.")
    seen <- unique(unlist(lapply(values, as.character)))
    categories <- if (is.factor(first[[v]])) levels(first[[v]]) else sort(seen)
    categories <- categories[categories %in% seen]
    if (length(categories) < 2L)
      warning("The categorical covariate ", v, " has a single category and is left out.",
              call. = FALSE)
    rest <- categories[-1L]
    dummies[[v]] <- setNames(rest, if (length(rest)) paste0(v, "[", rest, "]") else character())
  }
  clash <- intersect(unlist(lapply(dummies, names)), names(first))
  if (length(clash))
    abort("The data already have columns named ", paste(clash, collapse = ", "),
          ", which are needed for the category indicators; rename them first.")
  datasets <- lapply(datasets, function(d) {
    for (v in categorical) for (name in names(dummies[[v]]))
      d[[name]] <- as.integer(as.character(d[[v]]) == dummies[[v]][[name]])
    d
  })
  covariates <- unlist(lapply(covariates, function(v)
    if (v %in% categorical) names(dummies[[v]]) else v), use.names = FALSE)
  list(datasets = datasets, covariates = covariates)
}

# Check one complete dataset and copy it into the column names the estimation
# code uses: site, D1, D2, D3, D2D3, Y1, Y2, Y3, and covariate1, ...
prepare_data <- function(d, roles) {
  d <- as.data.frame(d)
  if (!nrow(d)) abort("The data have no rows.")
  used <- unlist(roles, use.names = FALSE)
  missing <- setdiff(used, names(d))
  if (length(missing)) abort("Columns not found in the data: ", paste(missing, collapse = ", "))
  repeated <- intersect(used, names(d)[duplicated(names(d))])
  if (length(repeated))
    abort("Column names must be unique; repeated: ", paste(repeated, collapse = ", "))
  fields <- setdiff(used, roles$site)
  numeric_ok <- vapply(d[fields], is.numeric, logical(1))
  if (!all(numeric_ok))
    abort("Columns must be numeric: ", paste(fields[!numeric_ok], collapse = ", "),
          ". Convert numbers stored as text with as.numeric() and TRUE/FALSE with ",
          "as.integer(); categorical covariates can be factor or character columns.")
  bad <- vapply(d[used], function(x) sum(if (is.numeric(x)) !is.finite(x) else is.na(x) | x == ""),
                numeric(1))
  if (any(bad > 0))
    abort("Missing or non-finite values in: ", paste0(used[bad > 0], " (", bad[bad > 0], ")",
          collapse = ", "), ". Impute them first and pass the list of completed datasets.")
  for (nm in c(roles$assignment, roles$treatment, roles$joint_treatment))
    if (!all(d[[nm]] %in% 0:1)) abort(nm, " must be binary (0/1).")
  for (nm in c(roles$assignment, roles$treatment, roles$outcome))
    if (all(d[[nm]] == d[[nm]][1L])) abort(nm, " has the same value for every unit.")
  site <- as.character(d[[roles$site]])
  arms <- table(factor(site, levels = unique(site)), factor(d[[roles$assignment]], levels = 0:1))
  one_arm <- rownames(arms)[arms[, 1L] == 0L | arms[, 2L] == 0L]
  if (length(one_arm))
    abort("Every site needs units in both arms of ", roles$assignment, ". Sites with one arm: ",
          paste(one_arm, collapse = ", "))
  D2 <- d[[roles$treatment[1L]]]
  D3 <- d[[roles$treatment[2L]]]
  D2D3 <- if (is.null(roles$joint_treatment)) D2 * D3 else d[[roles$joint_treatment]]
  p <- length(roles$covariates)
  # Step 1 needs the assignment effect to be estimable in every site: the
  # assignment must not be a linear combination of the centered covariates.
  if (p) {
    X <- as.matrix(d[roles$covariates])
    groups <- split(seq_len(nrow(d)), factor(site, levels = unique(site)))
    collinear <- names(groups)[vapply(groups, function(ii) {
      others <- cbind(1, scale(X[ii, , drop = FALSE], center = TRUE, scale = FALSE))
      qr(cbind(others, d[[roles$assignment]][ii]))$rank == qr(others)$rank
    }, logical(1))]
    if (length(collinear))
      abort("The effect of ", roles$assignment, " cannot be estimated within these sites, ",
            "because ", roles$assignment, " is collinear with the covariates there (often too ",
            "few units for the number of covariates): ", paste(collinear, collapse = ", "),
            ". Use fewer covariates, or remove these sites.")
  }
  notes <- c(if (any(D2D3 != D2 * D3))
      paste0(roles$joint_treatment, " differs from ", roles$treatment[1L], " * ",
             roles$treatment[2L], " in some rows; this is expected only if joint receipt ",
             "was imputed separately."))
  data <- data.frame(site = d[[roles$site]], D1 = d[[roles$assignment]], D2 = D2, D3 = D3,
                     D2D3 = D2D3, Y1 = d[[roles$outcome[1L]]], Y2 = d[[roles$outcome[2L]]],
                     Y3 = d[[roles$outcome[3L]]])
  covariates <- if (p) paste0("covariate", seq_len(p)) else character()
  if (p) data[covariates] <- d[roles$covariates]
  list(data = data, covariates = covariates, notes = notes)
}

# Analyze one completed dataset. Errors are returned rather than raised, so
# that worker processes can report them back to the main session.
analyze_one <- function(p, i) {
  tryCatch(analyze_imputation(p$data, i, p$covariates), error = function(e)
    structure(list(message = conditionMessage(e)), class = "msmtiv_error"))
}

# Identification diagnostics (Assumption 4). For each site-level design, the
# condition number of the design matrix with its columns scaled to unit length
# (Belsley, Kuh, and Welsch 1980), and the predictors that dominate its weakest
# direction (variance-decomposition proportions above 0.5).
DESIGNS <- list("phase 2" = PHASE2_TERMS, "phase 3, main terms" = PHASE3_REQUIRED,
                "phase 3, all terms" = PHASE3_TERMS)
DESIGN_PHRASES <- c("phase 2" = "phase-2 site-level regression",
                    "phase 3, main terms" = "phase-3 site-level regression (terms in both estimators)",
                    "phase 3, all terms" = "phase-3 site-level regression with all interaction terms")
PREDICTOR_LABELS <- c(ITT_D2 = "the ITT effect on phase-2 receipt",
                      beta_D2 = "the take-up rate in phase 2",
                      ITT_D3 = "the ITT effect on phase-3 receipt",
                      beta_D3 = "the take-up rate in phase 3",
                      ITT_D2D3 = "the ITT effect on joint receipt in phases 2 and 3",
                      beta_D2D3 = "the joint take-up rate in phases 2 and 3",
                      ITT_Y1 = "the ITT effect on the phase-1 outcome",
                      ITT_Y2 = "the ITT effect on the phase-2 outcome")
collinearity <- function(sites, terms) {
  X <- cbind(intercept = 1, as.matrix(sites[terms]))
  norms <- sqrt(colSums(X^2))
  if (any(norms == 0))
    return(list(condition = Inf, involved = c("intercept", colnames(X)[norms == 0]), exact = TRUE))
  s <- svd(sweep(X, 2L, norms, "/"))
  d <- pmax(s$d, s$d[1L] * 1e-12)
  phi <- sweep(s$v^2, 2L, d^2, "/")
  share <- phi[, ncol(phi)] / rowSums(phi)
  list(condition = s$d[1L] / s$d[length(s$d)], involved = colnames(X)[share > 0.5],
       exact = qr(X)$rank < ncol(X))
}
describe_weakness <- function(involved, exact) {
  what <- unname(PREDICTOR_LABELS[setdiff(involved, "intercept")])
  n <- length(what)
  if (!n) return("several predictors together")
  list_of <- if (n > 1L) paste(paste(what[-n], collapse = ", "), "and", what[n]) else what
  if ("intercept" %in% involved)
    paste(list_of, if (n > 1L) "are" else "is", if (exact) "constant" else "nearly constant",
          "across sites")
  else if (n > 1L) paste(list_of, if (exact) "are exactly collinear" else "move closely together",
                         "across sites")
  else paste(list_of, "is", if (exact) "exactly" else "nearly", "collinear with the other predictors")
}
identification_table <- function(prepared) {
  rows <- lapply(seq_along(prepared), function(i) {
    sites <- tryCatch(site_estimates(prepared[[i]]$data, prepared[[i]]$covariates),
                      error = function(e) NULL)
    if (is.null(sites)) return(NULL)
    do.call(rbind, lapply(names(DESIGNS), function(model) {
      cw <- collinearity(sites, DESIGNS[[model]])
      data.frame(dataset = i, model = model, condition_number = cw$condition,
                 weakest = describe_weakness(cw$involved, cw$exact), exact = cw$exact)
    }))
  })
  do.call(rbind, rows)
}

#' Analyze complete or imputed data with MSMT-IV
#'
#' Estimates the cumulative two- and three-phase average treatment effects in
#' a multisite trial in which only the phase-1 treatment is randomized.
#' `MSMT_IV` uses all four optional phase-3 interaction terms, and
#' `MSMT_IV_LASSO` selects them by cross-validated LASSO; the phase-2 equation
#' is the same in both. Variances come from the delete-one-site jackknife, and
#' the LASSO model repeats the selection at every deletion.
#'
#' Intervals are 95%. A list of imputed datasets is analyzed dataset by
#' dataset and pooled with Rubin's rules. The critical value is a t quantile
#' with the pooled degrees of freedom: with `critical = "z"`, Rubin's degrees of
#' freedom with an infinite complete-data reference, so that one complete
#' dataset gets a normal interval; with `critical = "t"`, the Barnard-Rubin
#' degrees of freedom with `K - 1` complete-data degrees of freedom (`K` sites),
#' so that one complete dataset gets a t interval with `K - 1` degrees of
#' freedom. Effect sizes divide by the pooled within-site SD of the outcome
#' among phase-1 controls.
#'
#' `analyze_data()` does not impute. The data are checked first: the columns
#' must exist, be numeric, and be complete (impute missing values with
#' [impute_data()] or another method, or use [msmtiv()]); treatments must be
#' coded 0/1; treatments and outcomes must vary;
#' every site needs units in both phase-1 arms; at least 10 sites are needed;
#' and imputed datasets must have the same rows and sites. With covariates,
#' the assignment effect must be estimable within every site; sites where the
#' assignment is collinear with the covariates are named.
#'
#' @param data A data frame with one row per unit, or a list of completed
#'   (imputed) data frames such as the result of [impute_data()] or
#'   `mice::complete(imp, "all")`.
#' @param critical Reference distribution for the complete-data delete-one-site
#'   jackknife: `"z"` (the default) for infinite degrees of freedom, with
#'   Rubin's (1987) degrees of freedom after imputation, or `"t"` for `K - 1`
#'   degrees of freedom (`K` sites), with the Barnard-Rubin (1999) adjustment.
#' @param cores Number of CPU cores used to analyze imputed datasets, one
#'   dataset per core. The default is the number of cores on the computer
#'   minus one (at least one). The results do not depend on the number of
#'   cores.
#' @param site Name of the site column.
#' @param assignment Name of the randomized phase-1 treatment column (0/1),
#'   assumed equal to phase-1 receipt.
#' @param treatment Names of the phase-2 and phase-3 treatment-receipt
#'   columns (0/1), in that order.
#' @param outcome Names of the outcome columns at the ends of phases 1, 2,
#'   and 3, in that order.
#' @param covariates Names of baseline covariates for within-site adjustment,
#'   or `NULL`. Numeric covariates enter as they are. A categorical covariate,
#'   given as a factor, character, or logical column, enters as 0/1 indicators
#'   of its categories, with the first category (the first factor level, or
#'   the first in sorted order) as the reference. Give categorical covariates
#'   in this form rather than as your own indicators, so that missing values
#'   are imputed as categories.
#' @param joint_treatment Name of a column with joint receipt of the phase-2
#'   and phase-3 treatments (0/1), or `NULL` to use their product. Supply it
#'   when joint receipt was imputed as a variable in its own right.
#' @return Invisibly, a list with `summary` (pooled cumulative effects,
#'   intervals, control-SD effect sizes, and variance components) and
#'   `estimates` (per-dataset estimates, jackknife variances, and the phase-3
#'   terms selected by LASSO). The main columns of `summary` are printed.
#' @examples
#' \dontrun{
#' # Completed (imputed) datasets, for example from mice::complete(imp, "all"):
#' fit <- analyze_data(completed, site = "school_id",
#'                     covariates = c("gender", "race", "age"))
#' }
#' @keywords internal
#' @export
analyze_data <- function(data, site = "site", assignment = "D1", treatment = c("D2", "D3"),
                   outcome = c("Y1", "Y2", "Y3"), covariates = NULL, joint_treatment = NULL,
                   critical = "z",
                   cores = max(1L, parallel::detectCores() - 1L, na.rm = TRUE)) {
  if (!is.character(critical) || length(critical) != 1L || !critical %in% c("z", "t"))
    abort("critical must be \"z\" or \"t\".")
  datasets <- if (is.data.frame(data)) list(data) else data
  if (!is.list(datasets) || !length(datasets) || !all(vapply(datasets, is.data.frame, logical(1))))
    abort("data must be a data frame or a list of completed data frames ",
          "(for mice, use mice::complete(imp, \"all\")).")
  roles <- tryCatch(check_roles(site, assignment, treatment, outcome, covariates, joint_treatment),
    error = function(e) abort(conditionMessage(e), if (grepl("not found", conditionMessage(e)))
      " Column names must be quoted, e.g. covariates = c(\"age\", \"female\")."))
  expanded <- expand_categorical(datasets, roles$covariates)
  datasets <- expanded$datasets
  roles$covariates <- expanded$covariates
  M <- length(datasets)
  label <- function(i) if (M > 1L) paste0("Dataset ", i, ": ") else ""
  prepared <- lapply(seq_len(M), function(i) tryCatch(prepare_data(datasets[[i]], roles),
    error = function(e) abort(label(i), conditionMessage(e))))
  for (note in unique(unlist(lapply(prepared, `[[`, "notes")))) warning(note, call. = FALSE)
  site_sets <- lapply(prepared, function(p) sort(unique(as.character(p$data$site))))
  if (length(unique(site_sets)) > 1L || length(unique(vapply(datasets, nrow, 1L))) > 1L)
    abort("Every imputed dataset must have the same number of rows and the same sites.")
  K <- length(site_sets[[1L]])
  if (K < 10L)
    abort("MSMT-IV needs at least 10 sites (the phase-3 regression has 9 coefficients and the ",
          "jackknife leaves one site out); the data have ", K, ".")
  if (!is.numeric(cores) || length(cores) != 1L || !is.finite(cores) || cores < 1 ||
      cores != round(cores))
    abort("cores must be a positive whole number.")
  cores <- min(cores, M)
  identification <- identification_table(prepared)
  if (!is.null(identification)) {
    exact <- identification[identification$exact, , drop = FALSE]
    if (nrow(exact))
      abort(label(exact$dataset[1L]), "The ", DESIGN_PHRASES[[exact$model[1L]]],
            " is not identified: ", exact$weakest[1L], ". MSMT-IV needs the site-level ITT ",
            "effects and take-up rates to vary independently across sites (Assumption 4).")
    weak <- identification[identification$model != "phase 3, all terms" &
                             identification$condition_number > 30, , drop = FALSE]
    if (nrow(weak)) {
      weak <- weak[order(-weak$condition_number), , drop = FALSE]
      weak <- weak[!duplicated(weak$model), , drop = FALSE]
      warning("Weak identification: the ",
              paste0(DESIGN_PHRASES[weak$model], " has condition number ",
                     round(weak$condition_number), " (", weak$weakest, ")", collapse = "; the "),
              ". Values above 30 signal strong collinearity, so the estimates may be very ",
              "imprecise. MSMT-IV relies on the site-level ITT effects and take-up rates varying ",
              "independently across sites (Assumption 4).", call. = FALSE)
    }
  }
  checked <- function(result, i)
    if (inherits(result, "msmtiv_error")) abort(label(i), explain(result$message)) else result
  cluster <- NULL
  if (cores > 1L) {
    cluster <- parallel::makePSOCKcluster(cores)
    on.exit(parallel::stopCluster(cluster), add = TRUE)
    # Workers load the installed package; base functions carry no data with them.
    loaded <- tryCatch({
      parallel::clusterCall(cluster, .libPaths, .libPaths())
      parallel::clusterCall(cluster, loadNamespace, "msmtiv")
      TRUE
    }, error = function(e) FALSE)
    if (!loaded) {
      message("Using one core: msmtiv could not be loaded in the worker processes. ",
              "Install the package to use several cores.")
      cores <- 1L
    }
  }
  if (cores > 1L) {
    message("Estimating cumulative effects for ", M, " imputations on ", cores, " cores.")
    estimates <- parallel::clusterMap(cluster, analyze_one, prepared, seq_len(M),
                                      SIMPLIFY = FALSE, .scheduling = "dynamic")
    estimates <- lapply(seq_len(M), function(i) checked(estimates[[i]], i))
  } else {
    estimates <- lapply(seq_len(M), function(i) {
      message("Estimating cumulative effects",
              if (M > 1L) paste0(" for imputation ", i, " of ", M), ".")
      checked(analyze_one(prepared[[i]], i), i)
    })
  }
  estimates <- do.call(rbind, estimates)
  summary <- tryCatch(pool_imputations(estimates, K, critical),
    error = function(e) abort(explain(conditionMessage(e))))
  print(summary[c("method", "phase", "critical", "df_method", "estimate", "lower", "upper",
                  "effect_size")], row.names = FALSE)
  invisible(list(summary = summary, estimates = estimates))
}

#' Estimate the cumulative ATE of a three-phase intervention with MSMT-IV
#'
#' Estimates the cumulative average treatment effect (ATE) of receiving the
#' treatment in all three phases rather than the control condition throughout,
#' in a multisite trial in which the phase-1 treatment is randomized within
#' sites and participants may not comply in phases 2 and 3. Using the phase-1
#' random assignment as an instrument within each site, the MSMT-IV strategy
#' accommodates noncompliance, unmeasured pretreatment confounding, and measured
#' posttreatment confounding through the intermediate outcomes. One call goes
#' from a data file or data frame to results, imputing missing values when
#' needed.
#'
#' The estimand is `delta3 = E{Y3(1,1,1) - Y3(0,0,0)}`, the average over sites
#' of the site-specific cumulative ATE, so each site is weighted equally. The
#' two-phase effect `delta2 = E{Y2(1,1) - Y2(0,0)}` is also reported. The
#' current version implements three phases with full compliance in phase 1, so
#' that phase-1 assignment and receipt coincide; interventions with more than
#' three phases will be supported in a future version.
#'
#' Estimation follows four steps. In Step 1, within each site, the treatments
#' `D2`, `D3`, and `D2 * D3` and the outcomes `Y1`, `Y2`, and `Y3` are regressed
#' on the phase-1 assignment, adjusting for the covariates centered at the site
#' mean, with slopes shared by both assignment arms. This gives the site-specific
#' intention-to-treat (ITT) effects of the assignment and the take-up rates of
#' the treatments among units assigned to treatment. In Step 2, the ITT effect
#' on `Y2` is regressed across sites on the ITT effect on `D2`, the take-up rate
#' of `D2`, and the ITT effect on `Y1`; the ITT effect on `Y3` is regressed on the
#' ITT effects on `D2`, `D3`, `Y1`, and `Y2` and on four interaction terms (the
#' take-up rates of `D2`, `D3`, and `D2 * D3`, and the ITT effect on `D2 * D3`).
#' In Step 3, the coefficients are combined recursively from the phase-1 ATE to
#' `delta2` and `delta3`. In Step 4, a delete-one-site jackknife gives the
#' standard errors.
#'
#' Two estimators are reported. `MSMT_IV` keeps all four interaction terms.
#' `MSMT_IV_LASSO` selects them by the LASSO: all eight phase-3 predictors are
#' fitted jointly, with an intercept and glmnet's standardization, penalizing
#' only the four interaction coefficients; the penalty is chosen by
#' leave-one-site-out cross-validation with the one-standard-error rule, the
#' selected model is refitted by OLS, and the jackknife repeats the selection at
#' every deletion. The phase-2 equation is the same in both.
#'
#' Intervals are 95%, with a t critical value based on the pooled degrees of
#' freedom. With `critical = "z"` (the default), the complete-data jackknife is
#' treated as having infinite degrees of freedom and imputed datasets are
#' pooled with Rubin's (1987) degrees of freedom, so a single complete dataset
#' gets a normal interval. With `critical = "t"`, the complete-data degrees of
#' freedom are `K - 1` (`K` sites), with the Barnard-Rubin (1999) adjustment for
#' imputed datasets, so a single complete dataset gets a t interval with `K - 1`
#' degrees of freedom. Effect sizes divide by the pooled
#' within-site SD of the outcome among units assigned to control in phase 1.
#'
#' The estimates rest on the identification assumptions of the MSMT-IV
#' strategy: (1) the phase-1 assignment is randomized within sites; (2) within
#' sites, individual treatment effects are uncorrelated with compliance, and the
#' carry-over coefficients of earlier outcomes are uncorrelated with the effects
#' on those outcomes; (3) across sites, the treatment-effect and carry-over
#' coefficients are independent of the site-level ITT effects, take-up rates,
#' and effects on earlier outcomes; and (4) the site-level predictors vary
#' enough across sites. The outcome models also assume that each later outcome
#' is linear in the earlier outcomes, with carry-over coefficients that do not
#' depend on the treatments received. Precision depends mainly on the number of
#' sites, and bias decreases as the number of units per site grows.
#'
#' Before estimation, the site-level regressions are checked for identification
#' (Assumption 4). The condition number of each regression's design matrix,
#' with its columns scaled to unit length (Belsley, Kuh, and Welsch, 1980),
#' measures how close its predictors come to being collinear across sites,
#' either because one barely varies across sites or because several vary
#' together; variance-decomposition proportions identify the predictors
#' involved. If a regression is exactly unidentifiable, the analysis stops and
#' names them. A condition number above 30 in the phase-2 regression, or in the
#' phase-3 terms used by both estimators, gives a warning, because the estimates
#' may then be very imprecise. The phase-3 design with all four interaction
#' terms is usually strongly collinear, which is why `MSMT_IV_LASSO` selects
#' among them, so it gives no warning.
#'
#' A path is read as a CSV file, with empty cells and `NA` as missing values;
#' recode other codes, such as `-99`, first. For a data frame or a file, the
#' columns named in `site`, `assignment`, `treatment`, `outcome`, and
#' `joint_treatment` are given the general names `site`, `D1`, `D2`, `D3`, `Y1`,
#' `Y2`, `Y3`, and `D2D3`. A list of data frames is taken as completed datasets
#' from another imputation and analyzed as given. The data are checked before
#' estimation: the columns must exist and, except for categorical covariates,
#' be numeric; the site and the phase-1
#' assignment must be observed; the treatments must be coded 0/1; the treatments
#' and outcomes must vary; every site needs units in both phase-1 arms; and at
#' least 10 sites are needed, since the phase-3 regression has 9 coefficients
#' and the jackknife leaves one site out. With covariates, the assignment effect
#' must be estimable within every site; sites where the assignment is collinear
#' with the covariates are named.
#'
#' If any column used in the analysis has missing values, the data are imputed
#' `m` times with the default variable-specific models of [mice::mice()]. Every
#' incomplete column except the site, `id`, and `ids` columns is imputed, with
#' all other columns and sum-to-zero site effects as predictors; missing
#' covariate values are imputed like any others. A categorical covariate is
#' imputed as one categorical variable, by mice's logistic or multinomial
#' regression, so each unit falls in exactly one category; it is turned into
#' indicators only for the analysis. Because every column enters
#' the imputation model, pass only the columns intended for it: the analysis
#' columns, identifiers, and auxiliary variables that help predict the missing
#' values. Drop text, dates, and other unrelated columns first. Units with a
#' missing phase-2, phase-3, or joint treatment value are dropped before
#' imputation by default, with a message giving their number, so the results
#' apply to units with complete treatment data, as in the Project STAR
#' application ([star3phase]). With `impute_treatment = TRUE` they are kept and
#' their treatment values imputed like other values, but the results then
#' depend heavily on the imputation model. Joint receipt is the `D2D3` column, created as
#' `D2 * D3` before imputation if absent and then imputed like the other
#' columns. Without missing values in the analysis columns, the data are
#' analyzed once.
#'
#' Imputed datasets are analyzed in parallel, one per core; the analysis
#' involves no random numbers, so the results are the same on any number of
#' cores. The imputation runs on one core, so that `seed` reproduces it
#' exactly. If `output_root` is given, the results are also written to a new
#' time-stamped folder inside it: `results_summary.csv` holds the pooled
#' results, `imputation_estimates.csv` their components and the phase-3 terms
#' LASSO selected, and `imputation_events.csv`, written only when mice reports
#' model changes, the affected imputation, variable, and predictor.
#'
#' @inheritParams analyze_data
#' @param data A path to a CSV file, a data frame with one row per unit, or a
#'   list of completed (imputed) data frames. Include only the columns needed
#'   for the analysis and the imputation.
#' @param joint_treatment Name of a column with joint receipt of the phase-2
#'   and phase-3 treatments (0/1), or `NULL`. Without it, joint receipt is the
#'   product of the two treatments.
#' @param id Name of the unit-identifier column, or `NULL`. It must be unique
#'   and observed, and it is excluded from imputation.
#' @param ids Names of further identifier columns to exclude from imputation,
#'   such as site identifiers in later phases, or `NULL`.
#' @param impute_treatment `FALSE` (the default) to drop units with missing
#'   treatment values before the analysis, or `TRUE` to impute those values.
#' @param m Number of imputations, used only when values are missing.
#' @param maxit Number of mice iterations.
#' @param seed Seed for the imputations.
#' @param output_root Folder in which a results folder is created, or `NULL` to
#'   write no files.
#' @return Invisibly, a list with `summary`, `estimates`, `imputation_events`,
#'   and `output_dir`. `summary` has one row per estimator and phase, with the
#'   cumulative effect (`estimate`), its standard error (`se`), degrees of
#'   freedom (`df`), 95% interval (`lower`, `upper`), the control SD
#'   (`control_sd`), the effect size and its interval (`effect_size`,
#'   `effect_size_lower`, `effect_size_upper`), the variance components, the
#'   complete-data reference (`critical`, `complete_data_df`), the critical value
#'   (`critical_value`), and the degrees-of-freedom method (`df_method`).
#'   `estimates` holds the per-dataset estimates, jackknife variances, and
#'   LASSO-selected terms; `imputation_events` the mice log of model changes, or
#'   `NULL`; and `output_dir` the results folder, or `NULL`. The main columns of
#'   `summary` are printed.
#' @references
#' Hong, G., Qin, X., Xu, Z., & Yang, F. (2026). Two-phase treatment with
#' noncompliance: Identifying the cumulative average treatment effect via
#' multisite instrumental variables. Journal of the Royal Statistical Society
#' Series A: Statistics in Society, qnag071. doi:10.1093/jrsssa/qnag071
#'
#' Reardon, S. F., & Raudenbush, S. W. (2013). Under what assumptions do
#' site-by-treatment instruments identify average causal effects? Sociological
#' Methods & Research, 42(2), 143-163.
#'
#' MacKinnon, J. G., Nielsen, M. O., & Webb, M. D. (2023). Fast and reliable
#' jackknife and bootstrap methods for cluster-robust inference. Journal of
#' Applied Econometrics, 38(5), 671-694. doi:10.1002/jae.2969
#'
#' Rubin, D. B. (1987). Multiple imputation for nonresponse in surveys. Wiley.
#'
#' Barnard, J., & Rubin, D. B. (1999). Small-sample degrees of freedom with
#' multiple imputation. Biometrika, 86(4), 948-955.
#'
#' Belsley, D. A., Kuh, E., & Welsch, R. E. (1980). Regression diagnostics:
#' Identifying influential data and sources of collinearity. Wiley.
#' @examples
#' \donttest{
#' # The Project STAR application. Missing outcomes and covariates are imputed
#' # with school effects; m = 2 keeps this example short.
#' fit <- msmtiv(star3phase, site = "school_id",
#'               covariates = c("gender", "race", "gkfreelunch", "age",
#'                              "gkrepeat", "gkspeced"),
#'               id = "student_id", ids = c("school_id_g1", "school_id_g2"), m = 2)
#' fit$summary
#' }
#'
#' \dontrun{
#' # The full application: m = 10 imputations (the default) and the result
#' # files. This takes several minutes.
#' fit <- msmtiv(star3phase, site = "school_id",
#'               covariates = c("gender", "race", "gkfreelunch", "age",
#'                              "gkrepeat", "gkspeced"),
#'               id = "student_id", ids = c("school_id_g1", "school_id_g2"),
#'               output_root = "star_results")
#' fit$summary
#' }
#' @export
msmtiv <- function(data, site = "site", assignment = "D1", treatment = c("D2", "D3"),
                         outcome = c("Y1", "Y2", "Y3"), covariates = NULL, joint_treatment = NULL,
                         id = NULL, ids = NULL, impute_treatment = FALSE, m = 10L,
                         maxit = 5L, seed = 2025L, critical = "z", output_root = NULL,
                         cores = max(1L, parallel::detectCores() - 1L, na.rm = TRUE)) {
  if (!is.numeric(m) || length(m) != 1L || !is.finite(m) || m < 1 || m != round(m))
    stop("m must be a positive whole number.")
  if (!isTRUE(impute_treatment) && !isFALSE(impute_treatment))
    stop("impute_treatment must be TRUE or FALSE.")
  if (!is.character(critical) || length(critical) != 1L || !critical %in% c("z", "t"))
    stop("critical must be \"z\" or \"t\".")
  if (is.character(data) && length(data) == 1L) {
    if (!file.exists(data)) stop("File not found: ", data)
    data <- utils::read.csv(data, na.strings = c("", "NA"), check.names = FALSE,
                            stringsAsFactors = FALSE)
  }
  events <- NULL
  if (is.data.frame(data)) {
    # One dataset: give its columns the general names and check it.
    roles <- check_roles(site, assignment, treatment, outcome, covariates, joint_treatment, id)
    d <- general_names(data, roles)
    absent <- setdiff(covariates, names(d))
    if (length(absent)) stop("Missing columns: ", paste(absent, collapse = ", "))
    categorical <- Filter(function(v) is_categorical(d[[v]]), covariates)
    d <- read_data(d, setdiff(covariates, categorical), id)
    extra <- setdiff(ids, names(d))
    if (length(extra)) stop("Columns not found in the data: ", paste(extra, collapse = ", "))
    # Units with missing treatments are dropped, or imputed if impute_treatment = TRUE.
    named <- c(D2 = treatment[1], D3 = treatment[2], D2D3 = joint_treatment)
    n_missing <- vapply(names(named), function(v) sum(is.na(d[[v]])), integer(1))
    if (any(n_missing > 0L)) {
      counts <- paste0(named[n_missing > 0L], ": ", n_missing[n_missing > 0L], collapse = ", ")
      if (impute_treatment) {
        message("Imputing missing treatment values (", counts, "); the results depend on ",
                "the imputation model.")
      } else {
        incomplete <- !stats::complete.cases(d[names(named)])
        before <- unique(as.character(d$site))
        d <- d[!incomplete, , drop = FALSE]
        rownames(d) <- NULL
        if (!nrow(d)) stop("Every unit has a missing treatment value.")
        lost <- setdiff(before, as.character(d$site))
        message("Dropped ", sum(incomplete), " units with missing treatment values (", counts,
                ")", if (length(lost)) paste0(", leaving no units in ", length(lost), " site(s)"),
                "; set impute_treatment = TRUE to impute them instead.")
        arms <- table(as.character(d$site), factor(d$D1, levels = 0:1))
        one_arm <- rownames(arms)[arms[, 1L] == 0L | arms[, 2L] == 0L]
        if (length(one_arm))
          stop("After dropping units with missing treatment values, these sites have units in ",
               "only one arm of ", assignment, ": ", paste(one_arm, collapse = ", "),
               ". Set impute_treatment = TRUE, or remove these sites.")
      }
    }
    # Categorical covariates are imputed as categories, so each unit has one.
    for (v in categorical) d[[v]] <- if (is.factor(d[[v]])) droplevels(d[[v]]) else factor(d[[v]])
    if (is.character(d$site)) d$site <- factor(d$site, levels = unique(d$site))
    # Impute only when a column used in the analysis has missing values.
    analysis <- c("D2", "D3", "D2D3", "Y1", "Y2", "Y3", covariates)
    if (any(vapply(d[analysis], anyNA, logical(1)))) {
      message("Imputing ", nrow(d), " units from ", length(unique(d$site)), " sites ", m, " times.")
      completed <- impute_data(d, c(id, ids), m = m, maxit = maxit, seed = seed)
      events <- attr(completed, "imputation_events")
    } else {
      completed <- list(d)
    }
    fit <- analyze_data(completed, covariates = covariates, joint_treatment = "D2D3",
                        critical = critical, cores = cores)
  } else {
    # A list: completed datasets from another imputation, analyzed as given.
    fit <- analyze_data(data, site, assignment, treatment, outcome, covariates, joint_treatment,
                        critical = critical, cores = cores)
  }
  out <- NULL
  if (!is.null(output_root)) {
    out <- new_run_directory(output_root)
    if (NROW(events)) utils::write.csv(events, file.path(out, "imputation_events.csv"), row.names = FALSE)
    utils::write.csv(fit$estimates, file.path(out, "imputation_estimates.csv"), row.names = FALSE,
                     na = "")
    utils::write.csv(fit$summary, file.path(out, "results_summary.csv"), row.names = FALSE)
    message("Results saved in ", out)
  }
  invisible(list(summary = fit$summary, estimates = fit$estimates, imputation_events = events,
                 output_dir = out))
}
