# MSMT-IV | three-phase multisite trials | December 2026
#
# Estimation code for MSMT-IV. msmtiv() (R/msmtiv.R) is the main function and
# accepts any column names; the functions below use these general names:
#   site                  Site identifier. This defines site k throughout.
#   id                    Optional unit-identifier column, named by the user.
#   D1, D2, D3            Treatment (= 1) or control (= 0) received in phases 1,
#                         2, and 3. Phase-1 assignment and receipt coincide.
#   D2D3                  D2 * D3, joint receipt in phases 2 and 3.
#   Y1, Y2, Y3            Outcomes at the ends of phases 1, 2, and 3.
#   covariates            Baseline covariates, named by the user.
#   ids                   Other identifier columns, excluded from imputation.
#
# In the Project STAR application, site is the kindergarten school (school_id),
# id is student_id, ids are school_id_g1 and school_id_g2, and the covariates
# are gender, race, gkfreelunch, age, gkrepeat, and gkspeced.
#
# With output_root, msmtiv() writes
# results_summary.csv with pooled cumulative ATEs, 95% intervals, and
# control-SD effect sizes, with the critical and complete_data_df columns
# describing the complete-data procedure and df_method, df, and critical_value
# the pooled interval; imputation_estimates.csv with their components and
# the optional terms retained in each full-data fit; and, when mice reports
# model changes, imputation_events.csv with the affected imputation, variable,
# and predictor. MSMT_IV uses all site-level predictors. MSMT_IV_LASSO selects
# interactions for phase 3.

SITE_RESPONSES <- c("D2", "D3", "D2D3", "Y1", "Y2", "Y3")

#' Read and check multisite trial data
#'
#' Reads a CSV file, or takes a data frame, with one row per unit and checks it
#' for the analysis. Empty
#' cells and `NA` are read as missing values. Other codes, such as `-99` or `.`,
#' are not recognized: recode them as `NA` or empty cells first, because a
#' numeric code like `-99` would otherwise be treated as a real value.
#' The columns `site`, `D1`, `D2`, `D3`, `Y1`, `Y2`, `Y3`,
#' and the `covariates` must be present and numeric (except `site`); `site` and
#' `D1` must be observed; the `id` column, if given, must be unique; the treatments must
#' be binary; `D2D3`, created as `D2 * D3` if absent, must agree with `D2 * D3`;
#' and there must be at least four sites, each with both arms of `D1`. Other
#' values may be missing; impute them with [impute_data()].
#'
#' @param path Path to a CSV file, or a data frame.
#' @param covariates Names of the baseline covariates, or `NULL`.
#' @param id Name of the unit-identifier column, or `NULL`.
#' @return The checked data frame.
#' @examples
#' d <- star3phase
#' names(d)[names(d) == "school_id"] <- "site"
#' d <- read_data(d, covariates = c("gender", "race", "gkfreelunch", "age",
#'                                  "gkrepeat", "gkspeced"), id = "student_id")
#' @keywords internal
#' @export
read_data <- function(path, covariates = NULL, id = NULL) {
  d <- if (is.data.frame(path)) path else
    utils::read.csv(path, na.strings = c("", "NA"), check.names = FALSE, stringsAsFactors = FALSE)
  if (!nrow(d) || anyDuplicated(names(d))) stop("Expected a nonempty CSV with unique headers.")
  required <- c("site", "D1", "D2", "D3", "Y1", "Y2", "Y3", covariates, id)
  missing <- setdiff(required, names(d))
  if (length(missing)) stop("Missing columns: ", paste(missing, collapse = ", "))
  if (!"D2D3" %in% names(d)) d$D2D3 <- d$D2 * d$D3
  fields <- c("D1", SITE_RESPONSES, covariates)
  numeric_ok <- vapply(d[fields], function(x)
    is.numeric(x) && all(is.na(x) | is.finite(x)), logical(1))
  if (!all(numeric_ok)) stop("Invalid numeric column: ", paste(fields[!numeric_ok], collapse = ", "))
  if (anyNA(d$site) || any(as.character(d$site) == "") || anyNA(d$D1))
    stop("Site and D1 must be observed.")
  if (!is.null(id) && (anyNA(d[[id]]) || anyDuplicated(d[[id]])))
    stop("Expected one row per ", id, ".")
  for (nm in c("D1", "D2", "D3", "D2D3"))
    if (any(!is.na(d[[nm]]) & !d[[nm]] %in% 0:1)) stop(nm, " must be binary.")
  known <- complete.cases(d[c("D2", "D3", "D2D3")])
  if (any(d$D2D3[known] != d$D2[known] * d$D3[known])) stop("D2D3 disagrees with D2 * D3.")
  arms <- table(d$site, factor(d$D1, levels = 0:1))
  if (nrow(arms) < 4L || any(arms == 0L))
    stop("Leave-one-site-out analysis requires multiple sites and both D1 arms in every site.")
  d
}

# Impute outcomes and auxiliaries with mice's default variable-specific models.
# Identifiers are excluded.
# Site sum contrasts encode site effects. A target with no observations at
# a particular site uses the mean intercept of its supported sites there.
#' Multiply impute multisite trial data with site effects
#'
#' Imputes every incomplete column except the identifiers with the default
#' variable-specific models of [mice::mice()], using all other non-identifier
#' columns as predictors. Missing values (`NA`) are found automatically; the
#' columns to impute need not be listed. Columns not used in the analysis are
#' imputed too and serve as predictors.
#' Sum-to-zero site contrasts encode site effects, and a target with no
#' observations at a site uses the mean intercept of its supported sites there.
#' The `site` column and the `ids` columns are identifiers: they are neither
#' imputed nor used as predictors. Factor columns are imputed with mice's
#' default models for categorical variables. Every other column enters the imputation
#' model, so pass only the columns intended for it. If no values
#' are missing, the result is `m` copies of the data. The completed datasets
#' can be passed to [msmtiv()].
#'
#' @param d A data frame from [read_data()].
#' @param ids Names of identifier columns to exclude, such as a unit
#'   identifier, or `NULL`.
#' @param m Number of imputations.
#' @param maxit Number of mice iterations.
#' @param seed Seed for mice.
#' @return A list of `m` completed data frames. Its `"imputation_events"`
#'   attribute holds the mice log of model changes.
#' @examples
#' \dontrun{
#' d <- star3phase
#' names(d)[names(d) == "school_id"] <- "site"
#' completed <- impute_data(d, ids = c("student_id", "school_id_g1", "school_id_g2"))
#' fit <- msmtiv(completed, covariates = c("gender", "race", "gkfreelunch", "age",
#'                                         "gkrepeat", "gkspeced"))
#' }
#' @keywords internal
#' @export
impute_data <- function(d, ids = NULL, m = 10L, maxit = 5L, seed = 2025L) {
  if (any(startsWith(names(d), "site_FE_")))
    stop("Input contains reserved site-effect column names.")
  original <- names(d)
  ids <- intersect(c("site", ids), original)
  targets <- setdiff(original[vapply(d, anyNA, logical(1))], ids)
  if (!length(targets)) return(rep(list(d[original]), m))
  sites <- sort(unique(as.character(d$site)))
  index <- match(as.character(d$site), sites)
  K <- length(sites)
  counts <- vapply(targets, function(v) tabulate(index[!is.na(d[[v]])], K), integer(K))
  if (any(colSums(counts) == 0L)) stop("An imputation target has no observed values.")
  reference <- which.max(apply(counts, 1L, min))
  if (any(counts[reference, ] == 0L))
    stop("No common reference site has observations on every imputation target.")
  if (any(counts == 0L))
    warning(sum(counts == 0L), " site-by-variable combinations have no observations. ",
            "Their imputation uses the mean intercept of the supported sites.", call. = FALSE)
  site_terms <- sprintf("site_FE_%04d", seq_len(K))
  others <- setdiff(seq_len(K), reference)
  for (j in others) d[[site_terms[j]]] <- as.integer(index == j) - as.integer(index == reference)

  predictors <- mice::make.predictorMatrix(d)
  predictors[,] <- 0L
  method <- mice::make.method(d)
  method[setdiff(names(method), targets)] <- ""
  for (j in seq_along(targets)) {
    v <- targets[j]
    ordinary <- setdiff(original, c(ids, v))
    observed <- !is.na(d[[v]])
    # A fully observed covariate constant within sites is already represented
    # by the site effects. Check constancy on each target's estimation rows.
    within_constant <- vapply(d[ordinary], function(column) {
      if (anyNA(column)) return(FALSE)
      all(vapply(split(column[observed], index[observed]),
                 function(x) length(unique(x)) <= 1L, logical(1)))
    }, logical(1))
    predictors[v, ordinary[!within_constant]] <- 1L
    supported <- intersect(others, which(counts[, j] > 0L))
    predictors[v, site_terms[supported]] <- 1L
  }
  imp <- mice::mice(d, m = m, maxit = maxit, method = method, predictorMatrix = predictors,
                    seed = seed, printFlag = FALSE)
  fe <- site_terms[others]
  if (any(imp$method[targets] != method[targets]) ||
      any(imp$predictorMatrix[targets, fe, drop = FALSE] != predictors[targets, fe, drop = FALSE]))
    stop("An imputation target or required site effect was removed at setup.")
  events <- imp$loggedEvents
  if (NROW(events)) {
    active <- events$it > 0 & events$dep %in% targets
    has_fe <- targets[rowSums(predictors[targets, fe, drop = FALSE]) > 0L]
    lost <- grepl("site_FE_", events$out, fixed = TRUE) |
      (grepl("All predictors are constant", events$out, fixed = TRUE) & events$dep %in% has_fe)
    if (any(active & lost)) stop("A required site effect was removed during imputation.")
  }
  datasets <- lapply(seq_len(m), function(i) {
    completed <- mice::complete(imp, i)[original]
    if (anyNA(completed[targets]) || !identical(completed$site, d$site))
      stop("Incomplete imputation or changed site ID in dataset ", i, ".")
    completed
  })
  attr(datasets, "imputation_events") <- events
  datasets
}

# Step 1 uses an additive covariate adjustment for each response within each site.
# D1 is the initial randomized assignment. Covariate slopes are shared by both arms.
# Centering X at the site mean makes the intercept the adjusted control
# mean. Adding the D1 coefficient gives the adjusted treated mean.
site_estimates <- function(d, covariates) {
  groups <- split(seq_len(nrow(d)), factor(d$site, levels = unique(d$site)))
  rows <- lapply(groups, function(ii) {
    site_data <- d[ii, , drop = FALSE]
    design <- cbind("(Intercept)" = 1, D1 = site_data$D1)
    if (length(covariates)) {
      X <- scale(as.matrix(site_data[covariates]), center = TRUE, scale = FALSE)
      design <- cbind(design, X)
    }
    fit <- lm.fit(design, as.matrix(site_data[SITE_RESPONSES]))
    # Allow covariates only when the assignment effect is estimable.
    check_contrast(fit, as.numeric(colnames(design) == "D1"))
    b <- fit$coefficients
    itt <- b["D1", ]
    uptake <- b["(Intercept)", 1:3] + itt[1:3]
    c(setNames(itt, paste0("ITT_", names(itt))), setNames(uptake, paste0("beta_", names(uptake))))
  })
  sites <- data.frame(site = names(groups), do.call(rbind, rows), row.names = NULL)
  if (any(!is.finite(as.matrix(sites[-1L])))) stop("A required within-site estimate is missing.")
  sites
}

# In each site, ITT_A is the effect of D1 on A. beta_A is treatment
# receipt (or joint receipt) under D1 = 1. In the Y3 equation, the four
# optional regressors below multiply pi_12, pi_13, pi_23, and pi_123.
PHASE2_TERMS <- c("ITT_D2", "beta_D2", "ITT_Y1")
PHASE3_REQUIRED <- c("ITT_D2", "ITT_D3", "ITT_Y1", "ITT_Y2")
PHASE3_OPTIONAL <- c("beta_D2", "beta_D3", "ITT_D2D3", "beta_D2D3")
PHASE3_TERMS <- c("ITT_D2", "beta_D2", "ITT_D3", "beta_D3",
                  "ITT_D2D3", "beta_D2D3", "ITT_Y1", "ITT_Y2")

# A linear contrast is identifiable if it respects the same column
# dependencies as the fitted design. Use the QR pivot order recorded by lm.
check_contrast <- function(fit, weights) {
  p <- ncol(fit$qr$qr)
  r <- fit$rank
  if (length(weights) != p || any(!is.finite(weights)) || r < 1L)
    stop("Invalid OLS contrast or empty design.")
  if (r == p) return(invisible(TRUE))
  R <- qr.R(fit$qr)
  keep <- seq_len(r)
  drop <- seq.int(r + 1L, p)
  relation <- backsolve(R[keep, keep, drop = FALSE], R[keep, drop, drop = FALSE])
  w <- weights[fit$qr$pivot]
  error <- w[drop] - as.numeric(crossprod(relation, w[keep]))
  scale <- 1 + abs(w[drop]) + colSums(abs(relation) * abs(w[keep]))
  if (any(abs(error) > fit$qr$tol * scale))
    stop("The requested contrast is not estimable in this regression.")
  invisible(TRUE)
}

ols_contrast <- function(fit, weights) {
  b <- coef(fit)
  w <- weights[names(b)]
  check_contrast(fit, w)
  identified <- !is.na(b)
  value <- sum(w[identified] * b[identified])
  if (!is.finite(value)) stop("Non-finite OLS contrast.")
  unname(value)
}

# Fit the eight phase-3 predictors jointly. glmnet estimates the intercept,
# required coefficients and predictor scales again on each training fold.
# One row represents one school in the current full or jackknife sample.
select_interactions <- function(sites, tolerance = 1e-8) {
  X <- as.matrix(sites[c(PHASE3_REQUIRED, PHASE3_OPTIONAL)])
  y <- sites$ITT_Y3
  K <- nrow(X)
  if (any(!is.finite(X)) || any(!is.finite(y))) stop("Non-finite phase-3 regression data.")

  # Check identifiability without transforming the outcome or predictors.
  required <- cbind(1, X[, PHASE3_REQUIRED, drop = FALSE])
  if (qr(required)$rank < ncol(required)) stop("Required phase-3 predictors are rank deficient.")
  if (qr(cbind(required, y))$rank == ncol(required) || qr(cbind(1, X))$rank == ncol(required))
    return(character())

  # Only the interaction coefficients pi_12, pi_13, pi_23 and pi_123 are penalized.
  penalty <- as.numeric(colnames(X) %in% PHASE3_OPTIONAL)
  cv <- glmnet::cv.glmnet(
    x = X, y = y, family = "gaussian", alpha = 1,
    penalty.factor = penalty, intercept = TRUE, standardize = TRUE,
    foldid = seq_len(K), grouped = FALSE, type.measure = "mse", parallel = FALSE
  )
  if (length(cv$lambda.1se) != 1L || !is.finite(cv$lambda.1se))
    stop("No finite cross-validated LASSO penalty.")

  # glmnet returns coefficients on the input scale. The caller refits the
  # selected interactions and all four required terms by ordinary least squares.
  b <- as.matrix(coef(cv, s = "lambda.1se"))[PHASE3_OPTIONAL, 1L]
  if (any(!is.finite(b))) stop("Non-finite phase-3 LASSO coefficients.")
  PHASE3_OPTIONAL[abs(b) > tolerance]
}

# Each row is one equally weighted site. In the Y2 equation, the intercept,
# ITT_D2, and beta_D2 coefficients estimate pi_1, pi_2, and pi_12 for Y2.
# In the Y3 equation, the intercept, ITT_D2, and ITT_D3 coefficients estimate
# pi_1, pi_2, and pi_3 for Y3. The four optional terms give its interaction
# effects. The coefficients on earlier outcome ITTs are carry-over effects
# theta. The cumulative contrasts use delta_1 and then delta_2 as weights.
fit_msmt <- function(sites, lasso = FALSE) {
  delta1 <- mean(sites$ITT_Y1)
  fit2 <- lm(reformulate(PHASE2_TERMS, "ITT_Y2"), data = sites)
  contrast2 <- c("(Intercept)" = 1, ITT_D2 = 1, beta_D2 = 1, ITT_Y1 = delta1)
  delta2 <- ols_contrast(fit2, contrast2)
  terms3 <- if (lasso) c(PHASE3_REQUIRED, select_interactions(sites)) else PHASE3_TERMS
  fit3 <- lm(reformulate(terms3, "ITT_Y3"), data = sites)
  contrast3 <- setNames(rep(1, length(terms3) + 1L), c("(Intercept)", terms3))
  contrast3[c("ITT_Y1", "ITT_Y2")] <- c(delta1, delta2)
  delta3 <- ols_contrast(fit3, contrast3)
  list(delta2 = delta2, delta3 = delta3, fit2 = fit2, fit3 = fit3,
       contrast2 = contrast2, contrast3 = contrast3,
       interactions = intersect(PHASE3_OPTIONAL, terms3))
}

# Reserve a directory for this invocation, including concurrent starts.
new_run_directory <- function(root) {
  if (!dir.exists(root) && !dir.create(root, recursive = TRUE, showWarnings = FALSE) &&
      !dir.exists(root)) stop("Cannot create output root: ", root)
  stem <- paste0(format(Sys.time(), "%Y%m%d_%H%M%S"), "_", Sys.getpid())
  for (i in 0:9999) {
    path <- file.path(root, if (i == 0L) stem else paste0(stem, "_", i))
    if (dir.create(path, showWarnings = FALSE)) return(normalizePath(path))
    if (!dir.exists(path)) stop("Cannot create output directory: ", path)
  }
  stop("Unable to allocate a run directory.")
}

# Pooled within-site variance among phase-1 controls for each outcome.
# Standardizing by its square root expresses the cumulative ATE in control SDs.
control_variance <- function(d, outcome) {
  controls <- d[d$D1 == 0L, c("site", outcome)]
  groups <- split(controls[[outcome]], controls$site, drop = TRUE)
  df <- nrow(controls) - length(groups)
  if (df <= 0L) stop("No within-site control degrees of freedom.")
  sum(vapply(groups, function(y) sum((y - mean(y))^2), numeric(1))) / df
}

analyze_imputation <- function(d, imputation, covariates) {
  sites <- site_estimates(d, covariates)
  K <- nrow(sites)
  # Phase 2 has the same equation in the two models. For phase 3 the LASSO
  # model repeats cross-validation and the post-selection fit at every deletion.
  full <- fit_msmt(sites)
  selected <- fit_msmt(sites, lasso = TRUE)
  values <- function(full, selected) c(full$delta2, full$delta3, selected$delta3)
  leave_one_out <- vapply(seq_len(K), function(k) {
    retained <- sites[-k, , drop = FALSE]
    tryCatch(values(fit_msmt(retained), fit_msmt(retained, lasso = TRUE)),
      error = function(e) stop("Omitting site ", sites$site[k], ": ", conditionMessage(e)))
  }, numeric(3))
  deviations <- sweep(leave_one_out, 1L, rowMeans(leave_one_out), "-")
  U <- (K - 1) / K * rowSums(deviations^2)
  Q <- values(full, selected)
  if (any(!is.finite(c(Q, U)))) stop("Incomplete site jackknife in imputation ", imputation)
  control_var_Y2 <- control_variance(d, "Y2")
  control_var_Y3 <- control_variance(d, "Y3")
  # Report both methods at each phase so their common phase-2 result is explicit.
  index <- c(1L, 2L, 1L, 3L)
  data.frame(imputation = imputation, method = rep(c("MSMT_IV", "MSMT_IV_LASSO"), each = 2L),
    phase = rep(2:3, 2L), outcome = rep(c("Y2", "Y3"), 2L),
    estimate = Q[index], jackknife_variance = U[index],
    within_site_control_variance = rep(c(control_var_Y2, control_var_Y3), 2L),
    selected_phase3_terms = c(NA, NA, NA, paste(selected$interactions, collapse = ", ")))
}

# Pool each estimand across imputations using Rubin's rules. W averages the
# delete-site jackknife variances and B measures variation across completed
# datasets. Both options use the same pooled estimate and standard error.
# The fraction (phi) is the share of total variance due to imputation.
# The choice of complete-data reference determines the pooled degrees of freedom.
# With a single complete dataset, B = 0 and the complete-data df apply.
pool_imputations <- function(est, K, critical = "z") {
  critical <- match.arg(critical, c("z", "t"))
  keys <- unique(est[c("method", "phase", "outcome")])
  rows <- lapply(seq_len(nrow(keys)), function(i) {
    key <- keys[i, ]
    x <- est[est$method == key$method & est$phase == key$phase, ]
    M <- nrow(x)
    q <- mean(x$estimate)
    W <- mean(x$jackknife_variance)
    B <- if (M > 1L) var(x$estimate) else 0
    total <- W + (1 + 1 / M) * B
    if (!is.finite(total) || W <= 0) stop("Invalid pooled variance.")
    fraction <- (1 + 1 / M) * B / total
    if (critical == "z") {
      complete_df <- Inf
      df_method <- "Rubin"
      df <- if (fraction == 0) Inf else (M - 1L) / fraction^2
    } else {
      complete_df <- K - 1L
      df_method <- "Barnard-Rubin"
      observed_df <- complete_df * (complete_df + 1) / (complete_df + 3) * W / total
      df <- if (M > 1L) 1 / (fraction^2 / (M - 1L) + 1 / observed_df) else complete_df
    }
    if (M == 1L) df_method <- "complete data"
    # When B = 0 and the complete-data reference is normal, qt uses its normal limit.
    critical_value <- qt(0.975, df = df)
    se <- sqrt(total)
    limits <- q + c(-1, 1) * critical_value * se
    s <- sqrt(mean(x$within_site_control_variance))
    if (!is.finite(s) || s <= 0) stop("Invalid control SD for ", key$outcome)
    data.frame(key, n_sites = K, n_imputations = M, estimate = q, se = se, df = df,
      lower = limits[1L], upper = limits[2L], control_sd = s, effect_size = q / s,
      effect_size_lower = limits[1L] / s, effect_size_upper = limits[2L] / s,
      within_variance = W, between_variance = B, added_variance = (1 + 1 / M) * B,
      total_variance = total, imputation_share_pct = 100 * fraction, complete_data_df = complete_df,
      critical = critical, critical_value = critical_value, df_method = df_method)
  })
  do.call(rbind, rows)
}
