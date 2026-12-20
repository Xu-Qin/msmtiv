#' msmtiv: MSMT-IV Estimation of Cumulative Effects in Multisite Multiphase Trials
#'
#' Implements the MSMT-IV estimator of the cumulative three-phase average
#' treatment effect in multisite trials where only the first-phase treatment
#' is randomized. The current version handles three-phase interventions; an
#' extension to more than three phases is planned. The main function is [msmtiv()]: from a data file or a data
#' frame, it checks the data with [read_data()], imputes missing values with
#' site effects using [impute_data()] when needed, and analyzes the data with
#' [analyze_data()]. [star3phase] holds the data of the Project STAR
#' application.
#'
#' @keywords internal
#' @import stats
"_PACKAGE"
