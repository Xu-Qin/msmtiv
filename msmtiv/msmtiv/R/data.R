#' Project STAR three-phase analysis sample
#'
#' The data of the Project STAR application: 3,547 students who attended the 75
#' participating schools from kindergarten through Grade 2 with complete
#' class-type data in all three years, one row per student. In kindergarten,
#' students were randomly assigned within schools to small classes (13 to 17
#' students) or regular classes (22 to 25 students, with or without an aide).
#' Noncompliance arose afterwards: 99 students (9%) assigned to small classes
#' and 288 (12%) assigned to regular classes switched class type in Grade 1 or
#' Grade 2. Outcomes are missing for 6.5% (`Y1`), 3.6% (`Y2`), and 5.1% (`Y3`) of
#' the students; [msmtiv()] imputes them.
#'
#' @format A data frame with 3,547 rows and 24 columns:
#' \describe{
#'   \item{student_id}{STAR student identifier.}
#'   \item{school_id}{Kindergarten school, the site in the analysis.}
#'   \item{school_id_g1, school_id_g2}{Grade 1 and Grade 2 school identifiers.}
#'   \item{D1, D2, D3}{Small class (1) or regular class with or without an aide
#'     (0) in kindergarten, Grade 1, and Grade 2. Kindergarten assignment and
#'     receipt coincide.}
#'   \item{D2D3}{`D2 * D3`, joint receipt in Grades 1 and 2.}
#'   \item{Y1, Y2, Y3}{Stanford Achievement Test reading plus math scale scores
#'     in kindergarten, Grade 1, and Grade 2; missing if either score is
#'     missing.}
#'   \item{gender, race}{Binary baseline gender and race indicators in the
#'     supplied STAR coding.}
#'   \item{gkfreelunch, gkspeced}{Binary kindergarten free-lunch and
#'     special-education indicators.}
#'   \item{gkrepeat}{Kindergarten repeat-status field, using the supplied binary
#'     coding.}
#'   \item{urbanicity_k}{Urbanicity of the kindergarten school, coded 1 to 4;
#'     constant within schools.}
#'   \item{age}{Age at kindergarten entry in years, using the supplied STAR
#'     analysis coding.}
#'   \item{reading_k, math_k, reading_g1, math_g1, reading_g2, math_g2}{Reading
#'     and math scale scores in kindergarten, Grade 1, and Grade 2, the
#'     components of `Y1`, `Y2`, and `Y3`.}
#' }
#' @source Tennessee's Student/Teacher Achievement Ratio (STAR) project. See
#'   Achilles, C. M. et al. (2008), "Tennessee's Student Teacher Achievement
#'   Ratio (STAR) project", Harvard Dataverse, doi:10.7910/DVN/SIWH9F.
#' @references
#' Finn, J. D., & Achilles, C. M. (1990). Answers and questions about class
#' size: A statewide experiment. American Educational Research Journal, 27(3),
#' 557-577.
#'
#' Word, E., Johnston, J., Bain, H., et al. (1990). The state of Tennessee's
#' Student/Teacher Achievement Ratio (STAR) Project: Technical report 1985-1990.
#' Tennessee State Department of Education.
#' @examples
#' str(star3phase)
#' # Students in small (D1 = 1) and regular (D1 = 0) kindergarten classes:
#' head(table(star3phase$school_id, star3phase$D1))
"star3phase"
