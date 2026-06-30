#' S3 Class Predicates
#'
#' @name mgt-classes
#' @keywords internal
NULL

#' Check if Object is a gstudy Object
#'
#' @param x An object to check.
#' @return TRUE if x is a gstudy object, FALSE otherwise.
#'
#' @export
is.gstudy <- function(x) {
  inherits(x, "gstudy")
}

#' Check if Object is an mgstudy Object
#'
#' @param x An object to check.
#' @return TRUE if x is an mgstudy object, FALSE otherwise.
#'
#' @export
is.mgstudy <- function(x) {
  inherits(x, "mgstudy")
}

#' Check if Object is a dstudy Object
#'
#' @param x An object to check.
#' @return TRUE if x is a dstudy object, FALSE otherwise.
#'
#' @export
is.dstudy <- function(x) {
  inherits(x, "dstudy")
}
