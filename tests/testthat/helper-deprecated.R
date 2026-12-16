# A1: some exports are deprecated and warn when called from outside the
# package, which includes these tests. Tests that use them as tools rather than
# test the deprecation itself go through this, so the warning is not noise.
without_deprecation <- function(expr) {
  suppressWarnings(expr, classes = "deprecatedWarning")
}
