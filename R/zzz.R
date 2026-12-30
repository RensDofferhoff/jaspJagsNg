#' Module descriptor for `jaspJagsNg` (discovered by `jaspNg`).
#' @export
MODULE <- jaspNg::jasp_module(
  name     = "jaspJagsNg",
  version  = "0.1.0",
  analyses = list(
    JAGS = JAGS
  )
)

.onLoad <- function(libname, pkgname) {
  jaspNg::jasp_bind_package_metadata(asNamespace(pkgname), pkgname)
}
