# ---- Package versions in SAIL ----

# The versions in OpenSAFELY's r:v3 image, which the England analysis uses, so that both nations run the same
# versions of these packages. In SAIL, setup_packages.R installs them, with the packages they need, into the
# folder r_library next to run_nation.R. PACKAGE_SNAPSHOT is the copy of CRAN, as on 8 September 2026, that r:v3
# was built from. SAIL can't reach it, so in SAIL the packages they need come from R's own library or from a CRAN
# mirror at its current versions, and some differ from r:v3's. The analysis scripts and the trial run put r_library
# first on R's library path whenever it exists (use_project_library()). OpenSAFELY jobs have no r_library and use
# the image's packages. Each package comes before any package that needs it.
PINNED_PACKAGES <- c(survival = "3.8-11", ggplot2 = "4.0.3", flexsurv = "2.3.2", rdrobust = "4.0.0", readr = "2.2.0")
PACKAGE_SNAPSHOT <- "https://packagemanager.posit.co/cran/2026-09-08"

# Put the r_library folder under `root` first on R's library path, if it exists, and check that each package
# in PINNED_PACKAGES loads from there at its pinned version. Returns the folder, or "" if there is none.
use_project_library <- function(root) {
  lib <- file.path(root, "r_library")
  if (!dir.exists(lib)) return("")
  lib <- normalizePath(lib)
  .libPaths(c(lib, .libPaths()))
  for (p in names(PINNED_PACKAGES)) {
    want <- package_version(PINNED_PACKAGES[[p]])
    have <- tryCatch(utils::packageVersion(p, lib.loc = lib), error = function(e) NULL)
    if (is.null(have) || have != want) {
      stop(p, " ", PINNED_PACKAGES[[p]], " is not installed in ", lib, ". Run setup_packages.R again")
    }
    if (isNamespaceLoaded(p) && package_version(getNamespaceVersion(p)) != want) {
      stop(p, " ", getNamespaceVersion(p), " is already loaded from another library. Start a new R session")
    }
  }
  lib
}

# The versions in use of the packages in PINNED_PACKAGES, for the log and settings.csv. "none" if not installed.
package_versions <- function() vapply(names(PINNED_PACKAGES), function(p) {
  tryCatch(as.character(utils::packageVersion(p)), error = function(e) "none")
}, "")

# The names of those whose version in use is not the pinned one.
off_version <- function(have = package_versions()) {
  names(have)[have == "none" | vapply(names(have), function(p) {
    have[[p]] != "none" && package_version(have[[p]]) != package_version(PINNED_PACKAGES[[p]])
  }, logical(1))]
}
