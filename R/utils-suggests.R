# GitHub-only engines (tauFisher, TimeSignatR, zeitzeiger) are optional and are
# deliberately NOT declared in DESCRIPTION: Bioconductor's build servers cannot
# install them, and R CMD check stops with an ERROR when a package listed in
# Suggests is unavailable. Each wrapper checks for its package at call time
# (.requireEngine) and looks its functions up at run time (.engineFun).

.requireEngine <- function(pkg, install) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop(
      pkg, " is required for this engine but is not installed.\n",
      "Install it with: ", install,
      call. = FALSE
    )
  }
}

.engineFun <- function(pkg, name) getExportedValue(pkg, name)
