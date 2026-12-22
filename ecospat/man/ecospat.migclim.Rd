\name{ecospat.migclim}
\alias{ecospat.migclim}
\title{Use Standalone MigClim from ecospat}
\description{
Loads the optional standalone MigClim namespace or forwards a dispersal
simulation call to \code{MigClim.migrate()}.
}
\usage{ecospat.migclim(...)}
\arguments{
  \item{...}{Arguments passed directly to \code{MigClim.migrate()}.
    See \code{help("MigClim.migrate", package = "MigClim")} for inputs,
    defaults and outputs.}
}
\details{
With no arguments, the function checks compatibility and loads the
MigClim namespace without attaching the package or running a simulation.
To run with all standalone defaults, call \code{MigClim::MigClim.migrate()}
after that check. With arguments, the standalone function controls
defaults, return values, error handling and random number generation.

The compatibility check requires MigClim 1.6.2 or newer, a terra namespace
import, and the expected exported 19-argument migration signature,
including its defaults. The modernized development build and the
historical CRAN 1.6.2 release share a version number. These checks describe
interface compatibility. Scientific equivalence across versions requires
separate validation.

Install an approved standalone build from a local archive or binary before
using this feature. Package installation and distribution are handled
separately from the launcher.
}
\value{
With no arguments, invisible \code{NULL}. With arguments, the return value
of \code{MigClim.migrate()}. The accepted standalone build returns the
number of environmental steps as a visible integer on success.
}
\examples{
\dontrun{
# With a compatible standalone MigClim build installed:
ecospat.migclim()
initial <- data.frame(x = c(0, 1, 0), y = c(1, 1, 0),
                      occupied = c(1, 0, 0))
ecospat.migclim(initial, c(1000, 1000, 500), testMode = TRUE)
}
}
