\name{ecospat.Epred}

\alias{ecospat.Epred}

\title{Prediction Mean}

\description{Calculate the mean (or weighted mean) of several predictions.}

\usage{ecospat.Epred (x, w=rep(1,ncol(x)), th=0)}

\arguments{
  \item{x}{A numeric matrix or data frame of SDM predictions, with models in columns.}
  \item{w}{Weights supplied by the caller, one per prediction column. The default assigns equal weights.}
  \item{th}{Threshold for binarization; zero disables binarization.}
}

\details{Combines the prediction columns supplied by the caller using the supplied weights.
Model selection and weight estimation are performed by the caller; the function
does not rank models or select a fixed number of them.

With nonzero \code{th}, predictions below the threshold are set to zero and
predictions at or above it are set to one before aggregation. With \code{th = 0},
predictions are averaged without binarization. Missing values (\code{NA} or
\code{NaN}) are preserved by the binary transformation and are not omitted
when calculating the weighted mean.}

\value{Returns the input-model columns followed by the ensemble column \code{E}.
With nonzero \code{th}, binary prediction columns and their weighted mean are
multiplied by 1,000 and rounded; the result is a matrix. With \code{th = 0},
the original prediction columns are preserved and only the weighted mean is
rounded. Matrix input then returns a matrix, while data-frame input returns
a data frame.}

\author{
Blaise Petitpierre \email{bpetitpierre@gmail.com},
with contributions from Antoine Adde \email{antoine.adde@unil.ch}.
}

\references{
        
Boyce, M.S.,  P.R. Vernier, S.E. Nielsen and  F.K.A. Schmiegelow. 2002. Evaluating resource selection functions. \emph{Ecol. Model.}, \bold{157}, 281-300.

Marmion, M., M. Parviainen, M. Luoto, R.K. Heikkinen andW.  Thuiller. 2009. Evaluation of consensus methods in predictive species distribution modelling.  \emph{Diversity and Distributions}, \bold{15}, 59-69.

}

\examples{
x <- ecospat.testData[c(92,96)]
mean <- ecospat.Epred (x, w=rep(1,ncol(x)), th=0.5)
}