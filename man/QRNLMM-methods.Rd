\name{QRNLMM-methods}
\alias{QRNLMM-methods}
\alias{AIC.QRNLMM}
\alias{BIC.QRNLMM}
\alias{extractAIC.QRNLMM}
\alias{logLik.QRNLMM}
\alias{nobs.QRNLMM}
\title{
Model Selection and Extractor Methods for QRNLMM Objects
}
\description{
S3 methods to extract the log-likelihood, number of observations, and
information criteria (\code{AIC}, \code{BIC}, and \code{extractAIC}) from models
fitted by \code{\link{QRNLMM}}.
}
\usage{
\method{logLik}{QRNLMM}(object, ...)

\method{nobs}{QRNLMM}(object, ...)

\method{extractAIC}{QRNLMM}(fit, scale = 0, k = 2, ...)

\method{AIC}{QRNLMM}(object, ..., k = 2)

\method{BIC}{QRNLMM}(object, ...)
}
\arguments{
  \item{object, fit}{
a fitted object of class \code{"QRNLMM"}.
}
  \item{scale}{
unused; included for consistency with \code{\link[stats]{extractAIC}}.
}
  \item{k}{
numeric; the penalty per parameter to be used in the AIC formula (default
\code{k = 2}).
}
  \item{\dots}{
optionally, additional single-quantile \code{"QRNLMM"} objects for model
comparison in \code{AIC} and \code{BIC}; ignored by other methods.
}
}
\value{
\describe{
  \item{\code{logLik}}{For a single-quantile fit, an object of class
  \code{"logLik"} with attributes \code{df} (number of parameters) and
  \code{nobs}. For a multi-quantile fit, a named list of \code{"logLik"}
  objects.}
  \item{\code{nobs}}{An integer giving the total number of observations.}
  \item{\code{extractAIC}}{For a single-quantile fit, a numeric vector of length
  2 with names \code{edf} and \code{AIC}. For a multi-quantile fit, a numeric
  matrix with columns \code{edf} and \code{AIC}.}
  \item{\code{AIC}, \code{BIC}}{For a single object, a numeric scalar
  (single-quantile fit) or named numeric vector (multi-quantile fit). When
  multiple single-quantile objects are supplied, a \code{data.frame} with
  columns \code{df} and \code{AIC} (or \code{BIC}).}
}
}
\seealso{
\code{\link{QRNLMM}}, \code{\link{predict.QRNLMM}},
\code{\link[stats]{AIC}}, \code{\link[stats]{BIC}},
\code{\link[stats]{extractAIC}}, \code{\link[stats]{logLik}},
\code{\link[stats]{nobs}}
}
\examples{
\dontrun{
data(Soybean)
exprNL <- expression((fixed[1] + random[1]) /
                     (1 + exp(((fixed[2] + random[2]) - x) /
                              (fixed[3] + random[3]))))
initial <- c(max(Soybean$weight), 0.6 * max(Soybean$weight),
             0.73 * max(Soybean$weight))
m1 <- QRNLMM(Soybean$weight, Soybean$Time, Soybean$Plot, initial, exprNL,
             MaxIter = 50, verbose = FALSE)
logLik(m1)
nobs(m1)
extractAIC(m1)
AIC(m1)
BIC(m1)
}
}
\keyword{methods}
\keyword{models}
