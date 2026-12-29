\name{QRNLMM-methods}
\alias{QRNLMM-methods}
\alias{AIC.QRNLMM}
\alias{BIC.QRNLMM}
\alias{extractAIC.QRNLMM}
\alias{logLik.QRNLMM}
\alias{nobs.QRNLMM}
\alias{coef.QRNLMM}
\alias{fitted.QRNLMM}
\alias{residuals.QRNLMM}
\alias{print.QRNLMM}
\alias{summary.QRNLMM}
\alias{print.summary.QRNLMM}
\alias{plot.QRNLMM}
\title{
S3 Methods for QRNLMM Objects
}
\description{
Standard S3 methods for printing, summarizing, plotting, and extracting
coefficients, fitted values, residuals, log-likelihoods, and information
criteria from models fitted by \code{\link{QRNLMM}}.
}
\usage{
\method{logLik}{QRNLMM}(object, ...)

\method{nobs}{QRNLMM}(object, ...)

\method{extractAIC}{QRNLMM}(fit, scale = 0, k = 2, ...)

\method{AIC}{QRNLMM}(object, ..., k = 2)

\method{BIC}{QRNLMM}(object, ...)

\method{coef}{QRNLMM}(object, ...)

\method{fitted}{QRNLMM}(object, ...)

\method{residuals}{QRNLMM}(object, ...)

\method{print}{QRNLMM}(x, digits = 5, ...)

\method{summary}{QRNLMM}(object, ...)

\method{print}{summary.QRNLMM}(x, digits = 5, ...)

\method{plot}{QRNLMM}(x, which = c("convergence", "quantiles"), CI = 95, ...)
}
\arguments{
  \item{object, fit, x}{
a fitted object of class \code{"QRNLMM"} (or \code{"summary.QRNLMM"} for
\code{print.summary.QRNLMM}).
}
  \item{scale}{
unused; included for consistency with \code{\link[stats]{extractAIC}}.
}
  \item{k}{
numeric; the penalty per parameter to be used in the AIC formula (default
\code{k = 2}).
}
  \item{digits}{
integer; number of decimal places for printed numeric output.
}
  \item{which}{
character; \code{"convergence"} (default) plots SAEM parameter traces, or
\code{"quantiles"} plots parameter profiles with confidence bands for
multi-quantile fits.
}
  \item{CI}{
confidence level (in \code{(0, 100)}) for quantile profile bands. Default = 95.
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
  \item{\code{coef}}{Named numeric vector (single quantile) or matrix of fixed
  effects with one column per quantile (multi-quantile).}
  \item{\code{fitted}, \code{residuals}}{Numeric vector (single quantile) or
  \code{data.frame} with one column per quantile (multi-quantile).}
  \item{\code{print}, \code{print.summary.QRNLMM}, \code{plot}}{Return the input
  object invisibly.}
  \item{\code{summary}}{An object of class \code{"summary.QRNLMM"}.}
}
}
\seealso{
\code{\link{QRNLMM}}, \code{\link{predict.QRNLMM}},
\code{\link[stats]{AIC}}, \code{\link[stats]{BIC}},
\code{\link[stats]{extractAIC}}, \code{\link[stats]{logLik}},
\code{\link[stats]{nobs}}, \code{\link[stats]{coef}},
\code{\link[stats]{fitted}}, \code{\link[stats]{residuals}}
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
             MaxIter = 50, show.convergence = FALSE, verbose = FALSE)
print(m1)
summary(m1)
coef(m1)
head(fitted(m1))
head(residuals(m1))
logLik(m1)
nobs(m1)
extractAIC(m1)
AIC(m1)
BIC(m1)
plot(m1, which = "convergence")
}
}
\keyword{methods}
\keyword{models}
