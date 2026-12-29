\name{qrNLMM-package}
\alias{qrNLMM-package}
\docType{package}
\title{
Quantile Regression for Nonlinear Mixed-Effects Models
}
\description{
Performs quantile regression for nonlinear mixed-effects models using the
Stochastic Approximation of the EM (SAEM) algorithm for a single quantile or a
set of quantiles via the asymmetric Laplace distribution (ALD). Also provides
prediction and graphical summaries for assessing convergence and model fit.
}
\author{
Christian E. Galarza <\email{cgalarza88@gmail.com}> and
Victor H. Lachos <\email{hlachos@uconn.edu}>

Maintainer: Christian E. Galarza <\email{cgalarza88@gmail.com}>
}
\references{
Galarza, C. E., Castro, L. M., Louzada, F. & Lachos, V. H. (2020). Quantile
regression for nonlinear mixed effects models: a likelihood based perspective.
\emph{Statistical Papers}, 61, 1281--1307.
\doi{10.1007/s00362-018-0988-y}

Delyon, B., Lavielle, M. & Moulines, E. (1999). Convergence of a stochastic
approximation version of the EM algorithm. \emph{Annals of Statistics}, 27(1),
94--128.
}
\seealso{
\code{\link{QRNLMM}}, \code{\link{QRNLMM-methods}}, \code{\link{predict.QRNLMM}},
\code{\link{Soybean}}, \code{\link{HIV}}, \code{\link{group.plots}}
}
\examples{
# See examples for QRNLMM and predict.QRNLMM linked above.
}
\keyword{package}
\keyword{quantile}
\keyword{nonlinear mixed models}
\keyword{ALD}
