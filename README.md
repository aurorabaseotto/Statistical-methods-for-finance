This repository contains a project on volatility modelling that I completed with 2 other students for the course Statistical Methods and Models for Finance.

The project contributed 30% toward the final grade for the course and was graded 30/30. My final grade for the course, including the oral exam, was 29/30.

In this project, we implemented the estimation of a GARCH(1,1) model with constant mean by maximum likelihood, deriving the gradient and the Hessian analytically and computing both ML and robust (QML) standard errors.

We tested the procedure on simulated data and ran a Monte Carlo study to evaluate the bias, variance and asymptotic normality of the estimators as the sample size grows.

We then applied the model to the daily returns of the STOXX Europe 600 index from 2004 to 2026, checking the residuals and comparing the estimated volatility with the Parkinson estimator.

The code was written in R. The report is in Italian.
