"""The other marker tests of Seurat, for one gene.

They take the distinct values of the gene and the number of cells that have each one
in the group (`one`) and in the rest (`two`). The regressions repeat the iterations of
glm() and MASS::glm.nb(), because the p-values of the genes that are only in one of the
sides depend on where they stop. They return NaN if there is no p-value, and NOT_TESTED
for the genes that Seurat leaves out.
"""

from __future__ import annotations

import math

import numpy as np
from scipy.special import gammaln, ndtr, polygamma, psi, stdtr, xlogy
from scipy.stats import norm

NOT_TESTED = 2.0
_EPSILON = 1e-8  # of glm.control()
_MAX_ITERATIONS = 25


def _moments(values, cells):
    n = cells.sum()
    mean = (cells @ values) / n
    if np.count_nonzero(cells) == 1:  # without rounding errors
        return n, values[cells > 0][0], 0.0
    return n, mean, cells @ (values - mean) ** 2 / (n - 1)


def t(values, one, two):
    n_1, mean_1, variance_1 = _moments(values, one)
    n_2, mean_2, variance_2 = _moments(values, two)
    error_1, error_2 = variance_1 / n_1, variance_2 / n_2
    error = error_1 + error_2
    if error == 0:
        return math.nan
    df = error**2 / (error_1**2 / (n_1 - 1) + error_2**2 / (n_2 - 1))
    return 2 * stdtr(df, -abs(mean_1 - mean_2) / math.sqrt(error))


def bimod(values, one, two):
    statistic = 2 * (_bimod_likelihood(values, one) + _bimod_likelihood(values, two)
                     - _bimod_likelihood(values, one + two))
    if math.isnan(statistic):
        return math.nan
    if statistic in (-math.inf, math.inf):
        return 1.0 if statistic < 0 else 0.0
    statistic = max(statistic, 0.0)
    # Upper tail of the chi-squared distribution with 3 degrees of freedom.
    return (math.erfc(math.sqrt(statistic / 2))
            + math.sqrt(2 * statistic / math.pi) * math.exp(-statistic / 2))


def _bimod_likelihood(values, cells):
    positive = (values > 0) & (cells > 0)
    n, n_positive = cells.sum(), cells[positive].sum()
    fraction = min(max(n_positive / n, 1e-5), 1 - 1e-5)
    result = (n - n_positive) * math.log(1 - fraction) + n_positive * math.log(fraction)
    if n_positive == 0:
        return result
    _, mean, variance = _moments(values[positive], cells[positive])
    if n_positive == 1:
        variance = 1.0
    elif variance == 0:
        return math.inf
    return result + cells[positive] @ norm.logpdf(values[positive], mean,
                                                  math.sqrt(variance))


def logistic(values, one, two):
    """Likelihood ratio test of the logistic regression of the group."""
    if len(values) == 1:
        return 1.0
    n_1, n_2 = one.sum(), two.sum()
    cells = one + two
    null = -2 * (n_1 * math.log(n_1 / (n_1 + n_2)) + n_2 * math.log(n_2 / (n_1 + n_2)))
    # glm() starts from the probabilities 0.25 and 0.75.
    weight = np.full(len(values), 0.1875)
    working = (two - one) * (math.log(3) + 0.25 / 0.1875) / cells
    old = -2 * (n_1 + n_2) * math.log(0.75)
    limit = np.finfo(float).eps
    for _ in range(_MAX_ITERATIONS):
        w = weight * cells
        center = (w @ values) / w.sum()
        slope = (w @ ((values - center) * working)) / (w @ (values - center) ** 2)
        eta = (w @ working) / w.sum() + slope * (values - center)
        odds = np.where(eta > 30, 1 / limit, np.where(eta < -30, limit, np.exp(
            np.clip(eta, -30, 30))))
        p, q = odds / (1 + odds), 1 / (1 + odds)
        deviance = -2 * (one @ np.log(q) + two @ np.log(p))
        if abs(deviance - old) / (abs(deviance) + 0.1) < _EPSILON:
            break
        old = deviance
        weight = p * q
        working = eta + (two * q - one * p) / (cells * weight)
    return math.erfc(math.sqrt(abs(null - deviance) / 2))


def _can_be_fitted(values, one, two):
    positive = values > 0
    return len(values) > 1 and max(one[positive].sum(), two[positive].sum()) >= 3


def _fit_groups(values, cells, theta=None, mean=None):
    """The means of the two groups and the p-value of their difference, with Poisson
    or, given theta, a negative binomial. The rows of cells are the groups."""

    def deviance_of(mean):
        mean = mean[:, None]
        if theta is None:
            each = xlogy(values, values / mean) - (values - mean)
        else:
            each = (values * np.log(np.maximum(1, values) / mean)
                    - (values + theta) * np.log((values + theta) / (mean + theta)))
        return 2 * (cells * each).sum()

    n = cells.sum(axis=1)
    average = cells @ values / n
    if mean is None:
        start = values + 0.1
        weight = cells @ start
        eta = cells @ (start * np.log(start) + values - start) / weight
        each = xlogy(values, values / start) - (values - start)
        old = 2 * (cells @ each).sum()
    else:
        weight = n * mean / (1 if theta is None else 1 + mean / theta)
        eta = np.log(mean) + (average - mean) / mean
        old = deviance_of(mean)
    for iteration in range(_MAX_ITERATIONS):
        mean = np.maximum(np.exp(eta), np.finfo(float).eps)
        deviance = deviance_of(mean)
        if abs(deviance - old) / (abs(deviance) + 0.1) < _EPSILON:
            break
        if iteration == _MAX_ITERATIONS - 1:
            break
        old = deviance
        weight = n * mean / (1 if theta is None else 1 + mean / theta)
        eta = np.log(mean) + (average - mean) / mean
    z = abs(eta[1] - eta[0]) / math.sqrt((1 / weight).sum())
    return mean, 2 * ndtr(-z)


def poisson(values, one, two):
    if not _can_be_fitted(values, one, two):
        return NOT_TESTED
    return _fit_groups(values, np.array([one, two]))[1]


def negbinom(values, one, two):
    if not _can_be_fitted(values, one, two):
        return NOT_TESTED
    cells = np.array([one, two])
    n = cells.sum()

    def theta_of(mean):
        """The iterations of MASS::theta.ml()."""
        mean = mean[:, None]
        theta = n / (cells * (values / mean - 1) ** 2).sum()
        change = 1.0
        for _ in range(_MAX_ITERATIONS - 1):
            if abs(change) <= np.finfo(float).eps ** 0.25:
                break
            theta = abs(theta)
            score = (cells * (psi(theta + values) - psi(theta) + math.log(theta) + 1
                              - np.log(theta + mean)
                              - (values + theta) / (mean + theta))).sum()
            information = (cells * (
                polygamma(1, theta) - polygamma(1, theta + values) - 1 / theta
                + 2 / (mean + theta) - (values + theta) / (mean + theta) ** 2)).sum()
            change = score / information
            theta += change
        return max(theta, 0.0)

    def likelihood_of(theta, mean):
        mean = mean[:, None]
        return (cells * (gammaln(theta + values) - gammaln(theta) - gammaln(values + 1)
                         + theta * math.log(theta) + xlogy(values, mean)
                         - (theta + values) * np.log(theta + mean))).sum()

    with np.errstate(all="ignore"):
        try:
            mean, _ = _fit_groups(values, cells)
            theta = theta_of(mean)
            likelihood = likelihood_of(theta, mean)
            scale = math.sqrt(2 * max(1, n - 2))
            old, change, p_value = likelihood + 2 * scale, 1.0, NOT_TESTED
            for _ in range(_MAX_ITERATIONS):
                if abs(old - likelihood) / scale + abs(change) <= _EPSILON:
                    break
                new_mean, p_value = _fit_groups(values, cells, theta, mean)
                new_theta = theta_of(mean)
                change, theta, mean = theta - new_theta, new_theta, new_mean
                old, likelihood = likelihood, likelihood_of(theta, mean)
        except ValueError:  # theta is zero: glm.nb() fails and Seurat skips the gene
            return NOT_TESTED
    return p_value if math.isfinite(p_value) else NOT_TESTED


TESTS = {"bimod": bimod, "t": t, "negbinom": negbinom, "poisson": poisson,
         "LR": logistic}
