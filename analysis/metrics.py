import numpy as np
from numba import njit
from scipy.optimize import root

REPLICATES = 999
SEED = 20260324


class Outcomes:
    def __init__(self, time, status, horizon):
        self.times, self.group = np.unique(time, return_inverse=True)
        self.status = np.asarray(status)
        self.horizon = horizon
        self.after = time > horizon
        self.case = (~self.after) & (status == 1)
        self.death = (~self.after) & (status == 2)
        self.size = len(time)
        self.at_horizon = np.searchsorted(self.times, horizon, side="right")

    def weights(self, frequency):
        k = len(self.times)
        totals = np.bincount(self.group, weights=frequency, minlength=k)
        cens = self.status == 0
        censored = np.bincount(self.group[cens], weights=frequency[cens], minlength=k)
        risk = np.cumsum(totals[::-1])[::-1]
        denominator = np.maximum(1, risk - totals + censored)
        survival = np.r_[1.0, np.cumprod(1 - censored / denominator)]
        left = np.maximum(survival[self.group], 1e-15)
        at = max(survival[self.at_horizon], 1e-15)
        return frequency * self.case / left, frequency * (self.death / left + self.after / at)

    def incidence(self, frequency=None, cause=1):
        if frequency is None:
            frequency = np.ones(self.size)
        t = self.group
        n = len(self.times)
        status = self.status
        total = np.bincount(t, weights=frequency, minlength=n)
        first = np.bincount(t[status == cause], weights=frequency[status == cause], minlength=n)
        events = np.bincount(t[status != 0], weights=frequency[status != 0], minlength=n)
        risk = np.maximum(np.cumsum(total[::-1])[::-1], 1)
        before = np.r_[1.0, np.cumprod(1 - events / risk)[:-1]]
        return np.sum((before * first / risk)[: self.at_horizon])


@njit
def concordance(order, risks, cases, controls):
    previous = 0.0
    score = 0.0
    i = 0
    while i < len(order):
        v = risks[order[i]]
        positives = 0.0
        negatives = 0.0
        while i < len(order) and risks[order[i]] == v:
            j = order[i]
            positives += cases[j]
            negatives += controls[j]
            i += 1
        score += positives * (previous + negatives / 2)
        previous += negatives
    denominator = cases.sum() * previous
    return score / denominator if denominator else np.nan


def calibration_terms(risk, cases, controls):
    x = np.log(-np.log1p(-np.clip(risk, 1e-12, 1 - 1e-12)))
    center = x.mean()
    x = x - center

    def derivatives(theta):
        z = np.exp(np.clip(theta[0] + theta[1] * x, -36, 5))
        rat = z / np.expm1(z)
        return rat, -z, rat * (1 - z / (-np.expm1(-z))), -z

    def score(theta):
        a, b, _, _ = derivatives(theta)
        residual = cases * a + controls * b
        return np.array([residual.sum(), np.dot(x, residual)])

    def jac(theta):
        _, _, a, b = derivatives(theta)
        v = cases * a + controls * b
        return np.array([[v.sum(), np.dot(x, v)], [np.dot(x, v), np.dot(x * x, v)]])

    start = np.log(max(cases.sum(), 1) / max(controls.sum(), 1))
    ans = root(score, [start, 1], jac=jac)
    if not ans.success and np.max(np.abs(score(ans.x))) > 1e-6:
        raise ValueError("Unresolved calibration slope")
    a, b, _, _ = derivatives(ans.x)
    direction = -np.linalg.inv(jac(ans.x))[1]
    factor = direction[0] + direction[1] * x
    return ans.x[1], a * factor, b * factor


def group_indices(group):
    return [np.flatnonzero(group == v) for v in np.unique(group)]


def interval(series):
    valid = np.asarray(series)[np.isfinite(series)]
    if len(valid) < 2:
        return np.nan, np.nan, np.nan, 0
    return *np.quantile(valid, [0.025, 0.975]), np.std(valid, ddof=1), len(valid)
