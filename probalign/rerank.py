"""Small learning utilities for hit reranking and calibration (no external ML dependency)."""
import numpy as np
from scipy.optimize import minimize


def fit_logistic(X, y, l2=1.0, weights=None):
    """L2-regularised logistic regression on standardised features. Returns a model dict."""
    X = np.asarray(X, dtype=np.float64)
    y = np.asarray(y, dtype=np.float64)
    mu = X.mean(0)
    sd = X.std(0)
    sd[sd == 0] = 1.0
    Z = np.hstack([(X - mu) / sd, np.ones((len(X), 1))])
    w8 = np.ones(len(y)) if weights is None else np.asarray(weights, dtype=np.float64)

    def nll(w):
        t = Z @ w
        loss = (w8 * (np.logaddexp(0, t) - y * t)).sum() + 0.5 * l2 * (w[:-1] ** 2).sum()
        g = Z.T @ (w8 * (1 / (1 + np.exp(-t)) - y))
        g[:-1] += l2 * w[:-1]
        return loss, g

    r = minimize(nll, np.zeros(Z.shape[1]), jac=True, method="L-BFGS-B")
    return {"w": r.x, "mu": mu, "sd": sd}


def predict_logistic(model, X):
    Z = (np.asarray(X, dtype=np.float64) - model["mu"]) / model["sd"]
    return 1 / (1 + np.exp(-(Z @ model["w"][:-1] + model["w"][-1])))


def fit_isotonic(x, y):
    """Pool-adjacent-violators: nondecreasing fit of y on x. Returns (knots x, fitted values)."""
    o = np.argsort(x, kind="stable")
    x = np.asarray(x, dtype=np.float64)[o]
    y = np.asarray(y, dtype=np.float64)[o]
    vals, wts, xs = [], [], []
    for xi, yi in zip(x, y):
        vals.append(yi)
        wts.append(1.0)
        xs.append(xi)
        while len(vals) > 1 and vals[-2] > vals[-1]:
            v = (vals[-2] * wts[-2] + vals[-1] * wts[-1]) / (wts[-2] + wts[-1])
            w = wts[-2] + wts[-1]
            vals[-2:] = [v]
            wts[-2:] = [w]
            xs[-2:] = [xs[-1]]  # block represented by its right edge
    return np.array(xs), np.array(vals)


def predict_isotonic(model, x):
    xs, vals = model
    i = np.searchsorted(xs, np.asarray(x, dtype=np.float64), side="left")
    return vals[np.minimum(i, len(vals) - 1)]
