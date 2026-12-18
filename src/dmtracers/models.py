"""Regression models compared under leave-one-galaxy-out validation.

Every model is exposed as a *fit-predict* callable (see
:mod:`dmtracers.validation`). Hyper-parameters are never tuned on the test
galaxy: models with free hyper-parameters run a nested, galaxy-grouped search
on the training galaxies only (:func:`nested`).
"""

from __future__ import annotations

from collections.abc import Callable

import numpy as np
from sklearn.ensemble import HistGradientBoostingRegressor, RandomForestRegressor
from sklearn.gaussian_process import GaussianProcessRegressor
from sklearn.gaussian_process.kernels import RBF, ConstantKernel, DotProduct, WhiteKernel
from sklearn.impute import SimpleImputer
from sklearn.linear_model import HuberRegressor, LinearRegression, Ridge
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

from .validation import FitPredict, host_rms, logo_predict


# --------------------------------------------------------------------------- baselines
def constant() -> FitPredict:
    """No stellar information: predict the mean target of the training galaxies."""

    def fp(Xtr, ytr, gtr, Xte):
        return np.full(len(Xte), float(np.mean(ytr)))

    return fp


def zero() -> FitPredict:
    """Standard Halo Model assumption: a non-rotating local dark halo."""

    def fp(Xtr, ytr, gtr, Xte):
        return np.zeros(len(Xte))

    return fp


def identity(column: int = 0) -> FitPredict:
    """'Stars are the tracer' hypothesis: <v_phi>_DM = <v_phi>_stars (no calibration)."""

    def fp(Xtr, ytr, gtr, Xte):
        return np.asarray(Xte)[:, column].astype(float)

    return fp


# --------------------------------------------------------------------------- learners
def _pipe(est) -> Pipeline:
    return Pipeline([("impute", SimpleImputer(strategy="median")), ("scale", StandardScaler()), ("model", est)])


def sklearn_fp(make: Callable[[], object]) -> FitPredict:
    """Wrap an estimator factory (fit on all training rows with equal weight)."""

    def fp(Xtr, ytr, gtr, Xte):
        est = make()
        est.fit(Xtr, ytr)
        return est.predict(Xte)

    return fp


def ols() -> FitPredict:
    return sklearn_fp(lambda: _pipe(LinearRegression()))


def huber() -> FitPredict:
    return sklearn_fp(lambda: _pipe(HuberRegressor(epsilon=1.35, alpha=0.0, max_iter=1000)))


def ridge(alpha: float) -> FitPredict:
    return sklearn_fp(lambda: _pipe(Ridge(alpha=alpha)))


def gaussian_process(n_features: int, ard: bool = False, linear: bool = True) -> FitPredict:
    """GP regression; by default a linear (dot-product) kernel plus an RBF residual kernel.

    A purely stationary kernel (RBF) reverts to the training mean away from the data, which
    is fatal when the held-out galaxy is more extreme than every training galaxy; the linear
    term makes the GP a strict generalisation of Bayesian linear regression.
    """
    ls = np.ones(n_features) if ard else 1.0
    kernel = ConstantKernel(1.0, (1e-3, 1e3)) * RBF(length_scale=ls, length_scale_bounds=(1e-2, 1e3)) + WhiteKernel(
        0.1, (1e-4, 1e1)
    )
    if linear:
        kernel = ConstantKernel(1.0, (1e-3, 1e3)) * DotProduct(sigma_0=1.0, sigma_0_bounds=(1e-3, 1e2)) + kernel
    return sklearn_fp(
        lambda: _pipe(GaussianProcessRegressor(kernel=kernel, normalize_y=True, n_restarts_optimizer=2, random_state=0))
    )


def gradient_boosting(learning_rate: float, max_iter: int, max_depth: int = 2, min_samples_leaf: int = 8) -> FitPredict:
    return sklearn_fp(
        lambda: _pipe(
            HistGradientBoostingRegressor(
                learning_rate=learning_rate,
                max_iter=max_iter,
                max_depth=max_depth,
                min_samples_leaf=min_samples_leaf,
                l2_regularization=1.0,
                random_state=0,
            )
        )
    )


def random_forest(min_samples_leaf: int = 8, n_estimators: int = 200) -> FitPredict:
    return sklearn_fp(
        lambda: _pipe(
            RandomForestRegressor(
                n_estimators=n_estimators,
                min_samples_leaf=min_samples_leaf,
                max_features=0.5,
                random_state=0,
                n_jobs=-1,
            )
        )
    )


def nested(candidates: dict[str, FitPredict]) -> FitPredict:
    """Choose among candidates by inner LOGO on the training galaxies only."""
    names = list(candidates)

    def fp(Xtr, ytr, gtr, Xte):
        if len(np.unique(gtr)) < 4:
            return candidates[names[0]](Xtr, ytr, gtr, Xte)
        scores = {k: host_rms(ytr - logo_predict(candidates[k], Xtr, ytr, gtr), gtr) for k in names}
        best = min(scores, key=scores.get)
        return candidates[best](Xtr, ytr, gtr, Xte)

    return fp


def ridge_nested(alphas=(1e-4, 1e-3, 0.01, 0.1, 0.3, 1.0, 3.0, 10.0, 30.0, 100.0)) -> FitPredict:
    return nested({f"ridge_{a}": ridge(a) for a in alphas})


def gbm_nested() -> FitPredict:
    """Boosted trees; iterations and minimum leaf size chosen by inner LOGO (learning rate 0.1, depth 2)."""
    return nested(
        {f"gbm_{n}_leaf{leaf}": gradient_boosting(0.1, n, min_samples_leaf=leaf) for n in (50, 150) for leaf in (2, 8)}
    )


def rf_nested() -> FitPredict:
    """Random forest; minimum leaf size chosen by inner LOGO."""
    return nested({f"rf_leaf{leaf}": random_forest(leaf) for leaf in (1, 4, 8)})


def fit_linear(x: np.ndarray, y: np.ndarray) -> tuple[float, float]:
    """Ordinary least-squares slope and intercept (for reporting the relation)."""
    A = np.column_stack((np.ones(len(x)), x))
    (b0, b1), *_ = np.linalg.lstsq(A, y, rcond=None)
    return float(b1), float(b0)
