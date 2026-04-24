"""
Cross-validation, scoring, and joblib parallelism utilities for ElasticNet fitting.

Follows conventions from alphagenome_eval/utils/modeling.py, adapted to select
regularization alpha by mean per-fold Pearson r (not MSE) across 5 folds.
"""

import logging
import warnings
from typing import Dict, List, Optional, Tuple

import numpy as np
from scipy.stats import pearsonr
from sklearn.exceptions import ConvergenceWarning
from sklearn.linear_model import ElasticNet
from sklearn.metrics import r2_score
from sklearn.model_selection import KFold, cross_val_predict
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

warnings.filterwarnings("ignore", category=ConvergenceWarning)

logger = logging.getLogger(__name__)


def select_alpha_by_cv_pearsonr(
    X_train: np.ndarray,
    y_train: np.ndarray,
    alphas: np.ndarray,
    l1_ratio: float = 0.5,
    n_folds: int = 5,
    max_iter: int = 2000,
    random_state: int = 42,
) -> Tuple[float, float, float, np.ndarray]:
    """
    Select ElasticNet alpha by mean per-fold Pearson r in 5-fold CV.

    Parameters
    ----------
    X_train : (n_train, n_variants)
    y_train : (n_train,)
    alphas  : log-spaced grid of candidate alpha values
    l1_ratio, n_folds, max_iter, random_state : model hyperparameters

    Returns
    -------
    best_alpha  : float  – selected alpha
    cv_pearsonr : float  – mean Pearson r at best alpha (across all 5 folds)
    hsq       : float  – CV R² at best alpha (from cross_val_predict)
    fold_pearsonr : np.ndarray (n_alphas, n_folds) – per-fold Pearson r
    """
    kf = KFold(n_splits=n_folds, shuffle=True, random_state=random_state)
    fold_pearsonr = np.zeros((len(alphas), n_folds), dtype=float)

    for fold_i, (tr_idx, val_idx) in enumerate(kf.split(X_train)):
        X_tr, y_tr = X_train[tr_idx], y_train[tr_idx]
        X_val, y_val = X_train[val_idx], y_train[val_idx]

        for a_i, alpha in enumerate(alphas):
            model = Pipeline([
                ("scaler", StandardScaler()),
                ("en", ElasticNet(
                    alpha=alpha,
                    l1_ratio=l1_ratio,
                    max_iter=max_iter,
                    random_state=random_state,
                )),
            ])
            model.fit(X_tr, y_tr)
            pred = model.predict(X_val)
            if np.std(pred) < 1e-10:
                r = 0.0
            else:
                r, _ = pearsonr(y_val, pred)
                if not np.isfinite(r):
                    r = 0.0
            fold_pearsonr[a_i, fold_i] = r

    mean_cv_r = fold_pearsonr.mean(axis=1)
    best_idx = int(np.argmax(mean_cv_r))
    best_alpha = float(alphas[best_idx])
    cv_pearsonr_val = float(mean_cv_r[best_idx])

    # CV R² using cross_val_predict at best alpha
    final_model = Pipeline([
        ("scaler", StandardScaler()),
        ("en", ElasticNet(
            alpha=best_alpha,
            l1_ratio=l1_ratio,
            max_iter=max_iter,
            random_state=random_state,
        )),
    ])
    cv_preds = cross_val_predict(
        final_model, X_train, y_train,
        cv=KFold(n_splits=n_folds, shuffle=True, random_state=random_state),
    )
    hsq_val = float(r2_score(y_train, cv_preds))

    return best_alpha, cv_pearsonr_val, hsq_val, fold_pearsonr


def evaluate_predictions(
    y_true: np.ndarray,
    y_pred: np.ndarray,
) -> Dict[str, float]:
    """Compute Pearson r and R² for a set of predictions."""
    if len(y_true) < 2 or np.std(y_pred) < 1e-10:
        return {"pearsonr": 0.0, "r2": 0.0}
    r, _ = pearsonr(y_true, y_pred)
    r2 = r2_score(y_true, y_pred)
    return {
        "pearsonr": float(r) if np.isfinite(r) else 0.0,
        "r2": float(r2) if np.isfinite(r2) else 0.0,
    }


def assign_heritability_bucket(hsq: float) -> str:
    """
    Assign a heritability bucket label based on CV R².

    near_zero : hsq < 0.1
    low       : 0.1 <= hsq < 0.2
    medium    : 0.2 <= hsq < 0.3
    high      : hsq >= 0.4
    unassigned: 0.3 <= hsq < 0.4
    """
    if hsq < 0.1:
        return "near_zero"
    if hsq < 0.2:
        return "low"
    if hsq < 0.3:
        return "medium"
    if hsq < 0.4:
        return "unassigned"
    return "high"
