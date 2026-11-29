"""Pure-Python exact probability distributions, linear algebra solvers & special functions."""

from __future__ import annotations

import math
from typing import List, Tuple


def norm_cdf(z: float) -> float:
    """Exact standard normal CDF Φ(z)."""
    return 0.5 * math.erfc(-z / math.sqrt(2.0))


def norm_sf(z: float) -> float:
    """Upper-tail standard normal survival function 1 - Φ(z)."""
    return 0.5 * math.erfc(z / math.sqrt(2.0))


def two_sided_z_pvalue(z: float) -> float:
    """Exact two-sided normal p-value 2 * (1 - Φ(|z|))."""
    return min(1.0, max(1e-300, math.erfc(abs(z) / math.sqrt(2.0))))


def norm_ppf(p: float) -> float:
    """Acklam's rational approximation for standard normal quantile Φ⁻¹(p) (accurate to < 1e-9)."""
    if p <= 0.0:
        return -8.0
    if p >= 1.0:
        return 8.0
    a = [
        -3.969683028665376e01, 2.209460984245205e02, -2.759285104469687e02,
        1.383577518672690e02, -3.066479806614716e01, 2.506628277459239e00,
    ]
    b = [
        -5.447609879822406e01, 1.615858368580409e02, -1.556989798598866e02,
        6.680131188771972e01, -1.328068155288572e01,
    ]
    c = [
        -7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e00,
        -2.549732539343734e00, 4.374664141464968e00, 2.938163982698783e00,
    ]
    d = [
        7.784695709041462e-03, 3.224671290700398e-01, 2.445134137142996e00,
        3.754408661907416e00,
    ]
    plow = 0.02425
    phigh = 1.0 - plow
    if p < plow:
        q = math.sqrt(-2.0 * math.log(p))
        return (((((c[0]*q + c[1])*q + c[2])*q + c[3])*q + c[4])*q + c[5]) / ((((d[0]*q + d[1])*q + d[2])*q + d[3])*q + 1.0)
    if p <= phigh:
        q = p - 0.5
        r = q * q
        return (((((a[0]*r + a[1])*r + a[2])*r + a[3])*r + a[4])*r + a[5]) * q / (((((b[0]*r + b[1])*r + b[2])*r + b[3])*r + b[4])*r + 1.0)
    q = math.sqrt(-2.0 * math.log(1.0 - p))
    return -(((((c[0]*q + c[1])*q + c[2])*q + c[3])*q + c[4])*q + c[5]) / ((((d[0]*q + d[1])*q + d[2])*q + d[3])*q + 1.0)


def chi2_sf_df1(x: float) -> float:
    """Exact upper-tail Chi-square p-value for df = 1: P(χ²_1 >= x) = erfc(sqrt(x/2))."""
    if x <= 0.0:
        return 1.0
    return max(1e-300, math.erfc(math.sqrt(x / 2.0)))


def regularized_gamma_q(a: float, x: float) -> float:
    """Exact upper regularized incomplete gamma Q(a, x) = Γ(a, x) / Γ(a) via series / continued fraction."""
    if x <= 0.0:
        return 1.0
    if a <= 0.0:
        return 0.0
    lg = math.lgamma(a)
    if x < a + 1.0:
        # Series representation for P(a, x)
        ap = a
        term = 1.0 / a
        total = term
        for _ in range(200):
            ap += 1.0
            term *= x / ap
            total += term
            if abs(term) < abs(total) * 1e-13:
                break
        p_val = total * math.exp(-x + a * math.log(x) - lg)
        return max(0.0, min(1.0, 1.0 - p_val))
    # Lentz continued fraction for Q(a, x)
    b = x + 1.0 - a
    c = 1.0 / 1e-30
    d = 1.0 / b
    h = d
    for i in range(1, 200):
        an = -i * (i - a)
        b += 2.0
        d = an * d + b
        if abs(d) < 1e-30:
            d = 1e-30
        c = b + an / c
        if abs(c) < 1e-30:
            c = 1e-30
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < 1e-13:
            break
    q_val = math.exp(-x + a * math.log(x) - lg) * h
    return max(0.0, min(1.0, q_val))


def chi2_sf(x: float, df: int) -> float:
    """Exact upper-tail Chi-square survival function P(χ²_df >= x)."""
    if df == 1:
        return chi2_sf_df1(x)
    if x <= 0.0:
        return 1.0
    return max(1e-300, regularized_gamma_q(df / 2.0, x / 2.0))


def beta_pdf(x: float, alpha: float, beta_p: float) -> float:
    """Exact Beta(alpha, beta) probability density at x ∈ (0, 1)."""
    if x <= 0.0 or x >= 1.0:
        return 0.0
    log_b = math.lgamma(alpha) + math.lgamma(beta_p) - math.lgamma(alpha + beta_p)
    return math.exp((alpha - 1.0) * math.log(x) + (beta_p - 1.0) * math.log(1.0 - x) - log_b)


def sigmoid(z: float) -> float:
    if z >= 0.0:
        ez = math.exp(-min(500.0, z))
        return 1.0 / (1.0 + ez)
    ez = math.exp(max(-500.0, z))
    return ez / (1.0 + ez)


def solve_linear_system(A: List[List[float]], b: List[float]) -> List[float]:
    """Solve dense p x p linear system A x = b via Gaussian elimination with partial pivoting."""
    n = len(b)
    M = [row[:] + [b[i]] for i, row in enumerate(A)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(M[r][col]))
        if abs(M[piv][col]) < 1e-12:
            M[col][col] += 1e-6
            piv = col
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
        diag = M[col][col]
        for j in range(col, n + 1):
            M[col][j] /= diag
        for r in range(n):
            if r == col:
                continue
            factor = M[r][col]
            if abs(factor) > 1e-15:
                for j in range(col, n + 1):
                    M[r][j] -= factor * M[col][j]
    return [M[i][n] for i in range(n)]


def invert_matrix(A: List[List[float]]) -> List[List[float]]:
    """Invert a small p x p matrix via Gauss-Jordan elimination with partial pivoting."""
    n = len(A)
    M = [A[i][:] + [1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(M[r][col]))
        if abs(M[piv][col]) < 1e-12:
            M[col][col] += 1e-6
            piv = col
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
        diag = M[col][col]
        for j in range(2 * n):
            M[col][j] /= diag
        for r in range(n):
            if r == col:
                continue
            factor = M[r][col]
            if abs(factor) > 1e-15:
                for j in range(2 * n):
                    M[r][j] -= factor * M[col][j]
    return [row[n:] for row in M]


def weighted_mean_var(vals: List[float], weights: List[float]) -> Tuple[float, float]:
    """Compute weighted mean and weighted variance."""
    sw = sum(weights)
    if sw <= 1e-12:
        return 0.0, 1.0
    mu = sum(v * w for v, w in zip(vals, weights)) / sw
    var = sum(w * (v - mu) ** 2 for v, w in zip(vals, weights)) / sw
    return mu, max(var, 1e-9)
