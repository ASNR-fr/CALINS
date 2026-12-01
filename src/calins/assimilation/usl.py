"""Upper Subcritical Limit (USL) validation methods: GLLSM, parametric, nonparametric, Whisper, trending.

The computations are pure functions of the benchmark data (``usl_gllsm``, ``usl_parametric``,
``usl_nonparametric``, ``usl_whisper``, ``usl_trending``); :class:`USLMixin` only gathers the data
of the :class:`~calins.assimilation.Assimilation` object, stores the results as
:class:`~calins.datatypes.USLResult` and prints them.
"""

from math import sqrt

import numpy as np
from scipy.optimize import brentq
from scipy.special import erf
from scipy.stats import chi2 as chi2_dist
from scipy.stats import f as f_dist
from scipy.stats import nct, norm, shapiro
from scipy.stats import t as t_dist

from .._logging import log_exec, warn, write_and_print
from ..datatypes import USLResult

__all__ = [
    "USLMixin",
    "kappa_tolerance_factor",
    "usl_gllsm",
    "usl_parametric",
    "usl_nonparametric",
    "whisper_benchmark_weights",
    "whisper_extreme_value_cdf",
    "whisper_extreme_value_mean",
    "usl_whisper",
    "usl_trending",
]

# Maximum number of (x, benchmark) terms evaluated at once by whisper_extreme_value_cdf
_CDF_CHUNK = 1 << 20


# ============================================================
#  Pure functions
# ============================================================


def kappa_tolerance_factor(coverage, confidence, N):
    """Single-sided tolerance factor κ using noncentral t-distribution.
    Guarantees fraction coverage of the population is bounded at confidence level with N benchmarks.
    Used by both the GLLSM (coverage factor K) and the parametric USL methods.
    """
    nu = N - 1
    z_p = norm.ppf(coverage)
    delta = z_p * np.sqrt(N)
    t_q = nct.ppf(confidence, df=nu, nc=delta)
    kappa = t_q / np.sqrt(N)
    return kappa


def usl_gllsm(bias, bias_std, N, MOS, coverage=0.95, confidence=0.95):
    """GLLSM-based USL from the assimilated bias (``bias`` in Δk, ``None`` without application case).

    ``USL``, ``calculational_margin`` and ``K`` are ``None`` when there is no bias or N < 2.
    """
    if bias is None or N < 2:
        return {
            "bias": bias,
            "std": bias_std,
            "K": None,
            "calculational_margin": None,
            "USL": None,
            "N": N,
            "coverage": coverage,
            "confidence": confidence,
        }

    K = kappa_tolerance_factor(coverage=coverage, confidence=confidence, N=N)
    CM = -bias + (K * bias_std)
    return {
        "bias": bias,
        "std": bias_std,
        "K": K,
        "calculational_margin": CM,
        "USL": 1.0 - CM - MOS,
        "N": N,
        "coverage": coverage,
        "confidence": confidence,
    }


def usl_parametric(k_tilde, sigma, MOS, coverage=0.95, confidence=0.95):
    """Parametric USL from the scaled multiplication factors ``k_tilde`` and their uncertainties ``sigma``.

    The Shapiro-Wilk normality test is performed when N >= 3 and the ``k_tilde`` are not all identical.
    """
    k_tilde = np.asarray(k_tilde, dtype=float)
    sigma = np.asarray(sigma, dtype=float)
    N = len(k_tilde)

    if N < 2:
        # With a single benchmark, the variance formula (N/(N-1)) and the
        # noncentral t-distribution (df=N-1=0) are undefined.
        k_bar = float(k_tilde[0])
        beta = k_bar - 1.0
        return {
            "k_bar": k_bar,
            "beta": beta,
            "Delta_m": max(0.0, beta),
            "s_k": None,
            "sigma_bar_k": None,
            "sigma_beta": None,
            "kappa": None,
            "calculational_margin": None,
            "USL": None,
            "N": N,
            "coverage": coverage,
            "confidence": confidence,
            "shapiro_stat": None,
            "shapiro_pvalue": None,
            "normality_passed": None,
        }

    # Weights
    w = 1.0 / sigma**2
    W = np.sum(w)

    # Weighted mean k-bar
    k_bar = np.sum(w * k_tilde) / W

    # Bias
    beta = k_bar - 1.0

    # Nonconservative bias adjustment
    Delta_m = max(0.0, beta)

    # Weighted standard deviation s_k²
    s_k_sq = (1.0 / W) * (N / (N - 1)) * np.sum(w * (k_tilde - k_bar) ** 2)

    # Average variance sigma_bar_k²
    sigma_bar_k_sq = N / W

    # Pooled standard deviation sigma_beta
    sigma_beta = sqrt(s_k_sq + sigma_bar_k_sq)

    # Single-sided tolerance factor
    kappa = kappa_tolerance_factor(coverage, confidence, N)

    # Calculational margin
    CM = -beta + kappa * sigma_beta + Delta_m

    # Shapiro-Wilk normality test on scaled k values
    if N >= 3 and np.ptp(k_tilde) > 0:
        stat_sw, pvalue_sw = shapiro(k_tilde)
        normality_passed = bool(pvalue_sw > 0.05)
    else:
        stat_sw, pvalue_sw = None, None
        normality_passed = None

    return {
        "k_bar": k_bar,
        "beta": beta,
        "Delta_m": Delta_m,
        "s_k": sqrt(s_k_sq),
        "sigma_bar_k": sqrt(sigma_bar_k_sq),
        "sigma_beta": sigma_beta,
        "kappa": kappa,
        "calculational_margin": CM,
        "USL": 1.0 - CM - MOS,
        "N": N,
        "coverage": coverage,
        "confidence": confidence,
        "shapiro_stat": stat_sw,
        "shapiro_pvalue": pvalue_sw,
        "normality_passed": normality_passed,
    }


def usl_nonparametric(k_tilde, sigma, MOS, coverage=0.95, n_sigma=1.645):
    """Nonparametric rank-order USL.

    ``USL`` and ``calculational_margin`` are ``None`` when CNP <= 0.4 (additional data needed).
    """
    k_tilde = np.asarray(k_tilde, dtype=float)
    sigma = np.asarray(sigma, dtype=float)
    N = len(k_tilde)

    # Bias = min(k_tilde) - 1
    idx_min = np.argmin(k_tilde)
    beta = k_tilde[idx_min] - 1.0

    # Bias uncertainty = combined uncertainty of the worst-case benchmark
    # In Trumble et al. (1997), and in VADER (SCALE), there is no factor n_sigma to account for a confidence level on the bias uncertainty of the worstcase benchmark (already taken into account in computaiton on CNP).
    #sigma_beta = n_sigma * sigma[idx_min]
    sigma_beta = sigma[idx_min]

    # Nonconservative bias adjustment
    Delta_m = max(0.0, beta)

    # Nonparametric confidence level CNP
    CNP = 1.0 - coverage**N

    # Nonparametric margin
    if CNP > 0.9:
        m_NP = 0.00
    elif CNP > 0.8:
        m_NP = 0.01
    elif CNP > 0.7:
        m_NP = 0.02
    elif CNP > 0.6:
        m_NP = 0.03
    elif CNP > 0.5:
        m_NP = 0.04
    elif CNP > 0.4:
        m_NP = 0.05
    else:
        m_NP = None  # Additional data needed

    # Calculational margin = -beta + sigma_beta + Delta_m + m_NP
    CM = -beta + sigma_beta + Delta_m + m_NP if m_NP is not None else None

    return {
        "min_k_tilde": k_tilde[idx_min],
        "beta": beta,
        "Delta_m": Delta_m,
        "sigma_worst": sigma[idx_min],
        "sigma_beta": sigma_beta,
        "CNP": CNP,
        "m_NP": m_NP,
        "calculational_margin": CM,
        "USL": 1.0 - CM - MOS if CM is not None else None,
        "N": N,
        "coverage": coverage,
        "n_sigma": n_sigma,
    }


def whisper_benchmark_weights(ck_values, w_min=25, w_penalty=100):
    """Compute Whisper-style benchmark weights based on Ck similarity (Eqs. 34-35).

    Parameters
    ----------
    ck_values : array-like
        Ck of the benchmarks.
    w_min : float
        Minimum required sample weight (default 25).
    w_penalty : float
        Penalty for not having a perfectly similar benchmark (default 100).

    Returns
    -------
    weights : np.ndarray
        Weight for each benchmark (scaled so max = 1).
    ck_max : float
        Maximum Ck among the benchmarks.
    ck_acc : float
        Acceptance Ck threshold that was found.
    w_req : float
        Required sample weight.
    w_sum : float
        Actual sum of weights.
    """
    # Clip negative Ck to zero (as Whisper does)
    ck_values = np.maximum(np.asarray(ck_values, dtype=float), 0.0)

    ck_max = np.max(ck_values) if len(ck_values) > 0 else 0.0

    # Required weight (Eq. 35)
    w_req = w_min + w_penalty * (1.0 - ck_max)

    # Iterative search for ck_acc so that sum(w_i) = w_req (Eqs. 33-34)
    def weight_sum_for_ck_acc(ck_acc):
        if ck_max <= ck_acc:
            return 0.0
        wi = np.maximum(0.0, (ck_values - ck_acc) / (ck_max - ck_acc))
        return np.sum(wi)

    # Total possible weight (all benchmarks included, ck_acc = 0 or below)
    w_total = weight_sum_for_ck_acc(0.0)

    if w_total <= w_req:
        # Not enough weight even with all benchmarks -> use all, with noncoverage penalty later
        ck_acc = 0.0
        weights = (
            np.maximum(0.0, (ck_values - ck_acc) / (ck_max - ck_acc))
            if ck_max > 0
            else np.zeros_like(ck_values)
        )
    else:
        # Binary search for ck_acc that satisfies sum(w_i) = w_req
        ck_acc = brentq(
            lambda c: weight_sum_for_ck_acc(c) - w_req,
            0.0,
            ck_max - 1e-12,
            xtol=1e-9,
        )
        weights = np.maximum(0.0, (ck_values - ck_acc) / (ck_max - ck_acc))

    return weights, ck_max, ck_acc, w_req, np.sum(weights)


def whisper_extreme_value_cdf(x, weights, betas, sigmas):
    """Extreme-value CDF F(x) = prod_i F_i(x) (Eq. 19) with weighted normal CDFs (Eq. 23).

    F_i(x) = (1 - w_i) + (w_i / 2) * (1 + erf((x + b_i) / sqrt(2 * sigma_i²)))

    Parameters
    ----------
    x : float or 1D array-like
        Value(s) at which to evaluate the CDF (opposite-signed bias).
    weights, betas, sigmas : array-like
        Weight factor w_i (max = 1), bias beta_i = k_calc - k_bench and combined
        uncertainty sigma_i of each benchmark.

    Returns
    -------
    float or np.ndarray
        CDF value(s), with the shape of ``x``.
    """
    w = np.asarray(weights, dtype=float)
    b = np.asarray(betas, dtype=float)
    s = np.asarray(sigmas, dtype=float) * sqrt(2.0)
    xs = np.atleast_1d(np.asarray(x, dtype=float))

    F = np.empty(xs.shape)
    chunk = max(1, _CDF_CHUNK // max(len(w), 1))
    for start in range(0, xs.size, chunk):
        xc = xs[start : start + chunk, None]
        F[start : start + chunk] = np.prod(
            (1.0 - w) + (w / 2.0) * (1.0 + erf((xc + b) / s)), axis=1
        )
    return F if np.ndim(x) else float(F[0])


def whisper_extreme_value_mean(weights, betas, sigmas, eps_x=1e-6, eps_int=1e-9):
    """Bias of the Whisper method: mean of the extreme-value distribution (Eq. 25), trapezoid rule.

    Returns
    -------
    beta_ev : float
        Opposite-signed bias (mean of extreme-value PDF), returned as the bias (sign flipped).
    """

    def cdf(x):
        return whisper_extreme_value_cdf(x, weights, betas, sigmas)

    # Find integration bounds where CDF is below eps_x and above 1 - eps_x
    x_low = -0.2
    while cdf(x_low) > eps_x and x_low > -2.0:
        x_low -= 0.1
    x_high = 0.2
    while cdf(x_high) < 1.0 - eps_x and x_high < 2.0:
        x_high += 0.1

    # integral of x * f(x) dx = integral of x * dF(x), refined until convergence
    n_points = 1000
    converged = False
    integral_prev = None

    while not converged and n_points <= 1000000:
        xs = np.linspace(x_low, x_high, n_points)
        dF = np.diff(cdf(xs))
        x_mid = 0.5 * (xs[:-1] + xs[1:])
        integral = np.sum(x_mid * dF)

        if integral_prev is not None and abs(integral - integral_prev) < eps_int:
            converged = True
        integral_prev = integral
        n_points *= 2

    # beta = - integral (Eq. 25)
    return -integral


def _whisper_margin(weights, betas, sigmas, confidence):
    """Calculational margin m such that F(m) = confidence (F: extreme-value CDF)."""

    def F_minus_q(x):
        return whisper_extreme_value_cdf(x, weights, betas, sigmas) - confidence

    x_low = -0.5
    while F_minus_q(x_low) > 0 and x_low > -2.0:
        x_low -= 0.2
    x_high = 0.5
    while F_minus_q(x_high) < 0 and x_high < 2.0:
        x_high += 0.2

    return brentq(F_minus_q, x_low, x_high, xtol=1e-12)


_WHISPER_KEYS = [
    "beta_ev",
    "Delta_m",
    "sigma_beta",
    "m",
    "m_tilde",
    "m0",
    "calculational_margin",
    "USL",
    "ck_max",
    "ck_acc",
    "w_req",
    "w_sum",
    "noncoverage_penalty",
]


def usl_whisper(
    k_tilde, sigma, ck_values, MOS, confidence=0.99, w_min=25, w_penalty=100
):
    """Whisper extreme-value USL (Ck-weighted benchmarks).

    Every value but ``N`` and ``confidence`` is ``None`` when ``ck_values`` is ``None``
    (no application case).
    """
    if ck_values is None:
        values = {key: None for key in _WHISPER_KEYS}
        values.update({"N": len(k_tilde), "confidence": confidence})
        return values

    sigma = np.asarray(sigma, dtype=float)
    betas = np.asarray(k_tilde, dtype=float) - 1.0  # bias = k_calc/k_bench - 1

    # Compute Whisper weights based on Ck
    weights, ck_max, ck_acc, w_req, w_sum = whisper_benchmark_weights(
        ck_values, w_min=w_min, w_penalty=w_penalty
    )
    N = len(weights)

    # Unadjusted calculational margin
    m_tilde = _whisper_margin(weights, betas, sigma, confidence)

    # Handle noncoverage penalty if sample weight is insufficient
    if w_sum < w_req:
        # m0 : calculational margin with all benchmarks at unit weight
        m0 = _whisper_margin(np.ones(N), betas, sigma, confidence)

        # Interpolation
        m = m_tilde * (w_sum / w_req) + m0 * (1.0 - w_sum / w_req)
        noncoverage_penalty = m - m_tilde
    else:
        m = m_tilde
        m0 = m_tilde
        noncoverage_penalty = 0.0

    # Bias as mean of extreme-value distribution
    beta_ev = whisper_extreme_value_mean(weights, betas, sigma)

    # Nonconservative bias adjustment
    Delta_m = max(0.0, beta_ev)

    # Final calculational margin
    CM = m + Delta_m

    return {
        "beta_ev": beta_ev,
        "Delta_m": Delta_m,
        "sigma_beta": m + beta_ev,
        "m": m,
        "m_tilde": m_tilde,
        "m0": m0,
        "calculational_margin": CM,
        "USL": 1.0 - CM - MOS,
        "N": N,
        "confidence": confidence,
        "ck_max": ck_max,
        "ck_acc": ck_acc,
        "w_req": w_req,
        "w_sum": w_sum,
        "noncoverage_penalty": noncoverage_penalty,
    }


_TRENDING_KEYS = [
    "beta_0",
    "beta_1",
    "beta_x",
    "sigma_beta_x",
    "S_p",
    "sigma_fit",
    "sigma_bar",
    "S_xx",
    "x_bar",
    "x_bar_unw",
    "F_val",
    "population_term",
    "k_bar",
    "x_eval",
    "Delta_m",
    "calculational_margin",
    "USL",
]


def usl_trending(k_tilde, sigma, ck_values, MOS, confidence=0.95, coverage=0.95):
    """Trending USL: linear regression of k_tilde vs Ck with a single-sided lower tolerance band.

    Every value but ``N``, ``confidence`` and ``coverage`` is ``None`` when ``ck_values`` is
    ``None`` (no application case) or N < 3.
    """
    k_tilde = np.asarray(k_tilde, dtype=float)
    sigma = np.asarray(sigma, dtype=float)
    N = len(k_tilde)

    if N < 3 or ck_values is None:
        values = {key: None for key in _TRENDING_KEYS}
        values.update(
            {
                "N": N,
                "confidence": confidence,
                "coverage": coverage,
                "t_fit": None,
                "t_critical": None,
                "trend_significant": None,
            }
        )
        return values

    # Trending parameter: Ck values
    x_values = np.asarray(ck_values, dtype=float)

    # Inverse-variance weights (same weighting scheme as parametric method)
    w = 1.0 / sigma**2
    W = np.sum(w)

    # Weighted means
    k_bar = np.sum(w * k_tilde) / W
    x_bar = np.sum(w * x_values) / W

    # Weighted sum of squares S_xx and cross-product S_kx
    S_xx = np.sum(w * (x_values - x_bar) ** 2) / (W / N)
    S_kx = np.sum(w * (x_values - x_bar) * (k_tilde - k_bar)) / (W / N)

    # Linear fit coefficients: k_fit(x) = beta_0 + beta_1 * x
    beta_1 = S_kx / S_xx if S_xx > 0 else 0.0
    beta_0 = k_bar - beta_1 * x_bar

    # Residuals
    residuals = k_tilde - (beta_0 + beta_1 * x_values)

    # Variance of fit sigma_fit² (scatter around regression line)
    sigma_fit_sq = np.sum(w * residuals**2) / ((N - 2) * W / N)

    # Average total variance sigma_bar² (average individual benchmark uncertainty)
    sigma_bar_sq = N / W

    # Pooled standard deviation S_p = sqrt(sigma_fit² + sigma_bar²)
    S_p = sqrt(sigma_fit_sq + sigma_bar_sq)

    # ---- t-test for trend significance ----
    sigma_fit = sqrt(sigma_fit_sq) if sigma_fit_sq > 0 else 1e-12
    t_fit = abs(beta_1) / (sigma_fit / sqrt(S_xx)) if S_xx > 0 else 0.0
    alpha = 1.0 - confidence
    t_critical = t_dist.ppf(1.0 - alpha / 2.0, df=N - 2)
    trend_significant = bool(t_fit > t_critical)

    # ---- Evaluation point: maximum Ck (most similar benchmark) ----
    x_eval = np.max(x_values)

    # Bias at evaluation point: beta(x) = k_fit(x) - 1
    beta_x = beta_0 + beta_1 * x_eval - 1.0

    # Nonconservative bias adjustment (Eq. 7)
    Delta_m = max(0.0, beta_x)

    # Bias uncertainty: single-sided lower tolerance band
    # sigma_beta(x) = S_p * ( sqrt(2*F * [1/N + (x-x_bar_unw)²/S_xx]) + z_p * sqrt((N-2)/chi²) )
    # Note: h(x) uses the unweighted (arithmetic) mean of x per CR-6698/VADER convention
    F_val = f_dist.ppf(confidence, dfn=2, dfd=N - 2)
    z_p = norm.ppf(coverage)
    chi2_val = chi2_dist.ppf((1.0 - confidence) / 2, df=N - 2)
    chi2_val = max(chi2_val, 1e-12)  # avoid division by zero

    x_bar_unw = np.mean(x_values)
    prediction_term = (
        sqrt(2.0 * F_val * (1.0 / N + (x_eval - x_bar_unw) ** 2 / S_xx))
        if S_xx > 0
        else sqrt(2.0 * F_val / N)
    )
    population_term = z_p * sqrt((N - 2) / chi2_val)

    sigma_beta_x = S_p * (prediction_term + population_term)

    # Calculational margin (Eq. 15 adapted): CM = -beta(x) + sigma_beta(x) + Delta_m
    CM = -beta_x + sigma_beta_x + Delta_m

    return {
        "beta_0": beta_0,
        "beta_1": beta_1,
        "beta_x": beta_x,
        "sigma_beta_x": sigma_beta_x,
        "S_p": S_p,
        "sigma_fit": sqrt(sigma_fit_sq),
        "sigma_bar": sqrt(sigma_bar_sq),
        "S_xx": S_xx,
        "x_bar": x_bar,
        "x_bar_unw": x_bar_unw,
        "F_val": F_val,
        "population_term": population_term,
        "k_bar": k_bar,
        "x_eval": x_eval,
        "Delta_m": Delta_m,
        "calculational_margin": CM,
        "USL": 1.0 - CM - MOS,
        "N": N,
        "confidence": confidence,
        "coverage": coverage,
        "t_fit": t_fit,
        "t_critical": t_critical,
        "trend_significant": trend_significant,
    }


# ============================================================
#  Assimilation methods
# ============================================================


class USLMixin:
    """USL methods of :class:`~calins.assimilation.Assimilation`."""

    def _get_scaled_k_and_sigma(self):
        """Return scaled multiplication factors k_tilde_i and combined uncertainties sigma_i for non-removed benchmarks."""
        k_tilde_list = []
        sigma_list = []
        for b in range(len(self.bench_list)):
            if self.bench_list["REMOVED"][b]:
                continue
            bench = self.bench_cases[b]
            # k_tilde = k_calc / k_bench
            k_tilde_list.append(bench.resp_calc / bench.resp_expe)
            # sigma = sqrt(sigma_bench² + sigma_calc²)  (combined uncertainty)
            sigma_list.append(sqrt(bench.sigma_resp_expe**2 + bench.sigma_resp_calc**2))
        return np.array(k_tilde_list), np.array(sigma_list)

    def _get_bench_ck(self):
        """Ck of the non-removed benchmarks (``None`` without application case)."""
        if self.appl_case is None:
            return None
        return np.array(
            [
                self.bench_list["Ck"][b]
                for b in range(len(self.bench_list))
                if not self.bench_list["REMOVED"][b]
            ],
            dtype=float,
        )

    @log_exec()
    def calcul_USL_gllsm(self, coverage=0.95, confidence=0.95):
        """GLLSM-based method for USL.
        Uses the bias from GLLSM assimilation and a coverage factor approach.

        Parameters
        ----------
        coverage : float
            Proportion of the population to be bounded (default 0.95).
        confidence : float
            Confidence level that the bound holds (default 0.95).
        """
        N = int((~self.bench_list["REMOVED"].astype(bool)).sum())
        bias = None if self.bias is None else self.bias.value / 1e5

        self.USL_gllsm = USLResult(
            "gllsm",
            usl_gllsm(
                bias,
                self.bias_std,
                N,
                self.MOS,
                coverage=coverage,
                confidence=confidence,
            ),
        )

        if self.USL_gllsm["USL"] is None:
            reason = (
                "no application case"
                if self.bias is None
                else f"N = {N} < 2, coverage factor undefined"
            )
            write_and_print(f"{2*'    '}    -> GLLSM USL = Not calculable ({reason})")

        return self.USL_gllsm

    @log_exec()
    def calcul_USL_parametric(self, coverage=0.95, confidence=0.95):
        """Parametric method for USL.
        Requires normally distributed benchmark k (Shapiro-Wilk test is performed).

        Parameters
        ----------
        coverage : float
            Proportion of the population to be bounded (default 0.95).
        confidence : float
            Confidence level that the bound holds (default 0.95).
        """
        k_tilde, sigma = self._get_scaled_k_and_sigma()
        res = USLResult(
            "parametric",
            usl_parametric(
                k_tilde, sigma, self.MOS, coverage=coverage, confidence=confidence
            ),
        )
        self.USL_parametric = res

        if res["USL"] is None:
            write_and_print(
                f"{2*'    '}    -> Parametric USL = Not calculable (N = {res['N']} < 2, variance and tolerance factor undefined)"
            )
            return res

        if res["N"] >= 3 and res["shapiro_stat"] is None:
            warn(
                "Parametric USL - all the benchmark scaled k values are identical: the Shapiro-Wilk normality test is not applicable."
            )

        write_and_print(
            f"{2*'    '}    -> Parametric USL = {res['USL']:.5f}  (Calculational margin = {res['calculational_margin']:.5f}, beta = {res['beta']:.5f}, kappa = {res['kappa']:.2f}, N = {res['N']})"
        )

        return res

    # ============================================================
    #  Nonparametric Rank-Order Method
    # ============================================================

    @log_exec()
    def calcul_USL_nonparametric(self, coverage=0.95, n_sigma=1.645):
        """Nonparametric rank-order method for USL.

        Parameters
        ----------
        coverage : float
            Proportion of the population for CNP calculation (default 0.95).
        n_sigma : float
            Confidence multiplier for benchmark uncertainty (default 1.645, i.e. ~95% confidence).
        """
        k_tilde, sigma = self._get_scaled_k_and_sigma()
        res = USLResult(
            "nonparametric",
            usl_nonparametric(
                k_tilde, sigma, self.MOS, coverage=coverage, n_sigma=n_sigma
            ),
        )
        self.USL_nonparametric = res

        if res["USL"] is not None:
            write_and_print(
                f"{2*'    '}    -> Nonparametric USL = {res['USL']:.5f}  (Calculational margin = {res['calculational_margin']:.5f}, CNP = {res['CNP']:.4f}, m_NP = {res['m_NP']}, N = {res['N']})"
            )
        else:
            write_and_print(
                f"{2*'    '}    -> Nonparametric USL = Not calculable (CNP = {res['CNP']:.4f} < 0.4 - Additional data needed)"
            )

        return res

    # ============================================================
    #  Whisper Extreme-Value Methodology
    # ============================================================

    @log_exec()
    def calcul_USL_whisper(self, confidence=0.99, w_min=25, w_penalty=100):
        """Whisper extreme-value methodology for USL.

        Parameters
        ----------
        confidence : float
            Confidence level for the extreme-value CDF (default 0.99).
        w_min : float
            Minimum required sample weight (default 25).
        w_penalty : float
            Penalty factor for non-similar benchmarks (default 100).
        """
        k_tilde, sigma = self._get_scaled_k_and_sigma()
        res = USLResult(
            "whisper",
            usl_whisper(
                k_tilde,
                sigma,
                self._get_bench_ck(),
                self.MOS,
                confidence=confidence,
                w_min=w_min,
                w_penalty=w_penalty,
            ),
        )
        self.USL_whisper = res

        if res["USL"] is None:
            write_and_print(
                f"{2*'    '}Whisper USL = Not calculable (no application case, the Ck weights are undefined)"
            )
        else:
            write_and_print(
                f"{2*'    '}Whisper USL = {res['USL']:.5f}  (Calculational margin = {res['calculational_margin']:.5f}, β_ev = {res['beta_ev']:.5f}, ck_max = {res['ck_max']:.4f}, N = {res['N']})"
            )

        return res

    # ============================================================
    #  Trending Method (Single-Sided Lower Tolerance Band)
    #  Linear regression of k_norm vs Ck, with t-test for trend
    #  significance.
    # ============================================================

    @log_exec()
    def calcul_USL_trending(self, confidence=0.95, coverage=0.95):
        """Trending method for USL using single-sided lower tolerance band.
        Performs linear regression of k_norm vs Ck (similarity coefficient) and
        applies the confidence band approach. Includes t-test for trend significance.

        Parameters
        ----------
        confidence : float
            Confidence level for the tolerance band (default 0.95).
        coverage : float
            Proportion of population to be bounded (default 0.95).
        """
        k_tilde, sigma = self._get_scaled_k_and_sigma()
        res = USLResult(
            "trending",
            usl_trending(
                k_tilde,
                sigma,
                self._get_bench_ck(),
                self.MOS,
                confidence=confidence,
                coverage=coverage,
            ),
        )
        self.USL_trending = res

        if res["USL"] is None:
            reason = (
                "no application case, the trending parameter Ck is undefined"
                if self.appl_case is None
                else f"N = {res['N']} < 3, linear regression requires at least 3 points"
            )
            write_and_print(f"{2*'    '}Trending USL = Not calculable ({reason})")
        else:
            write_and_print(
                f"{2*'    '}    -> Trending USL = {res['USL']:.5f}  (Calculational margin = {res['calculational_margin']:.5f}, β(x={res['x_eval']:.3f}) = {res['beta_x']:.5f}, slope = {res['beta_1']:.5f}, trend {'significant' if res['trend_significant'] else 'not significant'}, N = {res['N']})"
            )

        return res
