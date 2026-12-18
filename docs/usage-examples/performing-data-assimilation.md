# Performing Data Assimilation

Assimilate experimental benchmark data using GLLSM:

```python
import calins as cl

# Define application case
appl_case = cl.Case('path/to/appl_case.sdf')

# Define benchmark cases
benchmarks = [
    cl.Case('path/to/benchmark1.sdf'),
    cl.Case('path/to/benchmark2.sdf'),
    cl.Case('path/to/benchmark3.sdf')
]

# Load covariance data (recommended: use NDCovariances object)
cov_data = cl.NDCovariances(input_path='path/to/covariance', format='auto')  # auto-detect format

# Perform assimilation
# Includes the GLLSM AND the other validation methods (parametric, nonparametric, whisper, trending) - Set gllsm=False or validation_methods=False to choose which one to compute
assimilation = cl.Assimilation(
    appl_case=appl_case,
    benchmarks_list=benchmarks,
    cov_data=cov_data,  # NDCovariances object
    reac_list=[2, 4, 16, 18, 101, 452, 1018],
    targetted_chi2=1.2,  # Optional: chi-squared filtering threshold
    Ck_threshold=0.8,    # Optional: C_k similarity threshold
    output_html_path='assimilation_results.html'
)

# Access results
print(f"Prior uncertainty: {assimilation.prior_uncertainty.value} pcm")
print(f"Posterior uncertainty: {assimilation.post_uncertainty.value} pcm")
print(f"Posterior bias: {assimilation.bias.value} pcm")
print(f"Chi-squared prior: {assimilation.prior_chi2}")
print(f"Chi-squared post: {assimilation.post_chi2}")

# Access validation methods results (each is a USLResult: a dictionary whose keys are also attributes)
# USL = 1 - CM - MOS, where MOS is the Margin of Subcriticality (default 0.05)
print(f"MOS (Margin of Subcriticality): {assimilation.MOS}")

# GLLSM USL
print(f"GLLSM USL: {assimilation.USL_gllsm.USL:.5f}")  # same as assimilation.USL_gllsm['USL']
print(f"  Calculational Margin: {assimilation.USL_gllsm['calculational_margin']*1e5:.0f} pcm")
print(f"  Coverage factor K: {assimilation.USL_gllsm['K']:.4f}")

# Parametric USL (assumes normal distribution of C/E)
print(f"Parametric USL: {assimilation.USL_parametric['USL']:.5f}")
print(f"  Bias beta: {assimilation.USL_parametric['beta']:.6f}")
print(f"  Normality test passed: {assimilation.USL_parametric['normality_passed']}")

# Nonparametric USL (distribution-free, based on worst-case C/E)
# Note: USL and calculational_margin can be None if CNP <= 0.4 (not enough benchmarks)
print(f"Nonparametric USL: {assimilation.USL_nonparametric['USL']}")
print(f"  CNP: {assimilation.USL_nonparametric['CNP']:.4f}")

# Whisper USL (extreme-value method using Ck-weighted benchmarks)
print(f"Whisper USL: {assimilation.USL_whisper['USL']:.5f}")
print(f"  Beta (extreme-value): {assimilation.USL_whisper['beta_ev']:.6f}")
print(f"  Max Ck: {assimilation.USL_whisper['ck_max']:.4f}")

# Trending USL (NUREG/CR-6698 single-sided lower tolerance band, linear regression on Ck)
print(f"Trending USL: {assimilation.USL_trending['USL']:.5f}")
print(f"  Slope (beta_1): {assimilation.USL_trending['beta_1']:.6f}")
print(f"  Trend significant (t-test): {assimilation.USL_trending['trend_significant']}")
print(f"  Pooled std S_p: {assimilation.USL_trending['S_p']:.6f}")

# Export only the interactive sensitivity report of the application case
assimilation.export_appl_case_sensi_to_html(
    output_html_path='application_case_sensitivities.html'
)
```

## Deferred computation

By default the whole computation is done by the constructor. With `auto_run=False`, the data are only loaded and checked, and the computation is started explicitly with `run()` (which returns the object):

```python
assimilation = cl.Assimilation(
    appl_case=appl_case,
    benchmarks_list=benchmarks,
    cov_data=cov_data,
    auto_run=False,
)
print(assimilation.has_run)  # False - results (bias, USL_*, ...) are None
assimilation.run()
print(assimilation.bias.value)
```

The USL computations are also available as pure functions in `calins.assimilation.usl` (`usl_gllsm`, `usl_parametric`, `usl_nonparametric`, `usl_whisper`, `usl_trending`), e.g. to apply a validation method to C/E values computed outside CALINS:

```python
from calins.assimilation.usl import usl_parametric

k_tilde = [0.9985, 1.0012, 0.9971, 1.0003]  # C/E of the benchmarks
sigma = [0.0012, 0.0010, 0.0015, 0.0011]    # combined uncertainties
result = usl_parametric(k_tilde, sigma, MOS=0.05)
print(result["USL"])
```

## Reusing the posterior covariances

The posterior covariances of the assimilation are available as a `PosteriorNDCovariances` object (a subclass of `NDCovariances`), with `assimilation.post_cov_data`. They can be used like any covariance data, e.g. to compute the posterior uncertainty, similarity or bias of another case, or exported:

```python
post_cov = assimilation.post_cov_data          # PosteriorNDCovariances
print(post_cov.iso_reac_list)                  # sorted (isotope, reaction) pairs of the assimilation

other_case = cl.Case('path/to/other_case.sdf')

# Posterior uncertainty of another case (filters are available as with NDCovariances)
post_unc = cl.calcul_uncertainty(other_case, post_cov, reac_list=['FISSION', 'NUBAR'])
print(f"Posterior uncertainty: {post_unc.value} pcm")

# Posterior similarity
ck_post = cl.calcul_Ck(appl_case, other_case, post_cov)

# Posterior bias of another case (an Assimilation object is also accepted)
bias = cl.calcul_bias(other_case, post_cov)
print(f"Posterior bias: {bias.value} pcm")

# Export (the Excel file can be read again with cl.NDCovariances(path, format='xlsx'))
post_cov.write_xlsx('posterior_covariances.xlsx')
```

The posterior covariances (and $\Delta\mu_{XS}$, `post_cov.delta_mu`) only exist for the isotope-reaction pairs taken into account in the assimilation (`assimilation.iso_reac_list`). Accessing `post_cov_data` raises a `MissingDataError` if the GLLSM was not computed (`gllsm=False`, or `auto_run=False` without `run()`).

## Accounting for experimental correlations

When benchmarks share common experimental biases (e.g. same fission chamber, same facility), their experimental uncertainties are correlated. Use `expe_correlations` to pass a symmetric correlation matrix:

```python
import numpy as np

# Correlation matrix (N x N), values in [0, 1], must be symmetric.
# IMPORTANT: rows/columns must follow the same order as benchmarks_list.
expe_corr = np.array([
    [1.0, 0.3, 0.1],   # bench1 vs bench1, bench2, bench3
    [0.3, 1.0, 0.2],   # bench2 vs ...
    [0.1, 0.2, 1.0]    # bench3 vs ...
])

assimilation = cl.Assimilation(
    appl_case=appl_case,
    benchmarks_list=benchmarks,
    cov_data=cov_data,
    expe_correlations=expe_corr,  # populates off-diagonal of C_bench
    output_html_path='assimilation_correlated.html'
)
```