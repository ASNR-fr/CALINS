# Developer Manual - Domain classes

The classes formerly gathered in *classes.py* are now defined in their own modules (they remain available at the top level, e.g. `cl.Case`):

| Class | Module |
| :-- | :-- |
| *Case* | `calins.case` |
| *NDCovariances* | `calins.covariances` |
| *PosteriorNDCovariances* | `calins.covariances` |
| *Uncertainty* | `calins.analysis.uncertainty` |
| *Bias* | `calins.analysis.bias` |
| *Assimilation* | `calins.assimilation.gllsm` (USL methods in `calins.assimilation.usl`) |

The HTML export methods of *Case*, *Uncertainty* and *Assimilation* are implemented in mixins of the `calins.reporting` package (`CaseReportMixin`, `UncertaintyReportMixin`, `AssimilationReportMixin`).

## Case
The *Case* object allows building an application case (or benchmark case) from a sensitivity file (*.sdf*) and storing the relevant data associated with the Case. Using an object makes this information easily accessible. The available attributes are as follows:
- *Case.sdf_path*: path to the case;
- *Case.casename*: name of the application case (initialized as the base name of the *.sdf* file path);
- *Case.group_nb*: number of energy groups in the used mesh;
- *Case.e_bins*: energy group boundaries of the used mesh;
- *Case.iso_reac_list*: list of isotope-reaction pairs for which data are available in the sensitivity file, in the form of isotope and reaction ID numbers;
- *Case.sensitivities*: DataFrame containing the sensitivities of the case, obtained using the function *format_sensi_to_dataframe(...)* (*calins.io.sdf*);
- *Case.resp_calc*: calculated/modeled response value;
- *Case.sigma_resp_calc*: uncertainty on the calculated/modeled response;
- *Case.resp_expe*: experimental response value (for benchmark cases);
- *Case.sigma_resp_expe*: uncertainty on the experimental response (for benchmark cases).

Finally, the *Case* object has a function to display and save, in *.html* format, a histogram of integral sensitivities along with the sensitivity profiles for each isotope and isotopic reaction.

## NDCovariances
The *NDCovariances* object provides a unified interface for loading and managing nuclear data covariance matrices from various file formats. This is the **recommended method** for handling covariance data in CALINS. 

The available attributes are:
- *NDCovariances.input_path*: path to the covariance file;
- *NDCovariances.format*: detected or specified format ('coverx', 'coverx_text', 'comac', 'gendf', 'xlsx', or 'auto');
- *NDCovariances.cov_dataf*: DataFrame containing the covariance data in standardized format (columns `ISO_H`, `REAC_H`, `ISO_V`, `REAC_V`, `COV`);
- *NDCovariances.e_bins*: energy group boundaries;
- *NDCovariances.group_nb*: number of energy groups;
- *NDCovariances.header*: original file header (if available);
- *NDCovariances.iso_reac_list*: list of (isotope, reaction) pairs present in the covariance data, automatically extracted and sorted by (isotope ID, reaction ID).

The object supports automatic format detection (using `format='auto'`) and provides `write_xlsx()` and `write_txt()` methods for exporting covariance data to Excel or COVERX text format, enabling full round-trip export/import cycles.

Reactions whose ID is not registered in `calins.reac_trad` are skipped by the SDF and COVERX text readers, with a warning listing them; they can be registered with `calins.register_reaction(reac_id, name)` before reading the files (see [Points of Attention](../points-of-attention.md#reaction-id-considerations)).

For detailed usage examples, see the [Loading Covariance Data](../usage-examples/loading-covariance-data.md) guide.

## PosteriorNDCovariances
The *PosteriorNDCovariances* object is a subclass of *NDCovariances* holding the **posterior** covariances computed by a GLLSM assimilation, $Cov^{post} = Cov - \Delta Cov_{assim}$. It is obtained with the *Assimilation.post_cov_data* property (built on first access and cached) and can be used anywhere an *NDCovariances* object is accepted: `calcul_uncertainty(...)`, `calcul_Ck(...)`, `make_sensi_vectors_and_cov_matrix(...)`, `write_xlsx()`, `write_txt()`, ... (including with the `reac_list`, `iso_list` and `iso_reac_list` filters).

In addition to the *NDCovariances* attributes (*format* is `'posterior'` and *input_path* is `None`), it stores:
- *PosteriorNDCovariances.cov_mat*: dense posterior covariance matrix (Numpy array), built on *assimilation_iso_reac_list*;
- *PosteriorNDCovariances.assimilation_iso_reac_list*: sorted (isotope, reaction) list used by the assimilation to build *cov_mat* and *delta_mu*;
- *PosteriorNDCovariances.delta_mu*: relative nuclear data variation vector $\Delta\mu_{XS}$ computed by the assimilation (on *assimilation_iso_reac_list*);
- *PosteriorNDCovariances.prior_cov_data*: prior *NDCovariances* object used for the assimilation.

The posterior covariances are only defined for the isotope-reaction pairs taken into account by the assimilation. The *cov_dataf* blocks are views of *cov_mat* (no copy), and blocks that are entirely zero are not stored. The object can also be built directly with `PosteriorNDCovariances(cov_mat, iso_reac_list, group_nb, delta_mu=None, e_bins=None, prior_cov_data=None)`.

## Uncertainty
The *Uncertainty* object allows calculating an (absolute) uncertainty using the Sandwich formula and storing several properties related to this calculation. This object takes as input a sensitivity vector and a covariance matrix, already built as Numpy arrays, as well as the number of energy groups and the isotope-reaction list describing the construction of the vector and matrix. The available attributes are:
- *Uncertainty.resp_calc*: calculated response value of the application case;
- *Uncertainty.value*: calculated absolute uncertainty, in pcm;
- *Uncertainty.group_nb*: number of energy groups in the used mesh;
- *Uncertainty.e_bins*: energy group boundaries of the used mesh;
- *Uncertainty.iso_reac_list*: full isotope-reaction list, in the order of construction of the vector and matrix (sorted by isotope ID, then reaction ID), given as isotope and reaction ID numbers;
- *Uncertainty.decomposition*: contribution to the relative uncertainty (%) squared, for each isotope-reaction pair, in the form of a DataFrame. This decomposition corresponds to the linear combination step in the final stage of the Sandwich formula squared calculation \((X \cdot S_{\text{cas}})\) as described below (taking covariances into account):

$$(\sigma_{\text{resp}}^{\text{ND}})^2 = S_{\text{cas}} \cdot Cov \cdot S_{\text{cas}}^t = X \cdot S_{\text{cas}}^t$$

with: $X = S_{\text{cas}} \cdot Cov$ (*DIM* : 1D -> I<sup>r</sup> x G)

Decomposition by iso-reac:

$$
d^1 = X^1 \cdot S_{\text{cas}}^1, \quad
d^2 = X^2 \cdot S_{\text{cas}}^2, \quad
d^3 = X^3 \cdot S_{\text{cas}}^3, \quad \ldots
$$

where:

$$
d^i = X^i \cdot S_{\text{cas}}^i
$$

\( S_{\text{cas}}^i \) is the sensitivity sub-vector for isotope-reaction pair *i*.

The *Uncertainty* object has a function to display and/or save several analysis elements in *.html* format (that can be activated with the parameter *output_html_path* in the function *calcul_uncertatiny()*):
- *Uncertainty.export_to_html()*:
  - the uncertainty;
  - the calculated response value and its calculation-scheme uncertainty;
  - the number of energy groups;
  - the sensitivity vector of the application case;
  - decomposition of uncertainty by isotope-reaction pair;
  - histograms of the covariance matrix integrals per isotope-reaction pair;
  - sub-matrices of covariances for user-selected isotope-reaction pairs.

Finally, the *Uncertainty* object is invoked in the *calcul_uncertainty(...)* function and twice as a property of the *Assimilation* object (for prior and posterior uncertainty).

## Bias
The *Bias* object is similar to the *Uncertainty* object. It allows computing the posterior bias \(\Delta resp^{post}\) using the bias formula (see chapter *THEORY*) and stores the same attributes as the *Uncertainty* object regarding the calculation. This object takes as input a sensitivity vector and the global nuclear data variation vector \(\Delta\mu_{XS}\) (after assimilation), already built as Numpy arrays, as well as the number of energy groups and isotope-reaction list describing the construction of the vectors. The available attributes are:
- *Bias.resp_calc*: calculated response value of the application case;
- *Bias.value*: calculated absolute bias, in pcm;
- *Bias.group_nb*: number of energy groups in the used mesh;
- *Bias.e_bins*: energy group boundaries of the used mesh;
- *Bias.iso_reac_list*: full isotope-reaction list, in the order of vector construction (sorted by isotope ID, then reaction ID), given as isotope and reaction ID numbers;
- *Bias.decomposition*: contribution to the relative bias (%) for each isotope-reaction pair (as a DataFrame), described below:

$$
\Delta \text{resp}^{\text{post}} = S_{\text{cas}} \cdot \Delta\mu_{XS}
$$

Decomposition by iso-reac:

$$
d^1 = S_{\text{cas}}^1 \cdot \Delta\mu_{XS}^1, \quad
d^2 = S_{\text{cas}}^2 \cdot \Delta\mu_{XS}^2, \quad
d^3 = S_{\text{cas}}^3 \cdot \Delta\mu_{XS}^3, \quad \ldots
$$

where:

$$
d^i = S_{\text{cas}}^i \cdot \Delta\mu_{XS}^i
$$

\( S_{\text{cas}}^i \) is the sensitivity sub-vector for isotope-reaction pair *i*.

Finally, the *Bias* object is invoked as a property of the *Assimilation* object (*Assimilation.bias*, for the application case) and by the *calcul_bias(appl_case, assimilation)* function, which computes the posterior bias of any case from an *Assimilation* object or a *PosteriorNDCovariances* object (both carry $\Delta\mu_{XS}$). The sensitivity vector of the case is built on the isotope-reaction list of the assimilation (pairs absent from the case are set to zero).

---

## Assimilation
The *Assimilation* object performs GLLSM based on a list of benchmark cases, an application case, and a covariance matrix. Benchmark cases and the application case can be either paths to *SDF* files or *Case* objects. The covariance data must be provided as an *NDCovariances* object or an *Assimilation* object. This class uses the modules *calins.core*, *calins.analysis*, *calins.plotting* and *calins.exceptions* to format the data, build vector/matrix objects, performs assimilation through GLLSM, and display useful data as plots.

The GLLSM assimilation and the validation methods can be enabled or disabled independently with the constructor flags:
- *gllsm=True* (by default) computes the GLLSM adjustment and the GLLSM-based USL. 
- *validation_methods=True* (by default) computes the parametric, nonparametric, Whisper, and trending USL methods;
- at least one of the two flags must remain *True*.

By default (*auto_run=True*), the whole computation is done by the constructor. With *auto_run=False*, the constructor only loads and checks the data (steps 1 to 4 below): the result attributes (*prior_uncertainty*, *bias*, *USL_gllsm*, ...) are `None` and *Assimilation.has_run* is `False` until *Assimilation.run()* is called. *run()* performs the remaining steps, writes the HTML report if *output_html_path* was given, and returns the object itself (a second call does nothing).

Initialization of an *Assimilation* object consists of several main steps:
1. Formatting sensitivity data (benchmarks and application case) into a DataFrame;
2. Constructing the benchmark sensitivity matrix, the application case sensitivity vector, and the covariance matrix, following the same isotope-reaction order (*Assimilation.iso_reac_list*, sorted by isotope ID, then reaction ID);
3. Constructing the benchmark response uncertainty matrix and the benchmark C/E vector, following the same benchmark case order;
4. *self.check_dimensions()* & *check_correspondences()*: verifying consistency of all vector/matrix dimensions and generating warnings for high sensitivities lacking variance-covariance data;
5. *self.calcul_prior_uncertainty()*: calculation and creation of an *Uncertainty* object;
6. *self.calcul_bench_Ck()*: calculation of application case to benchmark cases similarity indice Ck (for trending and Whisper validation methods, and Ck filtering of GLLSM);
7. If *gllsm=True*, *self.calcul_matrix_assimilation()*: calculation of $\Delta \mu_{XS}$, $\Delta Cov_{assim}$, application of a $\chi^2$ filter if a target value is provided, and application of a Ck filter if a target is provided;
8. If *gllsm=True*, calculation and creation of the bias and posterior *Uncertainty* objects, with *self.calcul_bias()* and *self.calcul_post_uncertainty()*;
9. If *gllsm=True*, *self.calcul_USL_gllsm()*: computation of the GLLSM-based Upper Safety Limit;
10. If *validation_methods=True*, computation of *self.calcul_USL_parametric()*, *self.calcul_USL_nonparametric()*, *self.calcul_USL_whisper()*, and *self.calcul_USL_trending()*.

The main GLLSM results are stored as:
- *Assimilation.iso_reac_list*: sorted isotope-reaction list used to build all vectors and matrices;
- *Assimilation.cov_mat*: prior covariance matrix (sparse), *Assimilation.cov_mat_delta*: $\Delta Cov_{assim}$ and *Assimilation.cov_mat_post*: posterior covariance matrix $Cov - \Delta Cov_{assim}$;
- *Assimilation.delta_mu*: relative nuclear data variation vector $\Delta\mu_{XS}$;
- *Assimilation.post_cov_data*: posterior covariances as a *PosteriorNDCovariances* object (see above), to reuse them for other cases or export them. Accessing it raises a *MissingDataError* if the GLLSM was not computed (*gllsm=False* or *auto_run=False* without *run()*).

The *Assimilation* object exposes two HTML exports:
- *Assimilation.export_appl_case_sensi_to_html()* exports an interactive sensitivity report for the application case only;
- an output file including all enabled assimilation parameters:
  - prior and posterior uncertainties, as well as bias;
  - initial and final $\chi^2$ values;
  - number of removed benchmark cases;
  - number of energy groups;
  - list of benchmark cases with paths, calculated and experimental response values, ND prior and posterior uncertainty and bias, individual $\chi^2$, similarity coefficients Ck with the application case, and a red background for excluded cases;
  - sensitivity vector of the application case;
  - decomposition by isotope-reaction pair for the two uncertainties and bias;
  - histograms of covariance matrix integrals per isotope-reaction pair, and of $\Delta Cov_{assim}$ for comparison;
  - sub-matrices of covariances and $\Delta Cov_{assim}$ for user-selected isotope-reaction pairs;
  - list of isotope-reaction pair included in benchmark cases, in covariances-data and in calculation for verification.

It also exposes two static plotting methods for the relative nuclear-data adjustment inferred by assimilation:
- *Assimilation.plot_delta_mu_profiles()* exports energy profiles for selected isotope-reaction pairs;
- *Assimilation.plot_delta_mu_integrals()* exports integral adjustments, defaulting to the 20 pairs with the largest absolute integrals.

### USL Validation Methods

The *Assimilation* object can automatically compute the GLLSM USL and four independent validation-method USLs upon initialization. Results are stored as `USLResult` attributes: a `dict` subclass whose keys are also readable as attributes (`assim.USL_gllsm["USL"]` or `assim.USL_gllsm.USL`), with an additional `method` attribute (`"gllsm"`, `"parametric"`, ...) that is not a key:

- **`calcul_USL_gllsm(coverage=0.95, confidence=0.95)`** — Uses the GLLSM bias and a coverage factor approach based on the noncentral t-distribution. Returns `self.USL_gllsm` with keys: `'USL'`, `'calculational_margin'`, `'bias'`, `'std'`, `'K'`, `'N'`, `'coverage'`, `'confidence'`. This method is disabled when `gllsm=False`.

- **`calcul_USL_parametric(coverage=0.95, confidence=0.95)`** — Assumes normally-distributed scaled multiplication factors $\tilde{k}_i = k_{\text{calc},i} / k_{\text{bench},i}$ (validated by a Shapiro-Wilk test). Uses inverse-variance weighting and a tolerance factor $\kappa$ from the noncentral $t$-distribution. Returns `self.USL_parametric` with keys: `'USL'`, `'calculational_margin'`, `'beta'`, `'sigma_beta'`, `'kappa'`, `'k_bar'`, `'Delta_m'`, `'s_k'`, `'sigma_bar_k'`, `'N'`, `'coverage'`, `'confidence'`, `'shapiro_stat'`, `'shapiro_pvalue'`, `'normality_passed'`.

- **`calcul_USL_nonparametric(coverage=0.95, n_sigma=1.645)`** — Distribution-free method based on the worst-case bias (min $\tilde{k}_i$). Uses a nonparametric confidence level $C_{NP} = 1 - p_{\text{coverage}}^N$ and a lookup-table margin $m_{NP}$. Returns `self.USL_nonparametric` with keys: `'USL'`, `'calculational_margin'`, `'beta'`, `'sigma_beta'`, `'min_k_tilde'`, `'Delta_m'`, `'sigma_beta'`, `'CNP'`, `'m_NP'`, `'N'`, `'coverage'`, `'n_sigma'`. `'USL'` and `'calculational_margin'` are `None` when $C_{NP} \leq 0.4$ (insufficient benchmarks).

- **`calcul_USL_whisper(confidence=0.99, w_min=25, w_penalty=100)`** — Uses the benchmark $C_k$ similarity coefficients to weight the benchmarks and compute an extreme-value distribution of the bias. Benchmarks below an acceptance threshold receive zero or reduced weight, and an insufficient total benchmark weight produces a noncoverage penalty. Returns `self.USL_whisper` with keys: `'USL'`, `'calculational_margin'`, `'beta_ev'`, `'sigma_beta'`, `'Delta_m'`, `'m'`, `'m_tilde'`, `'m0'`, `'N'`, `'confidence'`, `'ck_max'`, `'ck_acc'`, `'w_req'`, `'w_sum'`, `'noncoverage_penalty'`.

- **`calcul_USL_trending(coverage=0.95, confidence=0.95)`** — Performs a weighted linear regression of $\tilde{k}_i$ as a function of $C_k$, evaluates the bias at the maximum $C_k$, and applies the NUREG/CR-6698 single-sided lower tolerance band. A t-test determines whether the fitted trend is statistically significant. Returns `self.USL_trending` with keys: `'USL'`, `'calculational_margin'`, `'beta_0'`, `'beta_1'`, `'beta_x'`, `'sigma_beta_x'`, `'S_p'`, `'sigma_fit'`, `'sigma_bar'`, `'S_xx'`, `'x_bar'`, `'k_bar'`, `'x_eval'`, `'Delta_m'`, `'N'`, `'confidence'`, `'coverage'`, `'t_fit'`, `'t_critical'`, `'trend_significant'`. `'USL'` and `'calculational_margin'` are `None` when fewer than three non-removed benchmarks are available.

The four independent validation methods are disabled when `validation_methods=False`. All enabled methods use the common USL formula: $\text{USL} = 1 - \text{CM} - \text{MOS}$, where MOS (Margin of Subcriticality) defaults to 0.05.

The computations themselves are pure functions of `calins.assimilation.usl`, usable without an *Assimilation* object (they return plain dictionaries with the same keys): `usl_gllsm(bias, bias_std, N, ...)`, `usl_parametric(k_tilde, sigma, ...)`, `usl_nonparametric(k_tilde, sigma, ...)`, `usl_whisper(k_tilde, sigma, ck_values, ...)` and `usl_trending(k_tilde, sigma, ck_values, ...)`, as well as the building blocks `kappa_tolerance_factor`, `whisper_benchmark_weights`, `whisper_extreme_value_cdf` and `whisper_extreme_value_mean`. The `calcul_USL_*` methods only gather the scaled benchmark responses $\tilde{k}_i$, their uncertainties and the $C_k$ values from the object, call these functions and wrap the result in a `USLResult`.

For theoretical details, see the [Validation Methods](../theory/validation-methods.md) page.