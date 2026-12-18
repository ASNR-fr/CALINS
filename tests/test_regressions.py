"""Regression tests for the bugs fixed during the phase 1 clean-up (one test per bug)."""

from math import sqrt

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pytest  # noqa: E402

import calins as cl  # noqa: E402
from tests.conftest import input_path, make_bench_variants  # noqa: E402

# --------------------------------------------------------------------------- package


@pytest.mark.filterwarnings("ignore::DeprecationWarning")
def test_deprecated_modules_are_aliases():
    import calins.src.logs

    assert cl.logs is calins.src.logs
    assert cl.methods.calcul_E is cl.calcul_E
    assert cl.classes.Case is cl.Case


@pytest.mark.parametrize("name", ["methods", "classes", "plots", "logs", "errors"])
def test_deprecated_modules_warn(monkeypatch, name):
    import importlib
    import sys

    monkeypatch.delitem(sys.modules, f"calins.src.{name}", raising=False)
    with pytest.warns(DeprecationWarning, match="deprecated"):
        importlib.import_module(f"calins.src.{name}")


def test_deprecated_globals_follow_config(monkeypatch):
    monkeypatch.setattr(cl.config, "verbose", False)
    monkeypatch.setattr(cl.config, "offline_export", False)
    cl.logs.VERBOSE = True
    cl.classes.OFFLINE_EXPORT = True
    assert cl.config.verbose is True
    assert cl.config.offline_export is True
    assert cl.logs.VERBOSE is True


@pytest.mark.parametrize("name", ["np", "pd", "os", "re", "plt", "json", "struct"])
def test_no_namespace_leak(name):
    assert not hasattr(cl, name)


@pytest.mark.parametrize("session_started", [False, True])
def test_error_raised_with_no_log_dir(monkeypatch, tmp_path, session_started):
    import calins._logging as calins_logging

    # config.log_dir = None falls back to ~/.CALINS: redirect the home directory
    monkeypatch.setenv("HOME", str(tmp_path))
    monkeypatch.setenv("USERPROFILE", str(tmp_path))
    monkeypatch.setattr(cl.config, "log_dir", None)
    monkeypatch.setattr(calins_logging, "_session_started", session_started)
    with pytest.raises(cl.UserInputError):
        raise cl.UserInputError("raised without any log directory")
    assert (tmp_path / ".CALINS").is_dir()


def test_all_errors_derive_from_calins_error():
    for err in (
        cl.UserInputError,
        cl.EmptyParsingError,
        cl.SensInputError,
        cl.DimError,
    ):
        assert issubclass(err, cl.CalinsError)


# --------------------------------------------------------------------------- methods


def test_compare_sensitivities_default_format(case_1, case_2, capsys):
    result = cl.compare_sensitivities(case_1, case_2)
    assert result is None or not result.empty
    assert capsys.readouterr().out != ""


@pytest.mark.parametrize("results_format", ["dataframe", "string"])
def test_compare_sensitivities_other_formats(case_1, case_2, results_format):
    cl.compare_sensitivities(case_1, case_2, results_format=results_format)


def test_is_values_in_agreement_swaps_sigmas():
    # val2 > val1: sigmas must be swapped along with the values
    assert cl.is_values_in_agreement(1.0, 2.0, 0.0, 0.3, 4)
    assert cl.is_values_in_agreement(2.0, 1.0, 0.3, 0.0, 4)
    assert not cl.is_values_in_agreement(1.0, 2.0, 0.3, 0.0, 1)
    assert not cl.is_values_in_agreement(2.0, 1.0, 0.0, 0.3, 1)


def test_compare_row_uses_sigma_nb_target():
    row1 = {"SENSI_INTEGRAL": 1.0, "STD_INTEGRAL": 0.1}
    row2 = {"SENSI_INTEGRAL": 1.5, "STD_INTEGRAL": 0.1}
    assert not cl.compare_row(row1, row2, sigma_nb_target=1)
    assert cl.compare_row(row1, row2, sigma_nb_target=4)


def test_calcul_E_with_reaction_names_does_not_mutate_inputs(case_1, case_2):
    reac_names = ["ELASTIC", "INELASTIC"]
    exclude = ["INELASTIC"]
    E_names = cl.calcul_E(case_1, case_2, reac_list=reac_names)
    E_ids = cl.calcul_E(case_1, case_2, reac_list=[2, 4])
    assert E_names == pytest.approx(E_ids)
    assert reac_names == ["ELASTIC", "INELASTIC"]

    E_excl_names = cl.calcul_E(case_1, case_2, exclude_reac=exclude)
    E_excl_ids = cl.calcul_E(case_1, case_2, exclude_reac=[np.int64(4)])
    assert E_excl_names == pytest.approx(E_excl_ids)
    assert exclude == ["INELASTIC"]


def test_calcul_Ck_with_assimilation(case_1, case_2, assim_3_bench):
    Ck = cl.calcul_Ck(case_1, case_2, cov_data=assim_3_bench)
    assert np.isfinite(Ck)


def test_condense_sdf_requires_output_path():
    with pytest.raises(cl.UserInputError):
        cl.condense_sdf(input_path("sensi_proper_1.sdf"), [2e7, 1e-5], None)


def test_condense_sdf_combines_stds_quadratically(tmp_path):
    output = tmp_path / "condensed.sdf"
    cl.condense_sdf(input_path("sensi_proper_2.sdf"), [2e7, 1e-5], str(output))
    df = cl.format_sensi_to_dataframe(str(output), std=True)
    # Two groups of 5e-6 each -> sqrt(2) * 5e-6 (not 1e-5)
    for stds in df["SENSI_STD"]:
        assert stds == pytest.approx([sqrt(2) * 5e-6], rel=1e-5)
    for sensi in df["SENSI"]:
        assert len(sensi) == 1


def test_mcnp_special_reaction_does_not_stop_parsing(tmp_path):
    with open(input_path("sensi_proper_2.sdf")) as f:
        lines = f.readlines()
    # First profile becomes an MCNP special reaction (-2 -> 101)
    lines[6] = "h1.80c       capture           10000     -2\n"
    path = tmp_path / "mcnp.sdf"
    path.write_text("".join(lines))

    df = cl.format_sensi_to_dataframe(str(path), mcnp=True)
    pairs = set(zip(df["ISO"], df["REAC"]))
    assert (10000, 101) in pairs
    assert (20000, 2) in pairs


# --------------------------------------------------------------------------- plots


def test_plot_specific_covariance_matrix_does_not_mutate_e_bins():
    from calins.plotting.figures import plot_specific_covariance_matrix

    e_bins = [2e7, 3.0]
    plot_specific_covariance_matrix(np.eye(2) * 1e-4, e_bins)
    plt.close("all")
    assert e_bins == [2e7, 3.0]


# --------------------------------------------------------------------------- classes


def test_offline_control_toggle(monkeypatch):
    from calins.reporting import html

    monkeypatch.setattr(cl.config, "offline_export", True)
    html.offline_control()
    intro, plotlyjs_include = html.offline_control()
    assert plotlyjs_include is False
    assert "".join(intro).count("<script type='text/javascript'>") == 1

    monkeypatch.setattr(cl.config, "offline_export", False)
    intro, plotlyjs_include = html.offline_control()
    assert plotlyjs_include == "cdn"
    assert intro == html.HTML_intro


def test_inv_spd_raises_on_non_spd_matrix():
    from calins.core.linalg import inv_spd

    with pytest.raises(cl.CalinsError):
        inv_spd(np.array([[1.0, 2.0], [2.0, 1.0]]))


def test_inv_spd_inverse():
    from calins.core.linalg import inv_spd

    mat = np.array([[4.0, 1.0], [1.0, 3.0]])
    assert inv_spd(mat) @ mat == pytest.approx(np.eye(2))


def test_write_txt_formats_every_energy_bin(cov_txt, tmp_path):
    output = tmp_path / "cov_out.txt"
    cov_txt.write_txt(str(output))
    content = output.read_text()
    for e_bin in cov_txt.e_bins:
        assert f"{e_bin:.7E}" in content

    reread = cl.NDCovariances(str(output), format="coverx_text")
    assert reread.e_bins == pytest.approx(cov_txt.e_bins)
    assert len(reread.cov_dataf) == len(cov_txt.cov_dataf)


@pytest.fixture(scope="module")
def bench_variants(tmp_path_factory):
    directory = tmp_path_factory.mktemp("bench_variants")
    return make_bench_variants(directory, [1.001, 1.004, 1.006, 1.030])


@pytest.mark.parametrize("gllsm", [True, False])
def test_assimilation_without_application_case(
    cov_txt, bench_variants, tmp_path, gllsm
):
    html = tmp_path / "no_appl.html"
    assim = cl.Assimilation(
        benchmarks_list=bench_variants,
        appl_case=None,
        cov_data=cov_txt,
        output_html_path=str(html),
        gllsm=gllsm,
    )
    if gllsm:
        assert assim.bias is None
        assert assim.USL_gllsm["USL"] is None
        assert np.isfinite(assim.post_chi2)
    # Parametric and nonparametric methods only need the benchmarks C/E
    assert assim.USL_parametric["USL"] is not None
    assert "USL" in assim.USL_nonparametric
    # Whisper and trending need the application/benchmarks Ck
    assert assim.USL_whisper["USL"] is None
    assert assim.USL_trending["USL"] is None
    content = html.read_text(encoding="utf-8")
    assert "1. Parametric Method" in content
    assert "3. Whisper Extreme-Value" not in content
    assert "4. Linear Trending" not in content


def test_Ck_threshold_without_application_case_raises(cov_txt):
    with pytest.raises(cl.UserInputError):
        cl.Assimilation(
            benchmarks_list=[
                input_path("sensi_proper_2.sdf"),
                input_path("sensi_proper_3.sdf"),
            ],
            appl_case=None,
            cov_data=cov_txt,
            Ck_threshold=0.5,
        )


def test_shapiro_is_none_on_constant_data(assim_3_bench):
    # The three test benchmarks share the same keff: Shapiro-Wilk is undefined
    assert assim_3_bench.USL_parametric["shapiro_pvalue"] is None
    assert assim_3_bench.USL_parametric["shapiro_stat"] is None


def test_kappa_factor_is_shared_between_gllsm_and_parametric(assim_3_bench):
    assert assim_3_bench.USL_gllsm["K"] == pytest.approx(
        assim_3_bench.USL_parametric["kappa"]
    )


def test_trending_band_is_consistent_with_sigma_beta_x(cov_txt, bench_variants):
    assim = cl.Assimilation(
        benchmarks_list=bench_variants,
        appl_case=input_path("sensi_proper_1.sdf"),
        cov_data=cov_txt,
    )
    tr = assim.USL_trending
    assert tr["USL"] is not None
    if tr["S_xx"] > 0:
        h = 1.0 / tr["N"] + (tr["x_eval"] - tr["x_bar_unw"]) ** 2 / tr["S_xx"]
    else:
        h = 1.0 / tr["N"]
    w_eval = tr["S_p"] * (sqrt(2.0 * tr["F_val"] * h) + tr["population_term"])
    assert w_eval == pytest.approx(tr["sigma_beta_x"])


def test_filter_chi2_diagonal_uses_relative_units(cov_txt, bench_variants):
    kwargs = dict(
        benchmarks_list=bench_variants,
        appl_case=input_path("sensi_proper_1.sdf"),
        cov_data=cov_txt,
    )
    ref = cl.Assimilation(**kwargs)
    S = ref.bench_sensi_mat
    C = np.asarray(ref.expe_mat) + np.asarray(S @ ref.cov_mat @ S.T)
    expected = np.asarray(ref.delta_CE_vec) ** 2 * np.diag(np.linalg.inv(C))

    filtered = cl.Assimilation(
        **kwargs,
        targetted_chi2=ref.prior_chi2 * 0.5,
        filtering_chi2_method="diagonal",
    )
    assert filtered.bench_list["INDIVIDUAL CHI2"].tolist() == pytest.approx(
        expected.tolist()
    )
    # The outlier (keff = 1.030) is the one removed
    assert filtered.bench_list["REMOVED"].tolist() == [False, False, False, True]
    assert filtered.prior_chi2 < filtered.targetted_chi2


def test_post_chi2_finite_and_below_prior(cov_txt, bench_variants):
    assim = cl.Assimilation(
        benchmarks_list=bench_variants,
        appl_case=input_path("sensi_proper_1.sdf"),
        cov_data=cov_txt,
    )
    assert np.isfinite(assim.post_chi2)
    assert assim.post_chi2 <= assim.prior_chi2


# --------------------------------------------------------------------------- iso-reac order


def _sensi_vector(case, iso_reac_list):
    """Reference sensitivity vector built pair by pair from the case DataFrame."""
    vec = []
    for iso, reac in iso_reac_list:
        rows = case.sensitivities[
            (case.sensitivities["ISO"] == iso) & (case.sensitivities["REAC"] == reac)
        ]
        vec += list(rows["SENSI"].iloc[0]) if len(rows) else [0.0] * case.group_nb
    return np.array(vec)


def test_common_iso_reac_list_is_sorted(case_1, case_2):
    given = [(20000, 2), (10000, 4), (10000, 2)]
    common = cl.get_common_iso_reac_list([case_2, case_1], iso_reac_list=given)
    assert common == sorted(given)
    assert cl.get_common_iso_reac_list([case_2, case_1]) == sorted(
        set(case_1.iso_reac_list) | set(case_2.iso_reac_list)
    )


def test_vectors_and_cov_matrix_follow_the_sorted_list(case_1, case_2, cov_txt):
    vecs, cov_mat, iso_reac_list = cl.make_sensi_vectors_and_cov_matrix(
        [case_2, case_1], cov_txt, iso_reac_list=[(20000, 2), (10000, 4), (10000, 2)]
    )
    assert iso_reac_list == sorted(iso_reac_list)
    for case, vec in zip([case_2, case_1], vecs):
        assert vec == pytest.approx(_sensi_vector(case, iso_reac_list))
    g = cov_txt.group_nb
    for i, pair_v in enumerate(iso_reac_list):
        for j, pair_h in enumerate(iso_reac_list):
            block = cov_txt.get_covariance_block(pair_h, pair_v)
            expected = np.zeros((g, g)) if block is None else block
            assert cov_mat[i * g : (i + 1) * g, j * g : (j + 1) * g].toarray() == (
                pytest.approx(expected)
            )


def test_align_sensi_vectors_keeps_the_given_list(case_1):
    pairs = [(20000, 2), (99000, 2), (10000, 2)]
    [vec] = cl.align_sensi_vectors([case_1], pairs)
    assert vec == pytest.approx(_sensi_vector(case_1, pairs))


# --------------------------------------------------------------------------- reactions


@pytest.fixture
def restore_reactions():
    saved, saved_inv = dict(cl.reac_trad), dict(cl.reac_trad_inv)
    yield
    cl.reac_trad.clear()
    cl.reac_trad.update(saved)
    cl.reac_trad_inv.clear()
    cl.reac_trad_inv.update(saved_inv)


def _record_warnings(monkeypatch, module):
    messages = []
    monkeypatch.setattr(module, "warn", lambda msg, **kwargs: messages.append(msg))
    return messages


def test_unregistered_reaction_is_reported_then_registered(
    tmp_path, monkeypatch, restore_reactions
):
    import calins.core.alignment
    import calins.io.sdf

    with open(input_path("sensi_proper_2.sdf")) as f:
        lines = f.readlines()
    lines[6] = "iso-1        reac-x            10000    999\n"
    path = tmp_path / "reac_999.sdf"
    path.write_text("".join(lines))

    sdf_warnings = _record_warnings(monkeypatch, calins.io.sdf)
    df = cl.format_sensi_to_dataframe(str(path))
    assert 999 not in df["REAC"].tolist()
    assert any("999" in msg and "register_reaction" in msg for msg in sdf_warnings)

    cl.register_reaction(999, "n,test")
    assert cl.reac_trad["999"] == "N,TEST"
    assert cl.reac_trad_inv["N,TEST"] == "999"
    case = cl.Case(sdf_path=str(path))
    assert (10000, 999) in case.iso_reac_list
    assert (10000, 999) in cl.get_common_iso_reac_list([case])
    assert cl.get_common_iso_reac_list([case], reac_list=["N,TEST"]) == [(10000, 999)]

    # Ignored with a warning (not silently) once the reaction is no longer registered
    del cl.reac_trad_inv[cl.reac_trad.pop("999")]
    alignment_warnings = _record_warnings(monkeypatch, calins.core.alignment)
    assert (10000, 999) not in cl.get_common_iso_reac_list([case])
    assert any("999" in msg for msg in alignment_warnings)


def test_register_reaction_conflicts(restore_reactions):
    with pytest.raises(cl.UserInputError):
        cl.register_reaction(18, "MY_FISSION")
    with pytest.raises(cl.UserInputError):
        cl.register_reaction(998, "fission")
    with pytest.raises(cl.UserInputError):
        cl.register_reaction("998", "N,X")
    cl.register_reaction(18, "FISSION")  # same registration: no error
    cl.register_reaction(18, "MY_FISSION", overwrite=True)
    assert cl.reac_trad["18"] == "MY_FISSION"
    assert "FISSION" not in cl.reac_trad_inv


def test_unregistered_reaction_in_coverx_text_is_reported(
    tmp_path, monkeypatch, restore_reactions
):
    import calins.io.covariances.coverx

    text = open(input_path("cov_proper_1.txt")).read()
    text = text.replace(
        "     10000           4     10000           4           1",
        "     10000         999     10000         999           1",
    )
    path = tmp_path / "cov_999.txt"
    path.write_text(text)

    messages = _record_warnings(monkeypatch, calins.io.covariances.coverx)
    cov = cl.NDCovariances(str(path), format="coverx_text")
    assert (10000, 999) not in cov.iso_reac_list
    assert any("999" in msg for msg in messages)

    cl.register_reaction(999, "N,TEST")
    cov = cl.NDCovariances(str(path), format="coverx_text")
    assert (10000, 999) in cov.iso_reac_list


# --------------------------------------------------------------------------- posterior covariances


def test_posterior_covariances_object(assim_3_bench):
    post = assim_3_bench.post_cov_data
    assert post is assim_3_bench.post_cov_data
    assert isinstance(post, cl.NDCovariances)
    assert post.iso_reac_list == sorted(post.iso_reac_list)
    assert post.assimilation_iso_reac_list == assim_3_bench.iso_reac_list
    assert post.delta_mu == pytest.approx(assim_3_bench.delta_mu)

    g = post.group_nb
    for i, pair_v in enumerate(post.assimilation_iso_reac_list):
        for j, pair_h in enumerate(post.assimilation_iso_reac_list):
            block = post.get_covariance_block(pair_h, pair_v)
            expected = post.cov_mat[i * g : (i + 1) * g, j * g : (j + 1) * g]
            if block is None:
                assert not expected.any()
            else:
                assert block == pytest.approx(expected)


def test_posterior_covariances_in_calculations(case_1, case_2, assim_3_bench):
    post = assim_3_bench.post_cov_data

    unc = cl.calcul_uncertainty(case_1, post)
    assert unc.value == pytest.approx(assim_3_bench.post_uncertainty.value)
    assert unc.value == pytest.approx(
        cl.calcul_uncertainty(case_1, assim_3_bench).value
    )

    bias = cl.calcul_bias(case_1, post)
    assert bias.value == pytest.approx(assim_3_bench.bias.value)
    assert cl.calcul_bias(case_1, assim_3_bench).value == pytest.approx(bias.value)

    assert cl.calcul_Ck(case_1, case_2, post) == pytest.approx(
        cl.calcul_Ck(case_1, case_2, assim_3_bench)
    )


def test_calcul_bias_is_aligned_on_delta_mu(case_2, assim_3_bench):
    # case_2 does not necessarily have every pair of the assimilation
    expected = (
        -_sensi_vector(case_2, assim_3_bench.iso_reac_list) @ assim_3_bench.delta_mu
    ) * (1e5 * case_2.resp_calc)
    assert cl.calcul_bias(case_2, assim_3_bench).value == pytest.approx(expected)
    assert cl.calcul_bias(case_2, assim_3_bench.post_cov_data).value == (
        pytest.approx(expected)
    )


def test_posterior_covariances_xlsx_round_trip(case_1, assim_3_bench, tmp_path):
    post = assim_3_bench.post_cov_data
    post.write_xlsx(str(tmp_path))
    reread = cl.NDCovariances(str(tmp_path / "nd_covariances.xlsx"), format="xlsx")
    assert reread.iso_reac_list == post.iso_reac_list
    assert cl.calcul_uncertainty(case_1, reread).value == pytest.approx(
        assim_3_bench.post_uncertainty.value
    )


def test_posterior_covariances_require_gllsm(cov_txt):
    assim = cl.Assimilation(
        benchmarks_list=[input_path("sensi_proper_2.sdf")],
        appl_case=input_path("sensi_proper_1.sdf"),
        cov_data=cov_txt,
        auto_run=False,
    )
    with pytest.raises(cl.MissingDataError):
        _ = assim.post_cov_data
    with pytest.raises(cl.MissingDataError):
        cl.calcul_bias(input_path("sensi_proper_1.sdf"), assim)
