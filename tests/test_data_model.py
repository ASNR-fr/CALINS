"""Tests of the data model (typed results, covariance formats), the configuration and the
vectorised computations."""

from math import erf, sqrt

import numpy as np
import pandas as pd
import pytest

import calins as cl
from tests.conftest import input_path, make_bench_variants

# --------------------------------------------------------------------------- config


def test_config_defaults_and_resolved_log_dir(monkeypatch, tmp_path):
    from calins.config import Config, default_log_dir

    fresh = Config()
    assert fresh.verbose is True
    assert fresh.offline_export is False
    assert fresh.log_dir is None
    assert fresh.resolved_log_dir == default_log_dir()

    fresh.log_dir = str(tmp_path)
    assert fresh.resolved_log_dir == str(tmp_path)
    assert "log_dir=" in repr(fresh)


def test_config_log_dir_is_used(monkeypatch, tmp_path):
    monkeypatch.setattr(cl.config, "log_dir", str(tmp_path / "logs"))
    monkeypatch.setattr("calins._logging._session_started", False)
    with pytest.raises(cl.UserInputError):
        raise cl.UserInputError("logged in the configured directory")
    assert list((tmp_path / "logs").glob("*.log"))


# --------------------------------------------------------------------------- result types


def test_similarity_result_is_a_dict(case_1, case_2):
    res = cl.calcul_E(case_1, case_2, return_iso_reac_list=True, return_partial=True)
    assert isinstance(res, cl.SimilarityResult)
    assert isinstance(res, dict)
    assert list(res) == ["total_value", "iso_reac_list", "partial"]
    assert res.total_value == res["total_value"] == cl.calcul_E(case_1, case_2)
    assert float(res) == pytest.approx(res["total_value"])
    assert isinstance(res.partial, pd.DataFrame)
    with pytest.raises(AttributeError):
        _ = res.decomposition


def test_similarity_bare_value_without_details(case_1, case_2):
    assert isinstance(cl.calcul_SSR(case_1, case_2), float)
    res = cl.calcul_SSR(case_1, case_2, return_iso_reac_list=True)
    assert set(res) == {"total_value", "iso_reac_list"}


def test_usl_result_is_a_dict(assim_3_bench):
    res = assim_3_bench.USL_gllsm
    assert isinstance(res, cl.USLResult)
    assert isinstance(res, dict)
    assert res.method == "gllsm"
    assert res.USL == res["USL"]
    assert set(res) == {
        "USL",
        "calculational_margin",
        "bias",
        "std",
        "K",
        "N",
        "coverage",
        "confidence",
    }
    assert "method" not in res
    with pytest.raises(AttributeError):
        _ = res.not_a_key


# --------------------------------------------------------------------------- SSR / G_CEA


def _ssr_reference(appl_vec, bench_vec):
    num = den = 0.0
    for a, b in zip(appl_vec, bench_vec):
        den += abs(a)
        if a * b > 0:
            num += min(abs(a), abs(b))
    return 0 if den == 0 else num / den


def _g_cea_reference(appl_vec, bench_vec):
    integ = g_sum = 0.0
    for a, b in zip(appl_vec, bench_vec):
        integ += a
        if a * b > 0:
            if abs(a) >= abs(b):
                g_sum += a - b
        else:
            g_sum += a
    return 0 if integ == 0 else 1 - g_sum / integ


@pytest.mark.parametrize(
    "appl, bench",
    [
        ("sensi_proper_1.sdf", "sensi_proper_2.sdf"),
        ("sensi_proper_2.sdf", "sensi_proper_1.sdf"),
    ],
)
def test_vectorised_ssr_and_g_cea_match_reference(appl, bench):
    from calins.core.alignment import make_sensi_vectors

    appl_case, bench_case = cl.Case(input_path(appl)), cl.Case(input_path(bench))
    (appl_vec, bench_vec), iso_reac_list = make_sensi_vectors(
        cases_list=[appl_case, bench_case], operation="first"
    )

    ssr = cl.calcul_SSR(appl_case, bench_case, return_decomposition=True)
    g_cea = cl.calcul_G_CEA(appl_case, bench_case, return_decomposition=True)

    assert ssr["total_value"] == pytest.approx(_ssr_reference(appl_vec, bench_vec))
    assert g_cea["total_value"] == pytest.approx(_g_cea_reference(appl_vec, bench_vec))

    g = appl_case.group_nb
    for i, row in ssr["decomposition"].iterrows():
        sl = slice(i * g, (i + 1) * g)
        a, b = appl_vec[sl], bench_vec[sl]
        assert row["SIMILARITY_DENOMINATOR"] == pytest.approx(np.abs(a).sum())
        expected_num = sum(min(abs(x), abs(y)) for x, y in zip(a, b) if x * y > 0)
        assert row["SIMILARITY_NUMERATOR"] == pytest.approx(expected_num)
    assert len(g_cea["decomposition"]) == len(iso_reac_list)


# --------------------------------------------------------------------------- Whisper


def test_whisper_cdf_vectorised_matches_scalar_formula():
    from calins.assimilation.usl import whisper_extreme_value_cdf

    rng = np.random.default_rng(0)
    w = rng.uniform(0, 1, 7)
    b = rng.normal(0, 0.005, 7)
    s = rng.uniform(0.001, 0.01, 7)
    xs = np.linspace(-0.05, 0.05, 11)

    expected = []
    for x in xs:
        F = 1.0
        for wi, bi, si in zip(w, b, s):
            F *= (1.0 - wi) + (wi / 2.0) * (1.0 + erf((x + bi) / (si * sqrt(2.0))))
        expected.append(F)

    assert whisper_extreme_value_cdf(xs, w, b, s) == pytest.approx(expected)
    assert isinstance(whisper_extreme_value_cdf(0.01, w, b, s), float)
    assert whisper_extreme_value_cdf(0.01, w, b, s) == pytest.approx(expected[6])


# --------------------------------------------------------------------------- Assimilation.run


def test_assimilation_auto_run_false(cov_txt, tmp_path):
    benches = make_bench_variants(tmp_path, [1.001, 1.004, 1.006])
    kwargs = dict(
        benchmarks_list=benches,
        appl_case=input_path("sensi_proper_1.sdf"),
        cov_data=cov_txt,
    )
    lazy = cl.Assimilation(**kwargs, auto_run=False)
    assert lazy.has_run is False
    assert lazy.bias is None and lazy.USL_gllsm is None

    assert lazy.run() is lazy
    assert lazy.has_run is True
    eager = cl.Assimilation(**kwargs)
    assert lazy.bias.value == pytest.approx(eager.bias.value)
    assert lazy.USL_parametric["USL"] == pytest.approx(eager.USL_parametric["USL"])

    # A second call does not recompute (the benchmark filtering is not re-applied)
    prior_chi2 = lazy.prior_chi2
    lazy.run()
    assert lazy.prior_chi2 == prior_chi2


# --------------------------------------------------------------------------- covariance formats


def test_cov_dataf_has_cov_column_and_no_energy_row(cov_txt):
    assert "COV" in cov_txt.cov_dataf.columns
    assert "STD" not in cov_txt.cov_dataf.columns
    assert not (cov_txt.cov_dataf["ISO_H"] == 0).any()
    assert len(cov_txt.e_bins) == cov_txt.group_nb + 1


def test_xlsx_round_trip(cov_txt, tmp_path):
    output = tmp_path / "cov.xlsx"
    cov_txt.write_xlsx(str(output))

    sheets = pd.read_excel(output, sheet_name=None)
    assert set(sheets) == {"COV", "E_BINS"}

    reread = cl.NDCovariances(str(output), format="xlsx")
    assert reread.e_bins == pytest.approx(cov_txt.e_bins)
    assert reread.group_nb == cov_txt.group_nb
    assert len(reread.cov_dataf) == len(cov_txt.cov_dataf)
    assert np.array(reread.cov_dataf["COV"].iloc[0]) == pytest.approx(
        np.array(cov_txt.cov_dataf["COV"].iloc[0])
    )


def test_legacy_xlsx_with_std_column_and_energy_row(cov_txt, tmp_path):
    legacy = cov_txt.cov_dataf.rename(columns={"COV": "STD"})
    e_bins_row = pd.DataFrame(
        {
            "ISO_H": [0],
            "REAC_H": [0],
            "ISO_V": [0],
            "REAC_V": [0],
            "STD": [list(cov_txt.e_bins)],
        }
    )
    legacy = pd.concat([e_bins_row, legacy], ignore_index=True)
    legacy["STD"] = legacy["STD"].astype(str)
    output = tmp_path / "legacy.xlsx"
    legacy.to_excel(output)

    cov_df, e_bins, group_nb, header = cl.format_xlsx_to_dataframe(str(output))
    assert "COV" in cov_df.columns
    assert not (cov_df["ISO_H"] == 0).any()
    assert e_bins == pytest.approx(cov_txt.e_bins)
    assert group_nb == cov_txt.group_nb
    assert header is None


def _coverx_bytes(ngroup, e_bins, matrices):
    """Minimal little-endian COVERX binary file (full bands)."""

    def i4(*values):
        return np.array(values, dtype="<i4").tobytes()

    def f4(values):
        return np.asarray(values, dtype="<f4").tobytes()

    marker = i4(0)
    nmmp = 1
    out = marker
    out += b"COVERX" + b"CALINS TESTS" + i4(1) + marker * 2
    out += i4(ngroup, ngroup, 0, 1, nmmp, len(matrices), 1) + marker * 2
    out += b"DESCRI" + marker * 2
    out += f4(e_bins) + marker * 2
    out += i4(*([0] * 3 * nmmp))
    for _ in range(nmmp):
        out += marker * 2 + f4(np.zeros(2 * ngroup))
    for mat1, mt1, mat2, mt2, cov in matrices:
        out += marker * 2 + i4(mat1, mt1, mat2, mt2, 1) + marker * 2
        jband_ijj = []
        for j in range(ngroup):
            jband_ijj += [ngroup, j + 1]  # full row, starting at the first group
        out += i4(*jband_ijj) + i4(0) + marker * 2
        out += f4(np.asarray(cov).ravel())
    return out


def test_coverx_binary_parser(tmp_path):
    ngroup = 3
    e_bins = [2e7, 1e5, 1.0, 1e-5]
    cov_a = np.array([[1e-2, 2e-3, 0.0], [2e-3, 4e-3, 1e-4], [0.0, 1e-4, 9e-3]])
    cov_b = np.full((ngroup, ngroup), 5e-4)
    path = tmp_path / "cov.bin"
    path.write_bytes(
        _coverx_bytes(
            ngroup,
            e_bins,
            [
                (92235, 18, 92235, 18, cov_a),
                (1801, 2, 1801, 2, cov_b),  # renamed to 8001001
                (92238, 102, 92238, 102, np.zeros((ngroup, ngroup))),  # empty: skipped
            ],
        )
    )

    cov_df, read_e_bins, group_nb, header = cl.format_scale_binary_to_dataframe(
        str(path)
    )

    assert group_nb == ngroup
    assert read_e_bins == pytest.approx(e_bins)
    assert header.startswith("COVERX CALINS TESTS 1 DESCRI")
    assert cov_df[["ISO_H", "REAC_H", "ISO_V", "REAC_V"]].values.tolist() == [
        [92235, 18, 92235, 18],
        [8001001, 2, 8001001, 2],
    ]
    assert np.array(cov_df["COV"].iloc[0]) == pytest.approx(cov_a, rel=1e-6)
    assert np.array(cov_df["COV"].iloc[1]) == pytest.approx(cov_b, rel=1e-6)


def test_make_cov_matrix_is_csr_and_matches_blocks(case_1, cov_txt):
    from scipy.sparse import csr_matrix

    from calins.core.alignment import make_cov_matrix

    cov_mat, iso_reac_list = make_cov_matrix(cov_txt, case_1.iso_reac_list)
    assert isinstance(cov_mat, csr_matrix)
    g = cov_txt.group_nb
    assert cov_mat.shape == (len(iso_reac_list) * g,) * 2

    dense = cov_mat.toarray()
    for i, (iso, reac) in enumerate(iso_reac_list):
        block = cov_txt.get_covariance_block((iso, reac), (iso, reac))
        if block is not None:
            assert dense[i * g : (i + 1) * g, i * g : (i + 1) * g] == pytest.approx(
                block
            )
