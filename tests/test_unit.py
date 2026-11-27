import os
import time
import unittest

import pandas as pd

# sys.path and LOG_DIR are configured in conftest.py
import calins as cl
from tests.conftest import make_bench_variants

TEST_INPUTS_ROOT = os.path.join(os.path.dirname(__file__), "test_inputs")

sensi_proper_path_1 = os.path.join(TEST_INPUTS_ROOT, "sensi_proper_1.sdf")
sensi_proper_path_2 = os.path.join(TEST_INPUTS_ROOT, "sensi_proper_2.sdf")
sensi_proper_path_3 = os.path.join(TEST_INPUTS_ROOT, "sensi_proper_3.sdf")
sensi_proper_path_4 = os.path.join(TEST_INPUTS_ROOT, "sensi_proper_4.sdf")

sensi_case_1 = cl.Case(sdf_path=sensi_proper_path_1)
sensi_case_2 = cl.Case(sdf_path=sensi_proper_path_2)

cov_scale_proper_path_1 = os.path.join(TEST_INPUTS_ROOT, "cov_proper_1.txt")
cov_dataf_1_scale_tuple = cl.format_scale_txt_to_dataframe(cov_scale_proper_path_1)
cov_dataf_1_scale = cov_dataf_1_scale_tuple[0]  # Extract DataFrame from tuple
cov_1_nd = cl.NDCovariances(cov_scale_proper_path_1, format="coverx_text")


class TestFunctions(unittest.TestCase):

    def assertDataframeEqual(self, a, b, msg="Both Dataframes are not equals"):
        try:
            pd.testing.assert_frame_equal(a, b)
        except AssertionError as e:
            raise self.failureException(msg) from e

    def setUp(self):
        # Set up any necessary variables or configurations before each test
        self.addTypeEqualityFunc(pd.DataFrame, self.assertDataframeEqual)
        pass

    def tearDown(self):
        # Clean up any resources or configurations after each test
        pass

    def test_formatage(self):

        # --- Test format_scale_txt_to_dataframe with empty file
        with self.assertRaises(IndexError):
            cl.format_scale_txt_to_dataframe(
                os.path.join(TEST_INPUTS_ROOT, "empty_file.txt")
            )

        # --- Test formatting cov data - SCALE
        self.assertGreater(len(cov_dataf_1_scale_tuple[0]["COV"]), 0)

        # --- Test formatting cov data - COMAC
        cov_comac_proper_path_2 = os.path.join(TEST_INPUTS_ROOT, "cov_proper_2_comac")
        cov_dataf_2_comac = cl.format_comac_to_dataframe(cov_comac_proper_path_2)
        self.assertFalse(cov_dataf_2_comac[0].empty)

        # --- Test NDCovariances object creation
        cov_obj_scale = cl.NDCovariances(
            input_path=cov_scale_proper_path_1, format="coverx_text"
        )
        self.assertIsNotNone(cov_obj_scale.cov_dataf)
        self.assertEqual(cov_obj_scale.format, "coverx_text")
        self.assertIsNotNone(cov_obj_scale.iso_reac_list)
        self.assertIsInstance(cov_obj_scale.iso_reac_list, list)
        # --- Test for setter and getter on cl.NDCovariances.cov_dataf and cl.NDCovariances.iso_reac_list
        cov_obj_scale.cov_dataf.at[1, "ISO_H"] = 30000
        cov_obj_scale.cov_dataf.at[1, "ISO_V"] = 30000
        cov_obj_scale.cov_dataf = cov_obj_scale.cov_dataf.copy()
        self.assertIn(30000, cov_obj_scale.iso_list)
        print("Test successfull for creating NDCovariances object (SCALE text)")

        cov_obj_comac = cl.NDCovariances(
            input_path=cov_comac_proper_path_2, format="comac"
        )
        self.assertIsNotNone(cov_obj_comac.cov_dataf)
        self.assertEqual(cov_obj_comac.format, "comac")
        self.assertIsNotNone(cov_obj_comac.iso_reac_list)
        self.assertIsInstance(cov_obj_comac.iso_reac_list, list)
        print("Test successfull for creating NDCovariances object (COMAC)")

        cov_comac_corrupted_path_1 = os.path.join(
            TEST_INPUTS_ROOT, "cov_corrupted_2_comac"
        )
        with self.assertRaises(cl.EmptyParsingError):
            cl.format_comac_to_dataframe(cov_comac_corrupted_path_1)

        # --- Test SDF formatting with addition of sensitivities for equal isotope and reaction numbers (typically H1 and H1-H2O)
        sensi_df = cl.format_sensi_to_dataframe(
            input_sdf_path=sensi_proper_path_3, std=True
        )

        self.assertAlmostEqual(sensi_df["SENSI"][3][0], 6.000000e-04, places=4)
        self.assertAlmostEqual(sensi_df["SENSI"][3][1], 6.000000e-04, places=4)
        self.assertAlmostEqual(sensi_df["SENSI_INTEGRAL"][3], 1.200000e-03, places=4)
        self.assertAlmostEqual(sensi_df["SENSI_STD"][3][0], 7.071070e-06, places=8)
        self.assertAlmostEqual(sensi_df["SENSI_STD"][3][1], 7.071070e-06, places=8)
        self.assertAlmostEqual(sensi_df["STD_INTEGRAL"][3], 1.0e-05, places=5)
        self.assertAlmostEqual(
            sensi_df["SENSI_INTEGRAL_ABS"][3], 1.200000e-03, places=4
        )

        # --- export sensi
        sensi_case_1.export_to_html(output_html_path="./sensi_test.html")

        # --- Test condense sdf (output written in the temporary working directory)
        input_path = os.path.join(TEST_INPUTS_ROOT, "sensi_proper_1.sdf")
        output_path = os.path.join(os.getcwd(), "sensi_proper_1_condensed.sdf")

        cl.condense_sdf(
            input_sdf_path=input_path,
            output_ebins=[2.000000e07, 1.000000e-05],
            output_sdf_path=output_path,
        )
        sensi_case_1_condensed = cl.format_sensi_to_dataframe(
            input_sdf_path=output_path
        )
        wanted_df = pd.DataFrame(
            {
                "ISO": [10000, 10000, 20000],
                "REAC": [2, 4, 2],
                "SENSI": [[0.0002], [0.0006], [0.0006]],
                "SENSI_INTEGRAL": [2.000000e-04, 6.000000e-04, 6.000000e-04],
                "STD_INTEGRAL": [7.071070e-06, 7.071070e-06, 7.071070e-06],
                "SENSI_INTEGRAL_ABS": [2.000000e-04, 6.000000e-04, 6.000000e-04],
            }
        )

        self.assertDataframeEqual(wanted_df, sensi_case_1_condensed)

        # --- Test for setter and getter on cl.Case.sensitivities
        appl_case = cl.Case(sdf_path=sensi_proper_path_1)
        appl_case.sensitivities.at[0, "ISO"] = 40000
        appl_case.sensitivities.at[1, "ISO"] = 40000
        appl_case.sensitivities = appl_case.sensitivities.copy()
        self.assertIn(40000, appl_case.iso_list)

        print(
            "Test successfull for setter and getter on cl.Case.sensitivities and cl.Case.iso_reac_list"
        )

    def test_E(self):

        E = cl.calcul_E(case_1=sensi_proper_path_1, case_2=sensi_proper_path_2)
        self.assertAlmostEqual(E, 0.7182, places=4)

        E = cl.calcul_E(case_1=sensi_case_1, case_2=sensi_case_2)
        self.assertAlmostEqual(E, 0.7182, places=4)

        E = cl.calcul_E(case_1=sensi_proper_path_1, case_2=sensi_case_2)
        self.assertAlmostEqual(E, 0.7182, places=4)

        print("Test successfull for calculation type E")

    def test_SSR(self):

        SSR = cl.calcul_SSR(
            appl_case=sensi_proper_path_1, bench_case=sensi_proper_path_2
        )
        self.assertAlmostEqual(SSR, 0.5714, places=4)

        SSR = cl.calcul_SSR(appl_case=sensi_case_1, bench_case=sensi_case_2)
        self.assertAlmostEqual(SSR, 0.5714, places=4)

        SSR = cl.calcul_SSR(appl_case=sensi_proper_path_1, bench_case=sensi_case_2)
        self.assertAlmostEqual(SSR, 0.5714, places=4)
        print("Test successfull for calculation type SS")

    def test_G_CEA(self):

        G = cl.calcul_G_CEA(
            appl_case=sensi_proper_path_1, bench_case=sensi_proper_path_2
        )
        self.assertAlmostEqual(G, 0.5714, places=4)

        G = cl.calcul_G_CEA(appl_case=sensi_case_1, bench_case=sensi_case_2)
        self.assertAlmostEqual(G, 0.5714, places=4)

        G = cl.calcul_G_CEA(appl_case=sensi_proper_path_1, bench_case=sensi_case_2)
        self.assertAlmostEqual(G, 0.5714, places=4)

        print("Test successfull for calculation type G CEA")

    def test_G(self):

        G = cl.calcul_G(case_1=sensi_proper_path_1, case_2=sensi_proper_path_2)
        self.assertAlmostEqual(G, 0.71795, places=4)

        G = cl.calcul_G(case_1=sensi_case_1, case_2=sensi_case_2)
        self.assertAlmostEqual(G, 0.71795, places=4)

        G = cl.calcul_G(case_1=sensi_proper_path_1, case_2=sensi_case_2)
        self.assertAlmostEqual(G, 0.71795, places=4)

        print("Test successfull for calculation type G")

    def test_Ck(self):

        Ck = cl.calcul_Ck(
            case_1=sensi_proper_path_1, case_2=sensi_proper_path_2, cov_data=cov_1_nd
        )
        self.assertAlmostEqual(Ck, 0.7807, places=4)

        Ck = cl.calcul_Ck(case_1=sensi_case_1, case_2=sensi_case_2, cov_data=cov_1_nd)
        self.assertAlmostEqual(Ck, 0.7807, places=4)

        Ck = cl.calcul_Ck(
            case_1=sensi_case_1, case_2=sensi_proper_path_2, cov_data=cov_1_nd
        )
        self.assertAlmostEqual(Ck, 0.7807, places=4)

        # Test with NDCovariances object
        cov_obj = cl.NDCovariances(
            input_path=cov_scale_proper_path_1, format="coverx_text"
        )
        Ck = cl.calcul_Ck(case_1=sensi_case_1, case_2=sensi_case_2, cov_data=cov_obj)
        self.assertAlmostEqual(Ck, 0.7807, places=4)

        print("Test successfull for calculation type Ck")

    def test_prior_unc(self):

        prior_unc = cl.calcul_uncertainty(appl_case=sensi_case_1, cov_data=cov_1_nd)
        self.assertAlmostEqual(prior_unc.value, 1.12811, places=4)

        prior_unc = cl.calcul_uncertainty(
            appl_case=sensi_case_1,
            cov_data=cov_1_nd,
            exclude_iso=[20000],
            reac_list=[2, 4],
        )
        self.assertAlmostEqual(prior_unc.value, 8.5277e-1, places=4)

        prior_unc = cl.calcul_uncertainty(
            appl_case=sensi_proper_path_1, cov_data=cov_1_nd
        )
        self.assertAlmostEqual(prior_unc.value, 1.12811, places=4)

        # Test with NDCovariances object
        cov_obj = cl.NDCovariances(
            input_path=cov_scale_proper_path_1, format="coverx_text"
        )
        prior_unc = cl.calcul_uncertainty(appl_case=sensi_case_1, cov_data=cov_obj)
        self.assertAlmostEqual(prior_unc.value, 1.12811, places=4)

        prior_unc = cl.calcul_uncertainty(
            appl_case=sensi_proper_path_3, cov_data=cov_1_nd
        )
        self.assertAlmostEqual(prior_unc.value, 1.12811, places=4)

        log_path = os.path.join(
            cl.logs.LOG_DIR, f'CALINS_{time.strftime("%Y-%m-%d")}.log'
        )
        with open(log_path) as f:
            nb_lines_before = len(f.readlines())
        cl.calcul_uncertainty(appl_case=sensi_proper_path_3, cov_data=cov_1_nd)
        with open(log_path) as f:
            new_lines = f.readlines()[nb_lines_before:]

        self.assertTrue(any("WARNING" in line for line in new_lines))

        prior_unc.export_to_html(output_html_path="./prior_unc_test.html")

        print("Test successfull for calculation type a priori uncertainty")

    def test_assimilation(self):
        # --- Test wrong isotope list as input
        with self.assertRaises(cl.UserInputError):
            cl.Assimilation(
                benchmarks_list=[sensi_proper_path_1],
                appl_case=sensi_proper_path_2,
                cov_data=cov_1_nd,
                iso_reac_list=[("3", "1"), ("3", "2")],
            )

        # --- Test calculation
        assim = cl.Assimilation(
            benchmarks_list=[sensi_proper_path_2],
            appl_case=sensi_proper_path_1,
            cov_data=cov_1_nd,
        )

        self.assertAlmostEqual(assim.prior_uncertainty.value, 1.12811, places=4)
        self.assertAlmostEqual(assim.bias.value, 2.423986551e-2, places=4)
        self.assertAlmostEqual(assim.post_uncertainty.value, 1.1281, places=4)

        # --- Test calculation with Ck sorting
        assim = cl.Assimilation(
            benchmarks_list=[sensi_proper_path_2, sensi_proper_path_4],
            appl_case=sensi_proper_path_1,
            cov_data=cov_1_nd,
            Ck_threshold=0.7,
        )

        self.assertAlmostEqual(assim.prior_uncertainty.value, 1.12811, places=4)
        self.assertAlmostEqual(assim.bias.value, 2.423986551e-2, places=4)
        self.assertAlmostEqual(assim.post_uncertainty.value, 1.1281, places=4)

        assim.export_to_html(output_html_path="./assim_test.html")

        # --- Test calculation with NDCovariances object (recommended default option)
        assim_nd = cl.Assimilation(
            benchmarks_list=[sensi_proper_path_2],
            appl_case=sensi_proper_path_1,
            cov_data=cov_1_nd,
        )

        self.assertAlmostEqual(assim_nd.prior_uncertainty.value, 1.12811, places=4)
        self.assertAlmostEqual(assim_nd.bias.value, 2.423986551e-2, places=4)
        self.assertAlmostEqual(assim_nd.post_uncertainty.value, 1.1281, places=4)

        assim_nd.export_appl_case_sensi_to_html(
            output_html_path="./assim_application_case_sensitivities_test.html"
        )

        print("Test successfull for calculation type GLLSM")

    def test_USL_gllsm(self):
        """Test GLLSM-based USL calculation."""
        # --- With 1 benchmark: N < 2 -> USL not calculable
        assim = cl.Assimilation(
            benchmarks_list=[sensi_proper_path_2],
            appl_case=sensi_proper_path_1,
            cov_data=cov_1_nd,
        )

        self.assertIsInstance(assim.USL_gllsm, dict)
        expected_keys = {
            "USL",
            "calculational_margin",
            "bias",
            "std",
            "K",
            "N",
            "coverage",
            "confidence",
        }
        self.assertEqual(set(assim.USL_gllsm.keys()), expected_keys)
        self.assertEqual(assim.USL_gllsm["N"], 1)
        self.assertIsNone(assim.USL_gllsm["USL"])
        self.assertIsNone(assim.USL_gllsm["calculational_margin"])
        self.assertIsNone(assim.USL_gllsm["K"])

        # --- With multiple benchmarks: N >= 2 -> USL calculable
        assim2 = cl.Assimilation(
            benchmarks_list=[
                sensi_proper_path_2,
                sensi_proper_path_3,
                sensi_proper_path_4,
            ],
            appl_case=sensi_proper_path_1,
            cov_data=cov_1_nd,
        )

        self.assertIsNotNone(assim2.USL_gllsm["USL"])
        self.assertIsNotNone(assim2.USL_gllsm["K"])
        self.assertEqual(assim2.USL_gllsm["coverage"], 0.95)
        self.assertEqual(assim2.USL_gllsm["confidence"], 0.95)

        # Check formula consistency: USL = 1 - CM - MOS
        self.assertAlmostEqual(
            assim2.USL_gllsm["USL"],
            1.0 - assim2.USL_gllsm["calculational_margin"] - assim2.MOS,
            places=10,
        )

        # Check USL value (placeholder - to be replaced with reference value)
        self.assertAlmostEqual(assim2.USL_gllsm["USL"], 0.95, places=4)
        self.assertAlmostEqual(assim2.USL_gllsm["K"], 7.6559, places=4)

        print("Test successfull for USL GLLSM method")

    def test_USL_parametric(self):
        """Test parametric USL calculation."""
        # --- With 1 benchmark: N < 2 -> USL not calculable
        assim = cl.Assimilation(
            benchmarks_list=[sensi_proper_path_2],
            appl_case=sensi_proper_path_1,
            cov_data=cov_1_nd,
        )

        self.assertIsInstance(assim.USL_parametric, dict)
        expected_keys = {
            "USL",
            "calculational_margin",
            "beta",
            "sigma_beta",
            "kappa",
            "k_bar",
            "Delta_m",
            "s_k",
            "sigma_bar_k",
            "N",
            "coverage",
            "confidence",
            "shapiro_stat",
            "shapiro_pvalue",
            "normality_passed",
        }
        self.assertEqual(set(assim.USL_parametric.keys()), expected_keys)
        self.assertEqual(assim.USL_parametric["N"], 1)
        self.assertIsNone(assim.USL_parametric["USL"])
        self.assertIsNone(assim.USL_parametric["calculational_margin"])
        self.assertIsNone(assim.USL_parametric["kappa"])
        self.assertIsNone(assim.USL_parametric["sigma_beta"])
        self.assertIsNotNone(assim.USL_parametric["beta"])  # beta is still defined
        self.assertEqual(
            assim.USL_parametric["Delta_m"], max(0.0, assim.USL_parametric["beta"])
        )

        # --- With multiple benchmarks: N >= 2 -> USL calculable
        assim2 = cl.Assimilation(
            benchmarks_list=[
                sensi_proper_path_2,
                sensi_proper_path_3,
                sensi_proper_path_4,
            ],
            appl_case=sensi_proper_path_1,
            cov_data=cov_1_nd,
        )

        self.assertIsNotNone(assim2.USL_parametric["USL"])
        self.assertIsNotNone(assim2.USL_parametric["kappa"])
        self.assertEqual(assim2.USL_parametric["coverage"], 0.95)
        self.assertEqual(assim2.USL_parametric["confidence"], 0.95)

        # Check formula consistency: USL = 1 - CM - MOS
        self.assertAlmostEqual(
            assim2.USL_parametric["USL"],
            1.0 - assim2.USL_parametric["calculational_margin"] - assim2.MOS,
            places=10,
        )

        # Check CM formula: CM = -beta + kappa * sigma_beta + Delta_m
        self.assertAlmostEqual(
            assim2.USL_parametric["calculational_margin"],
            -assim2.USL_parametric["beta"]
            + assim2.USL_parametric["kappa"] * assim2.USL_parametric["sigma_beta"]
            + assim2.USL_parametric["Delta_m"],
            places=10,
        )

        # Check Delta_m = max(0, beta)
        self.assertEqual(
            assim2.USL_parametric["Delta_m"], max(0.0, assim2.USL_parametric["beta"])
        )

        # Check USL values with default p=0.95, q=0.95
        self.assertAlmostEqual(assim2.USL_parametric["USL"], 0.93452, places=4)
        self.assertAlmostEqual(assim2.USL_parametric["beta"], 0.010050, places=6)
        self.assertAlmostEqual(assim2.USL_parametric["kappa"], 7.6559, places=4)

        # Shapiro-Wilk: the 3 test benchmarks share the same keff (constant k_tilde),
        # the test is not applicable -> None (instead of NaN)
        self.assertIsNone(assim2.USL_parametric["shapiro_pvalue"])
        self.assertIsNone(assim2.USL_parametric["normality_passed"])

        print("Test successfull for USL parametric method")

    def test_USL_parametric_normality_test(self):
        """Test that Shapiro-Wilk normality test runs with enough (non identical) benchmarks."""
        bench_paths = make_bench_variants(os.getcwd(), [1.001, 1.004, 1.006, 1.010])
        assim = cl.Assimilation(
            benchmarks_list=bench_paths,
            appl_case=sensi_proper_path_1,
            cov_data=cov_1_nd,
        )

        # With >= 3 benchmarks, normality test should produce a result
        self.assertIsNotNone(assim.USL_parametric["shapiro_pvalue"])
        self.assertIsNotNone(assim.USL_parametric["shapiro_stat"])
        self.assertIsInstance(assim.USL_parametric["normality_passed"], bool)

        # Check pvalue is between 0 and 1
        self.assertGreaterEqual(assim.USL_parametric["shapiro_pvalue"], 0.0)
        self.assertLessEqual(assim.USL_parametric["shapiro_pvalue"], 1.0)

        print("Test successfull for USL parametric normality test")

    def test_USL_nonparametric(self):
        """Test nonparametric rank-order USL calculation."""
        assim = cl.Assimilation(
            benchmarks_list=[sensi_proper_path_2],
            appl_case=sensi_proper_path_1,
            cov_data=cov_1_nd,
        )

        # Check that USL_nonparametric dict is populated with expected keys
        self.assertIsInstance(assim.USL_nonparametric, dict)
        expected_keys = {
            "USL",
            "calculational_margin",
            "beta",
            "sigma_beta",
            "min_k_tilde",
            "Delta_m",
            "sigma_worst",
            "CNP",
            "m_NP",
            "N",
            "coverage",
            "n_sigma",
        }
        self.assertEqual(set(assim.USL_nonparametric.keys()), expected_keys)

        # Check default parameters
        self.assertEqual(assim.USL_nonparametric["coverage"], 0.95)
        self.assertEqual(assim.USL_nonparametric["n_sigma"], 1.645)
        self.assertEqual(assim.USL_nonparametric["N"], 1)

        # With 1 benchmark: CNP = 1 - 0.95^1 = 0.05, which is <= 0.4 -> USL should be None
        self.assertAlmostEqual(assim.USL_nonparametric["CNP"], 0.05, places=4)
        self.assertIsNone(assim.USL_nonparametric["USL"])
        self.assertIsNone(assim.USL_nonparametric["calculational_margin"])
        self.assertIsNone(assim.USL_nonparametric["m_NP"])

        # Check beta = min(k_tilde) - 1
        self.assertAlmostEqual(
            assim.USL_nonparametric["beta"],
            assim.USL_nonparametric["min_k_tilde"] - 1.0,
            places=10,
        )

        # Check sigma_beta = n_sigma * sigma_worst
        self.assertAlmostEqual(
            assim.USL_nonparametric["sigma_beta"],
            assim.USL_nonparametric["n_sigma"] * assim.USL_nonparametric["sigma_worst"],
            places=10,
        )

        print("Test successfull for USL nonparametric method")

    def test_USL_nonparametric_sufficient_benchmarks(self):
        """Test nonparametric USL when enough benchmarks are provided (CNP > 0.4)."""
        # Use multiple benchmarks to get CNP > 0.4
        bench_list = [
            sensi_proper_path_2,
            sensi_proper_path_3,
            sensi_proper_path_4,
        ] * 5  # 15 benchmarks
        assim = cl.Assimilation(
            benchmarks_list=bench_list,
            appl_case=sensi_proper_path_1,
            cov_data=cov_1_nd,
        )

        # CNP = 1 - 0.95^N should be > 0.4 with enough benchmarks
        N_active = assim.USL_nonparametric["N"]
        expected_CNP = 1.0 - 0.95**N_active
        self.assertAlmostEqual(assim.USL_nonparametric["CNP"], expected_CNP, places=10)

        if expected_CNP > 0.4:
            # USL should be calculable
            self.assertIsNotNone(assim.USL_nonparametric["USL"])
            self.assertIsNotNone(assim.USL_nonparametric["calculational_margin"])
            self.assertIsNotNone(assim.USL_nonparametric["m_NP"])

            # Check formula consistency: USL = 1 - CM - MOS
            self.assertAlmostEqual(
                assim.USL_nonparametric["USL"],
                1.0 - assim.USL_nonparametric["calculational_margin"] - assim.MOS,
                places=10,
            )

            # Check CM = -beta + sigma_beta + Delta_m + m_NP
            self.assertAlmostEqual(
                assim.USL_nonparametric["calculational_margin"],
                -assim.USL_nonparametric["beta"]
                + assim.USL_nonparametric["sigma_beta"]
                + assim.USL_nonparametric["Delta_m"]
                + assim.USL_nonparametric["m_NP"],
                places=10,
            )

        print("Test successfull for USL nonparametric with sufficient benchmarks")

    def test_USL_custom_MOS(self):
        """Test that custom MOS value is correctly applied to all USL methods."""
        custom_MOS = 0.02
        assim = cl.Assimilation(
            benchmarks_list=[
                sensi_proper_path_2,
                sensi_proper_path_3,
                sensi_proper_path_4,
            ],
            appl_case=sensi_proper_path_1,
            cov_data=cov_1_nd,
            MOS=custom_MOS,
        )

        self.assertEqual(assim.MOS, custom_MOS)

        # GLLSM: USL = 1 - CM - MOS
        self.assertIsNotNone(assim.USL_gllsm["USL"])
        self.assertAlmostEqual(
            assim.USL_gllsm["USL"],
            1.0 - assim.USL_gllsm["calculational_margin"] - custom_MOS,
            places=10,
        )

        # Parametric: USL = 1 - CM - MOS
        self.assertIsNotNone(assim.USL_parametric["USL"])
        self.assertAlmostEqual(
            assim.USL_parametric["USL"],
            1.0 - assim.USL_parametric["calculational_margin"] - custom_MOS,
            places=10,
        )

        print("Test successfull for USL with custom MOS")

    def test_USL_parametric_custom_params(self):
        """Test parametric USL with custom p and q values."""
        assim = cl.Assimilation(
            benchmarks_list=[
                sensi_proper_path_2,
                sensi_proper_path_3,
                sensi_proper_path_4,
            ],
            appl_case=sensi_proper_path_1,
            cov_data=cov_1_nd,
        )

        # Store the default kappa (p=0.95, q=0.95)
        kappa_default = assim.USL_parametric["kappa"]

        # Re-run with more conservative parameters (coverage=0.99, confidence=0.99)
        result = assim.calcul_USL_parametric(coverage=0.99, confidence=0.99)

        self.assertEqual(result["coverage"], 0.99)
        self.assertEqual(result["confidence"], 0.99)

        # kappa should be larger with higher p and q (more conservative)
        self.assertGreater(result["kappa"], kappa_default)

        print("Test successfull for USL parametric custom parameters")

    def test_USL_trending(self):
        """Test trending USL calculation (NUREG/CR-6698 single-sided lower tolerance band)."""
        # --- With 1 benchmark: N < 3 -> USL not calculable
        assim = cl.Assimilation(
            benchmarks_list=[sensi_proper_path_2],
            appl_case=sensi_proper_path_1,
            cov_data=cov_1_nd,
        )

        self.assertIsInstance(assim.USL_trending, dict)
        expected_keys = {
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
            "N",
            "confidence",
            "coverage",
            "t_fit",
            "t_critical",
            "trend_significant",
        }
        self.assertEqual(set(assim.USL_trending.keys()), expected_keys)
        self.assertEqual(assim.USL_trending["N"], 1)
        self.assertIsNone(assim.USL_trending["USL"])
        self.assertIsNone(assim.USL_trending["calculational_margin"])
        self.assertIsNone(assim.USL_trending["beta_1"])

        # --- With multiple benchmarks: N >= 3 -> USL calculable
        assim2 = cl.Assimilation(
            benchmarks_list=[
                sensi_proper_path_2,
                sensi_proper_path_3,
                sensi_proper_path_4,
            ],
            appl_case=sensi_proper_path_1,
            cov_data=cov_1_nd,
        )

        self.assertIsNotNone(assim2.USL_trending["USL"])
        self.assertIsNotNone(assim2.USL_trending["beta_1"])
        self.assertIsNotNone(assim2.USL_trending["S_p"])
        self.assertEqual(assim2.USL_trending["confidence"], 0.95)
        self.assertEqual(assim2.USL_trending["coverage"], 0.95)

        # Check formula consistency: USL = 1 - CM - MOS
        self.assertAlmostEqual(
            assim2.USL_trending["USL"],
            1.0 - assim2.USL_trending["calculational_margin"] - assim2.MOS,
            places=10,
        )

        # Check CM = -beta_x + sigma_beta_x + Delta_m
        self.assertAlmostEqual(
            assim2.USL_trending["calculational_margin"],
            -assim2.USL_trending["beta_x"]
            + assim2.USL_trending["sigma_beta_x"]
            + assim2.USL_trending["Delta_m"],
            places=10,
        )

        # Check Delta_m = max(0, beta_x)
        self.assertEqual(
            assim2.USL_trending["Delta_m"], max(0.0, assim2.USL_trending["beta_x"])
        )

        # Check that x_eval is the max Ck value
        self.assertGreater(assim2.USL_trending["x_eval"], 0.0)
        self.assertLessEqual(assim2.USL_trending["x_eval"], 1.0)

        # Check S_p = sqrt(sigma_fit² + sigma_bar²)
        import math

        self.assertAlmostEqual(
            assim2.USL_trending["S_p"],
            math.sqrt(
                assim2.USL_trending["sigma_fit"] ** 2
                + assim2.USL_trending["sigma_bar"] ** 2
            ),
            places=10,
        )

        # Check t-test produced a result
        self.assertIsNotNone(assim2.USL_trending["t_fit"])
        self.assertIsNotNone(assim2.USL_trending["t_critical"])
        self.assertIsInstance(assim2.USL_trending["trend_significant"], bool)

        # trend_significant should be consistent with t_fit vs t_critical
        self.assertEqual(
            assim2.USL_trending["trend_significant"],
            assim2.USL_trending["t_fit"] > assim2.USL_trending["t_critical"],
        )

        print("Test successfull for USL trending method")

    def test_USL_trending_custom_params(self):
        """Test trending USL with custom confidence and proportion."""
        assim = cl.Assimilation(
            benchmarks_list=[
                sensi_proper_path_2,
                sensi_proper_path_3,
                sensi_proper_path_4,
            ],
            appl_case=sensi_proper_path_1,
            cov_data=cov_1_nd,
        )

        # Default params
        usl_default = assim.USL_trending["USL"]

        # Re-run with less conservative parameters
        result = assim.calcul_USL_trending(confidence=0.90, coverage=0.90)
        self.assertEqual(result["confidence"], 0.90)
        self.assertEqual(result["coverage"], 0.90)

        # Less conservative -> higher USL (smaller margin)
        self.assertGreater(result["USL"], usl_default)

        print("Test successfull for USL trending custom parameters")


if __name__ == "__main__":
    unittest.main()
