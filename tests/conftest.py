import os
import sys
import tempfile

import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SRC = os.path.join(ROOT, "src")
if SRC not in sys.path:
    sys.path.insert(0, SRC)

import calins as cl  # noqa: E402

TEST_INPUTS_ROOT = os.path.join(
    os.path.dirname(os.path.abspath(__file__)), "test_inputs"
)

# Keep the user's ~/.CALINS folder untouched during the tests. Must be set before
# any CALINS function is called (test modules build objects at import time).
cl.config.log_dir = tempfile.mkdtemp(prefix="calins_test_logs_")
cl.config.verbose = False


def input_path(name):
    return os.path.join(TEST_INPUTS_ROOT, name)


def make_bench_variants(directory, keff_calc_values, template="sensi_proper_2.sdf"):
    """Write copies of a benchmark SDF with different calculated keff (line 4 of the SDF).

    The test benchmarks all share the same keff, which makes some statistics
    (Shapiro-Wilk, trending) degenerate.
    """
    with open(input_path(template)) as f:
        lines = f.readlines()
    paths = []
    for i, keff in enumerate(keff_calc_values):
        new_lines = list(lines)
        new_lines[3] = f"  {keff:.5f} +/-   0.00030 k-eff from the forward case\n"
        path = os.path.join(str(directory), f"bench_variant_{i}.sdf")
        with open(path, "w") as f:
            f.writelines(new_lines)
        paths.append(path)
    return paths


@pytest.fixture(autouse=True)
def run_in_tmp_dir(tmp_path, monkeypatch):
    """Every test runs in its own temporary working directory (HTML/PNG exports)."""
    monkeypatch.chdir(tmp_path)
    yield tmp_path


@pytest.fixture(scope="session")
def case_1():
    return cl.Case(sdf_path=input_path("sensi_proper_1.sdf"))


@pytest.fixture(scope="session")
def case_2():
    return cl.Case(sdf_path=input_path("sensi_proper_2.sdf"))


@pytest.fixture(scope="session")
def cov_txt():
    return cl.NDCovariances(input_path("cov_proper_1.txt"), format="coverx_text")


@pytest.fixture(scope="session")
def assim_3_bench(cov_txt):
    return cl.Assimilation(
        benchmarks_list=[
            input_path("sensi_proper_2.sdf"),
            input_path("sensi_proper_3.sdf"),
            input_path("sensi_proper_4.sdf"),
        ],
        appl_case=input_path("sensi_proper_1.sdf"),
        cov_data=cov_txt,
    )
