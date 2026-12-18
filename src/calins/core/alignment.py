"""Alignment of sensitivity vectors and covariance matrices on a common (isotope, reaction) list."""

import numpy as np
import pandas as pd
from scipy.sparse import coo_matrix, csr_matrix

from .._logging import warn
from ..constants import reac_trad, reac_trad_inv
from ..covariances import NDCovariances
from ..exceptions import DimError, EmptyParsingError, UserInputError
from .nuclides import convert_iso_id_to_string, convert_iso_string_to_id

__all__ = [
    "make_cov_matrix",
    "get_common_iso_reac_list",
    "make_sensi_vectors",
    "align_sensi_vectors",
    "make_sensi_vectors_and_cov_matrix",
    "check_dimmensions",
    "check_correspondences",
]


# ----- Build the covariance matrix according to the 'iso_reac_list'
def make_cov_matrix(cov_data, iso_reac_list: list):
    """Create a covariance matrix from covariance data.

    Parameters
    ----------
    cov_data : NDCovariances
        Covariance data object
    iso_reac_list : list
        List of (isotope, reaction) tuples

    Returns
    -------
    tuple
        (cov_matrix, iso_reac_list_present) - Covariance matrix and list of isotope-reaction pairs actually present,
        sorted by (isotope ID, reaction ID). The blocks of the matrix follow the order of this list.
    """

    if not isinstance(cov_data, NDCovariances):
        raise TypeError(f"cov_data must be NDCovariances object. Got {type(cov_data)}")

    # Extract data from NDCovariances object
    cov_dataf = cov_data.cov_dataf
    iso_reac_cov = cov_data.iso_reac_list
    group_nb = cov_data.group_nb

    iso_cov = [iso for iso, reac in iso_reac_cov]

    # ----- Loop over col_idx and line_idx coordinates (iso-reac_Horizontal and iso-reac_Vertical) and insert a submatrix (or its transpose) if the input covariance matrix contains values for this iso-reac pair

    cov_inter_iso = set(
        (row.ISO_H, row.ISO_V)
        for row in cov_dataf.loc[
            cov_dataf["ISO_H"] != cov_dataf["ISO_V"], ["ISO_H", "ISO_V"]
        ].itertuples(index=False)
    )

    # Create new submatrices for versatile isotopes (e.g., H-poly / 1901) and isotopes not present but associated with their natural isotope

    new_rows_list = []
    naturalized_iso, rebased_iso = [], []
    for iso in list(set([iso for iso, reac in iso_reac_list])):
        # Handle isotopes not present in the matrix, if their natural isotope is present
        natural_idx = int(iso / 1000) * 1000
        if iso not in iso_cov and natural_idx in iso_cov:

            mask_natural = (cov_dataf["ISO_H"] == natural_idx) | (
                cov_dataf["ISO_V"] == natural_idx
            )
            rows_to_add = cov_dataf.loc[mask_natural].copy()

            rows_to_add.loc[rows_to_add["ISO_H"] == natural_idx, "ISO_H"] = iso
            rows_to_add.loc[rows_to_add["ISO_V"] == natural_idx, "ISO_V"] = iso

            new_rows_list.append(rows_to_add)

            naturalized_iso.append((iso, natural_idx))

        # Handle unconventional isotopes (e.g., H-poly / 1901) if their standard isotope (e.g., H-1 / 1001) is present
        rebased_idx = int(iso / 1000) * 1000 + int(str(iso)[-2:])
        if iso not in iso_cov and rebased_idx in iso_cov:

            mask_rebased = (cov_dataf["ISO_H"] == rebased_idx) | (
                cov_dataf["ISO_V"] == rebased_idx
            )
            rows_to_add = cov_dataf.loc[mask_rebased].copy()

            rows_to_add.loc[rows_to_add["ISO_H"] == rebased_idx, "ISO_H"] = iso
            rows_to_add.loc[rows_to_add["ISO_V"] == rebased_idx, "ISO_V"] = iso

            new_rows_list.append(rows_to_add)

            rebased_iso.append((iso, rebased_idx))

    if len(naturalized_iso) > 0:
        warn(
            f"The isotopes {', '.join([str(iso) for iso, _ in naturalized_iso])} are not present in the var-covar matrix file. They will be replaced by their natural isotopes for the construction of the covariance matrix (being {', '.join([str(natural_idx) for _, natural_idx in naturalized_iso])}).",
            bypass_verbose=True,
        )
    if len(rebased_iso) > 0:
        warn(
            f"The unconventional isotopes {', '.join([str(iso) for iso, _ in rebased_iso])} are not present in the var-covar matrix file. They will be replaced by their base isotopes for the construction of the covariance matrix (being {', '.join([str(rebased_idx) for _, rebased_idx in rebased_iso])}).",
            bypass_verbose=True,
        )

    if new_rows_list:
        cov_dataf = pd.concat([cov_dataf] + new_rows_list, ignore_index=True)

    # Recompute iso_reac_list of covariance data to include rebased and natural isotopes
    iso_reac_cov = set(zip(cov_dataf["ISO_H"].tolist(), cov_dataf["REAC_H"].tolist()))
    iso_reac_cov |= set(zip(cov_dataf["ISO_V"].tolist(), cov_dataf["REAC_V"].tolist()))

    iso_reac_inter = sorted(set(iso_reac_cov) & set(iso_reac_list))
    if len(iso_reac_inter) == 0:
        raise EmptyParsingError(f"No iso-reac found for var-covar matrix construction\n\
        Iso-reac searched for the construction : {iso_reac_list}")

    iso_reac_notfound = list(set(iso_reac_list) - set(iso_reac_inter))
    iso_reac_notfound = [
        convert_iso_id_to_string(iso) + " " + str(reac)
        for iso, reac in iso_reac_notfound
    ]
    if len(iso_reac_notfound) > 0:
        warn(
            f"The following iso-reac are not present in the var-covar matrix file - they are ignored for the construction of the covariance matrix : \n{list(iso_reac_notfound)}",
            bypass_verbose=True,
        )

    cov_dim = len(iso_reac_inter) * group_nb

    # Pre-index covariance blocks once to avoid repeated DataFrame filtering in the nested loops.
    cov_block_lookup = {
        (row.ISO_H, row.REAC_H, row.ISO_V, row.REAC_V): row.COV
        for row in cov_dataf[["ISO_H", "REAC_H", "ISO_V", "REAC_V", "COV"]].itertuples(
            index=False
        )
    }

    # The blocks are gathered in COO format and the matrix is assembled once (CSR)
    block_rows, block_cols = np.indices((group_nb, group_nb))
    block_rows, block_cols = block_rows.ravel(), block_cols.ravel()
    rows, cols, values = [], [], []

    for col_idx, (iso_H, reac_H) in enumerate(iso_reac_inter):
        for line_idx, (iso_V, reac_V) in enumerate(iso_reac_inter):

            # ----- If the horizontal and vertical isotopes are not part of the present inter-isotope covariances, skip
            if (
                iso_H != iso_V
                and (iso_H, iso_V) not in cov_inter_iso
                and (iso_V, iso_H) not in cov_inter_iso
            ):
                continue

            cov_block = cov_block_lookup.get((iso_H, reac_H, iso_V, reac_V))
            if cov_block is not None:
                cov_block = np.asarray(cov_block, dtype=float)
            else:
                cov_block = cov_block_lookup.get((iso_V, reac_V, iso_H, reac_H))
                if cov_block is None:
                    continue
                cov_block = np.asarray(cov_block, dtype=float).T

            rows.append(line_idx * group_nb + block_rows)
            cols.append(col_idx * group_nb + block_cols)
            values.append(cov_block.ravel())

    if values:
        cov_mat = coo_matrix(
            (np.concatenate(values), (np.concatenate(rows), np.concatenate(cols))),
            shape=(cov_dim, cov_dim),
        ).tocsr()
        cov_mat.eliminate_zeros()
    else:
        cov_mat = csr_matrix((cov_dim, cov_dim), dtype=float)

    return cov_mat, iso_reac_inter


def get_common_iso_reac_list(
    cases_list: list,
    iso_reac_list: list = None,
    reac_list: list = None,
    iso_list: list = None,
    exclude_iso: list = None,
    exclude_reac: list = None,
    operation="union",
):
    """Build the (isotope, reaction) list used to align sensitivity vectors and covariance matrices.

    The list is the union (default), the intersection or the list of the first case of the
    (isotope, reaction) pairs of the cases, filtered by the optional arguments. By default, every
    reaction registered in ``reac_trad`` except TOTAL (1) is kept; the pairs whose reaction is not
    registered are ignored with a warning (see ``register_reaction``).

    Returns
    -------
    list of tuple
        (isotope ID, reaction ID) pairs, **sorted** by isotope ID then reaction ID, whatever the
        order of the cases or of the given ``iso_reac_list``. The vectors and matrices built by
        CALINS follow the order of this list.
    """
    default_reac_list = [int(x) for x in reac_trad.keys() if x != "1"]

    def to_iso_id(iso):
        if isinstance(iso, (int, np.integer)):
            return int(iso)
        return convert_iso_string_to_id(iso)

    def to_reac_id(reac):
        if isinstance(reac, (int, np.integer)):
            return int(reac)
        if str(reac).upper() not in reac_trad_inv:
            raise UserInputError(f"The reaction '{reac}' is not recognized.")
        return int(reac_trad_inv[str(reac).upper()])

    # Work on copies: the caller's lists must not be modified
    default_reacs = reac_list == None
    if default_reacs:
        reac_list = default_reac_list
    else:
        reac_list = [to_reac_id(reac) for reac in reac_list]
    if iso_list != None:
        iso_list = [to_iso_id(iso) for iso in iso_list]
    if exclude_iso != None:
        exclude_iso = [to_iso_id(iso) for iso in exclude_iso]
    if exclude_reac != None:
        exclude_reac = [to_reac_id(reac) for reac in exclude_reac]
    if iso_reac_list != None:
        for i, (iso, reac) in enumerate(iso_reac_list):
            if not isinstance(iso, int):
                raise UserInputError(f"The isotope '{iso}' should be an integer.")
            if not isinstance(reac, int):
                raise UserInputError(f"The reaction '{reac}' should be an integer.")

    iso_reac_lists = [sensi_case.iso_reac_list for sensi_case in cases_list]

    if len(cases_list) == 1:
        common_list = cases_list[0].iso_reac_list
    elif operation == "intersection":
        common_list = list(set(iso_reac_lists[0]).intersection(*iso_reac_lists))
    elif operation == "union":
        common_list = list(set(iso_reac_lists[0]).union(*iso_reac_lists))
    elif operation == "first":
        common_list = set(iso_reac_lists[0])
    else:
        raise ValueError(
            "The 'operation' argument can only be 'intersection' or 'union' or 'first'"
        )

    common_list = sorted(common_list)

    if default_reacs:
        unregistered = sorted(
            {reac for _, reac in common_list if str(reac) not in reac_trad}
        )
        if unregistered:
            warn(
                f"The reactions {unregistered} present in the sensitivities of the cases are not registered in calins.reac_trad: they are ignored. Register them with calins.register_reaction(reac_id, name), or give them explicitly in 'reac_list'.",
                bypass_verbose=True,
            )

    common_list = [(iso, reac) for (iso, reac) in common_list if reac in reac_list]

    if iso_reac_list != None:
        common_set = set(common_list)
        common_list = sorted({(iso, reac) for iso, reac in iso_reac_list} & common_set)

        no_contrib = [
            (iso, reac)
            for (iso, reac) in iso_reac_list
            if (iso, reac) not in common_set
        ]
        no_contrib = [
            convert_iso_id_to_string(iso) + " " + str(reac) for iso, reac in no_contrib
        ]
        if len(no_contrib) > 0:
            warn(
                f"The following iso-reac from the given list 'iso_reac_list' have no contribution in the sensitivities vectors and are thus ignored :  \n{list(set(no_contrib))}"
            )

    if iso_list != None:
        common_list = [(iso, reac) for (iso, reac) in common_list if iso in iso_list]
    if exclude_iso != None:
        common_list = [
            (iso, reac) for (iso, reac) in common_list if iso not in exclude_iso
        ]
    if exclude_reac != None:
        common_list = [
            (iso, reac) for (iso, reac) in common_list if reac not in exclude_reac
        ]

    if len(common_list) == 0:
        raise EmptyParsingError(
            f"The iso-reac list in common between the sensitivities vectors is empty \n\
        Cases : {[case.casename for case in cases_list]} {reac_list}"
        )

    return common_list


def make_sensi_vectors(
    cases_list: list,
    iso_reac_list: list = None,
    reac_list: list = None,
    iso_list: list = None,
    exclude_iso: list = None,
    exclude_reac: list = None,
    operation="union",
):
    """Build the sensitivity vectors of the cases on their common (isotope, reaction) list.

    Returns
    -------
    tuple
        (sensi_vecs, iso_reac_list) - one vector per case, aligned on ``iso_reac_list`` (sorted
        by isotope ID then reaction ID, see ``get_common_iso_reac_list``).
    """
    common_list = get_common_iso_reac_list(**locals())

    return align_sensi_vectors(cases_list, common_list), common_list


def align_sensi_vectors(cases_list: list, iso_reac_list: list):
    """Build the sensitivity vectors of the cases on exactly the given (isotope, reaction) list.

    The list is used as is (no filtering, no reordering), which allows aligning sensitivity
    vectors on an existing covariance matrix or adjustment vector (e.g. those of an
    ``Assimilation``). Zero sensitivities are inserted for the pairs absent from a case (warning).

    Parameters
    ----------
    cases_list : list of Case
        Cases whose sensitivity vectors are built (same number of energy groups).
    iso_reac_list : list of tuple
        (isotope ID, reaction ID) pairs giving the order of the blocks of the vectors.

    Returns
    -------
    list of np.ndarray
        One vector of size ``len(iso_reac_list) * group_nb`` per case.
    """
    # Check dimensions :
    group_nb = None
    for case_i in cases_list:
        if group_nb == None:
            group_nb = case_i.group_nb

        if case_i.group_nb != group_nb:
            raise DimError(
                f"The energy groups number of your sensitivities is not consistent between your case 1 {cases_list[0].casename} ({cases_list[0].group_nb} groups number), and your case 2 {case_i.casename} ({case_i.group_nb} groups number)"
            )

    # ----- Construction of sensitivity vectors by following the iso-reac list
    sensi_vecs_output = []
    for sensi_case in cases_list:
        group_nb = sensi_case.group_nb
        sensi_col = sensi_case.sensitivities["SENSI"]
        sensi_vec = np.zeros(len(iso_reac_list) * group_nb)
        iso_reac_notfound = []

        for k, pair in enumerate(iso_reac_list):
            pos = sensi_case._row_position(*pair)
            if pos is not None:
                sensi_vec[k * group_nb : (k + 1) * group_nb] = sensi_col.iat[pos]
            else:
                iso_reac_notfound.append(pair)

        iso_reac_notfound = [
            convert_iso_id_to_string(iso) + " " + str(reac)
            for iso, reac in iso_reac_notfound
        ]
        if len(iso_reac_notfound) > 0:
            warn(
                f"No sensitivity data found for the following isotopes-reactions in the case {sensi_case.casename} - zeros were inserted for the vector construction : \n{list(set(iso_reac_notfound))}"
            )

        sensi_vecs_output.append(sensi_vec)

    return sensi_vecs_output


def make_sensi_vectors_and_cov_matrix(
    cases_list: list,
    cov_data,
    iso_reac_list: list = None,
    reac_list=None,
    iso_list: list = None,
    exclude_iso: list = None,
    exclude_reac: list = None,
    operation="union",
):
    """Make sensitivity vectors and covariance matrix.

    Parameters
    ----------
    cases_list : list
        List of Case objects or paths
    cov_data : NDCovariances
        Covariance data object
    iso_reac_list : list of tuples (int ISO, int REAC), optional
        List of (isotope, reaction) tuples to consider
    reac_list : list of int or str, optional
        List of reaction IDs to consider
    iso_list : list of int or str, optional
        List of isotope IDs to consider
    exclude_iso : list of int or str, optional
        List of isotope IDs to exclude
    operation : str
        'union' or 'intersection'

    Returns
    -------
    tuple
        (sensi_vecs, cov_mat, iso_reac_list) - the vectors and the blocks of the matrix follow
        ``iso_reac_list`` (pairs present in the covariance data, sorted by isotope ID then reaction ID).
    """

    common_list = get_common_iso_reac_list(
        cases_list=cases_list,
        iso_reac_list=iso_reac_list,
        reac_list=reac_list,
        iso_list=iso_list,
        exclude_iso=exclude_iso,
        exclude_reac=exclude_reac,
        operation=operation,
    )

    cov_mat, iso_reac_list_present = make_cov_matrix(
        cov_data=cov_data, iso_reac_list=common_list
    )

    sensi_vecs_output = align_sensi_vectors(cases_list, iso_reac_list_present)

    return sensi_vecs_output, cov_mat, iso_reac_list_present


def check_dimmensions(casename, sensi_vec, cov_mat, iso_reac_list):

    if len(sensi_vec) != np.shape(cov_mat)[0]:
        raise DimError(
            f"The energy group number of your application case is not equal to the covariance matrix group number - Check your sdf file {casename}, and you covariance file\n\
            DIMENSIONS : Cov Mat {np.shape(cov_mat)} (should be square matrix) | Application Case Vec {len(sensi_vec)}\n\
            GROUP NB : Cov Mat {int(np.shape(cov_mat)[0]/len(iso_reac_list))} (should be square matrix) | Application Case Vec {int(len(sensi_vec)/len(iso_reac_list))}"
        )


def check_correspondences(sensi_vec, cov_mat, iso_reac_list, group_nb):

    dikt = {
        "iso-reac": list(iso_reac_list),
        "sensi-integral-abs": [
            np.sum(np.abs(sensi_vec[i * group_nb : (i + 1) * group_nb]))
            for i in range(len(iso_reac_list))
        ],
        "cov-integral": [
            np.sum(
                cov_mat[
                    i * group_nb : (i + 1) * group_nb, i * group_nb : (i + 1) * group_nb
                ]
            )
            for i in range(len(iso_reac_list))
        ],
    }
    df = pd.DataFrame(dikt)
    df = df.sort_values(
        by="sensi-integral-abs", ascending=False, key=lambda col: abs(col)
    )

    nb_iso_reac_check = 100
    i = 0
    while i < nb_iso_reac_check and i < len(df):
        if df.iloc[i, 2] == 0.0:
            reac_name = reac_trad.get(str(df.iloc[i, 0][1]), f"REAC_{df.iloc[i, 0][1]}")
            warn(
                f"The isotope-reaction {convert_iso_id_to_string(df.iloc[i, 0][0])} - {reac_name} doesn't have data inside the covariances matrix you selected ; it is the {i+1}-th isotope-reaction with the highest absolute integral sensitivity.",
                bypass_verbose=True,
            )

        i += 1
