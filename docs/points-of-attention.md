# Points of Attention

⚠️ **Important Considerations** (read this section along with the [Theory](theory/introduction.md) chapter and examples in `USER_EXAMPLES.ipynb`)

## Special Isotope Handling

- **Bounded isotopes**: Some isotopes in sensitivity files are not present in variance-covariance matrices. TSURFER (SCALE) uses data from the closest isotope, and CALINS detects these cases when the hundreds digit of the ID is ≥ 3:
  - `be-9 bounded` (ID=4309 or 4509) → associated with covariances of `be-9` (ID=4009)
  - `h-1 bounded` (ID=1901 or 1801) → associated with covariances of `h-1` (ID=1001)

- **Natural isotopes**: Isotopes with 'natural' evaluated forms:
  - `c-12 bounded` (ID=6312) → associated with covariances of `c-0` (ID=6000)

## Reaction ID Considerations

- **CAPTURE vs N,GAMMA**: Some covariance matrices have data for CAPTURE reaction (ID=101), others for N,GAMMA reaction (ID=102), which are very close. Be careful when associating these reactions.

- **MCNP negative IDs**: SDF files from MCNP calculations can contain reactions with negative IDs:
  - CALINS associates reaction `-2` to reaction `101` if the `mcnp=True` flag is enabled when creating the Case object
  - Other negative reactions are not registered: they are ignored with a warning (see below)

- **Unregistered reactions**: CALINS only reads the reactions listed in `cl.reac_trad` (ID → name, e.g. `cl.reac_trad["18"] == "FISSION"`). The profiles (SDF) or covariance blocks (COVERX text) of other reaction IDs are **not** read, and a warning lists the ignored IDs. Likewise, `get_common_iso_reac_list` (used by every calculation) warns when a case contains reaction IDs that are not registered. To take such a reaction into account, register it at the beginning of the script, **before** reading the files:

  ```python
  import calins as cl

  cl.register_reaction(999, "MY_REAC")      # name stored in upper case
  case = cl.Case(sdf_path="case.sdf")       # the profiles of reaction 999 are now read
  unc = cl.calcul_uncertainty(case, cov_data, reac_list=["MY_REAC", "FISSION"])
  ```

  The registration only lasts for the current Python session. Registering an ID or a name that is already used for another reaction raises a `UserInputError`, unless `overwrite=True` is given. The COMAC and GENDF readers use their own format-specific reaction tables and are not affected.

## Isotope-Reaction Order

All the isotope-reaction lists built by CALINS (`get_common_iso_reac_list`, `make_sensi_vectors_and_cov_matrix`, `NDCovariances.iso_reac_list`, `Assimilation.iso_reac_list`, `Uncertainty.iso_reac_list`, ...) are **sorted** by isotope ID, then reaction ID, whatever the order of the cases or of the user filters. Sensitivity vectors and covariance matrices built by CALINS always follow the same list. If you build vectors yourself to use them with a matrix computed by CALINS (e.g. `Assimilation.cov_mat_post` or `Assimilation.delta_mu`), use `cl.align_sensi_vectors(cases, assim.iso_reac_list)` to get vectors in the same order.

## Migration from CALINS < 1.0

- The package follows a `src/` layout and is split into sub-packages (`calins.io`, `calins.core`, `calins.analysis`, `calins.assimilation`, `calins.plotting`, `calins.reporting`). The public API is unchanged (`import calins as cl`); the former modules `calins.src.*` still work but emit a `DeprecationWarning`.
- Options are set through `cl.config` (`verbose`, `offline_export`, `log_dir`, `max_log_files`).
- The covariance DataFrame column `STD` is renamed `COV`, and the energy bins are no longer stored in a pseudo-row `(0, 0, 0, 0)` of the DataFrame (use `NDCovariances.e_bins`). Excel files written by older versions are still readable.
- The covariance matrix built by `make_cov_matrix` is a sparse `scipy.sparse.csr_matrix` (use `.toarray()` for a dense array).
- The detailed results of the similarity indices (`return_iso_reac_list`, `return_partial`, `return_decomposition`) and the `USL_*` attributes of `Assimilation` are `dict` subclasses (`SimilarityResult`, `USLResult`): existing code using keys keeps working, and the keys are also readable as attributes.
- `Assimilation(..., auto_run=False)` defers the computation to `Assimilation.run()`.
- The package data (energy grids, isotope/reaction identifiers, HTML template) are in `calins/data/`.

## Sensitivity Profile Occurrences

When an SDF file has multiple sensitivity profiles for the same isotope-reaction pair (same IDs), TSURFER (SCALE) parses profiles differently. CALINS provides three rules:
- `occurrences_rule='first'`: Use the first occurrence as the sensitivity profile
- `occurrences_rule='sum'` (default): Sum all occurrences for the profile
- `occurrences_rule='last'`: Use the last occurrence