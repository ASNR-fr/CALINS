# Contributing

Contributions to CALINS are welcome! If you would like to contribute:

1. **Fork the repository** on GitHub
2. **Create a new branch** for your feature or bug fix
3. **Make your changes** with clear, descriptive commit messages
4. **Add tests** if applicable
5. **Ensure all tests pass** by running `pytest` (and `pre-commit run --all-files` for formatting/linting)
6. **Submit a pull request** with a clear description of your changes

For major changes, please open an issue first to discuss what you would like to change.

## Development Setup

For development, install in editable mode:

```bash
git clone https://github.com/ASNR-fr/CALINS.git
cd CALINS
pip install -e .[dev]
pre-commit install  # ruff + black at each commit
```

The package version is computed from the git tags by `setuptools-scm` (e.g. tag `v1.0.0b0`); there is no version file to update by hand. The continuous integration runs ruff and the tests on Python 3.9 to 3.13.