# Installation

## Prerequisites

- **Python**: Version 3.9 or higher
- **Operating System**: Windows, macOS, or Linux
- **Dependencies**: Listed in `requirements.txt` (automatically installed)
  - numpy ≥ 1.24.2
  - pandas ≥ 2.0.0
  - plotly ≥ 5.14.0
  - matplotlib ≥ 3.8.3
  - tabulate ≥ 0.9.0
  - scipy ≥ 1.13.0

## Installing CALINS

### Method 1: From PyPI (Recommended)

CALINS is available on the Python Package Index:

```bash
pip install calins
```

### Method 2: From GitHub (Development Version)

1. **Clone or download the repository**:
   ```bash
   git clone https://github.com/ASNR-fr/CALINS.git
   cd CALINS
   ```

2. **Install the package**:
   ```bash
   pip install .
   ```

### Method 3: From ZIP Archive

If you have downloaded a compressed archive:

```bash
pip install calins-archive.zip
```

### Method 4: Development Installation

For development or contributing, install in editable mode with the development tools (pytest, ruff, black, pre-commit):

```bash
pip install -e .[dev]
```

Optional extras: `xlsx` (Excel import/export of covariances), `export` (static image export with kaleido), `docs` (MkDocs documentation), e.g. `pip install .[xlsx,export]`.

## Verification

Verify that CALINS is installed correctly:

```python
import calins as cl
print(cl.__version__)  # version derived from the git tags (e.g. 1.0.0b0)
```

You can also check for auto-completion in your Python IDE/environment to confirm the installation.