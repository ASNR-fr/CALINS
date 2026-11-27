"""Version of the installed CALINS package.

The version is derived from the git tags by ``setuptools-scm`` at build/install time
(file ``_version.py``, not versioned). It falls back on the installed distribution metadata,
then on ``"0+unknown"`` (e.g. source tree used without installation).
"""

__all__ = ["__version__"]

try:
    from ._version import version as __version__
except ImportError:  # pragma: no cover - depends on the installation mode
    try:
        from importlib.metadata import PackageNotFoundError, version

        __version__ = version("calins")
    except PackageNotFoundError:
        __version__ = "0+unknown"
