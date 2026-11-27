"""Runtime configuration of CALINS.

All the package-wide options are gathered in the :data:`config` singleton::

    import calins as cl

    cl.config.verbose = False          # silence the terminal output (log file still written)
    cl.config.offline_export = True    # embed plotly.js in the HTML reports
    cl.config.log_dir = "my/log/dir"   # default: ~/.CALINS
"""

import os

__all__ = ["Config", "config"]


def default_log_dir():
    """Default log directory: ``~/.CALINS``."""
    return os.path.join(os.path.expanduser("~"), ".CALINS")


class Config:
    """Package-wide options.

    Attributes
    ----------
    verbose : bool
        Print the CALINS messages in the terminal. The log file is always written. Default ``True``.
    offline_export : bool
        Embed plotly.js in the exported HTML reports (usable without internet access, bigger files).
        Default ``False`` (plotly.js loaded from a CDN).
    log_dir : str or None
        Directory of the daily log files. ``None`` means ``~/.CALINS``.
    max_log_files : int
        Maximum number of ``.log`` files kept in ``log_dir`` (the oldest ones are removed). Default 9.
    """

    def __init__(self):
        self.verbose = True
        self.offline_export = False
        self.log_dir = None
        self.max_log_files = 9

    @property
    def resolved_log_dir(self):
        """Log directory actually used (``log_dir`` or the default ``~/.CALINS``)."""
        return self.log_dir if self.log_dir is not None else default_log_dir()

    def __repr__(self):
        return (
            f"Config(verbose={self.verbose!r}, offline_export={self.offline_export!r}, "
            f"log_dir={self.log_dir!r}, max_log_files={self.max_log_files!r})"
        )


config = Config()
