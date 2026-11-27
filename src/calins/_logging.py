"""CALINS logging, built on the standard :mod:`logging` module.

Every message goes to the ``calins`` logger, which has two handlers:

* a file handler writing ``<config.log_dir>/CALINS_<YYYY-MM-DD>.log`` (always active);
* a terminal handler printing ``[CALINS] ...`` when ``config.verbose`` is ``True``
  (or when the message bypasses the verbosity).

Additional handlers can be attached by the user with ``logging.getLogger("calins")``.
"""

import inspect
import logging
import os
import re
import sys
import time
from functools import wraps

from .config import config
from .version import __version__

__all__ = ["logger", "log_exec", "warn", "write_and_print", "write_in_log"]

LOGGER_NAME = "calins"

logger = logging.getLogger(LOGGER_NAME)
logger.setLevel(logging.INFO)
logger.propagate = False

_session_started = False
_prepared_log_dir = None


def _prefix(record):
    return "" if record.levelno == logging.INFO else f"{record.levelname} : "


class _FileFormatter(logging.Formatter):
    def format(self, record):
        return f"{time.strftime('%H:%M:%S', time.localtime(record.created))} - {_prefix(record)}{record.getMessage()}"


class _TerminalFormatter(logging.Formatter):
    def format(self, record):
        return f"[CALINS] {_prefix(record)}{record.getMessage()}"


def _prepare_log_dir():
    """Create the log directory and remove the oldest log files (once per directory)."""
    global _prepared_log_dir

    log_dir = config.resolved_log_dir
    if _prepared_log_dir == log_dir and os.path.isdir(log_dir):
        return log_dir
    os.makedirs(log_dir, exist_ok=True)
    _prepared_log_dir = log_dir

    log_files = [
        os.path.join(root, file)
        for root, _dirs, files in os.walk(log_dir)
        for file in files
        if file.endswith(".log")
    ]
    if len(log_files) > config.max_log_files:
        write_and_print(
            f"Log directory {log_dir} contains too many files ({len(log_files)} > max log file nb ({config.max_log_files})), removing oldest log files.",
            "WARNING",
        )
        log_files.sort(key=os.path.getctime)
        for path in log_files[: len(log_files) - config.max_log_files]:
            os.remove(path)
    return log_dir


class _DailyFileHandler(logging.Handler):
    """Append the records to ``<config.log_dir>/CALINS_<date>.log``.

    The directory is resolved at each record so that ``config.log_dir`` can be changed at any time.
    """

    def emit(self, record):
        try:
            path = os.path.join(
                _prepare_log_dir(), f"CALINS_{time.strftime('%Y-%m-%d')}.log"
            )
            with open(path, "a", encoding="utf-8") as f:
                f.write(self.format(record) + "\n")
        except Exception:
            self.handleError(record)


class _TerminalHandler(logging.Handler):
    """Print the records on the current ``sys.stdout``, without failing on a legacy terminal encoding."""

    def filter(self, record):
        if getattr(record, "calins_file_only", False):
            return False
        return config.verbose or getattr(record, "calins_bypass_verbose", False)

    def emit(self, record):
        message = self.format(record)
        try:
            print(message)
        except UnicodeEncodeError:
            encoding = sys.stdout.encoding or "utf-8"
            print(message.encode(encoding, errors="backslashreplace").decode(encoding))
        except Exception:
            self.handleError(record)


if not any(isinstance(h, _DailyFileHandler) for h in logger.handlers):
    _file_handler = _DailyFileHandler()
    _file_handler.setFormatter(_FileFormatter())
    logger.addHandler(_file_handler)
    _terminal_handler = _TerminalHandler()
    _terminal_handler.setFormatter(_TerminalFormatter())
    logger.addHandler(_terminal_handler)


_LEVELS = {
    None: logging.INFO,
    "INFO": logging.INFO,
    "WARNING": logging.WARNING,
    "ERROR": logging.ERROR,
}


def _big_header():
    len_header = 90
    first_line = f"{len_header * '_'}" + "\n" + f"|{(len_header - 2) * ' '}|"
    end_line = f"|{(len_header - 2) * '_'}|"
    info_str = f"(package : calins v. {__version__}) - python session"
    return (
        "\n"
        + first_line
        + "\n"
        + "CALINS".center(len_header)
        + "\n"
        + info_str.center(len_header)
        + "\n"
        + end_line
        + "\n"
    )


def ensure_session():
    """Write the session header once per Python session."""
    global _session_started

    if not _session_started:
        _session_started = True
        logger.info(_big_header(), extra={"calins_bypass_verbose": True})


def write_and_print(msg, type=None, bypass_verbose=False):
    """Write a message in the log file and print it in the terminal (if ``config.verbose``)."""
    ensure_session()
    logger.log(
        _LEVELS.get(type, logging.INFO),
        msg,
        extra={"calins_bypass_verbose": bypass_verbose},
    )


def write_in_log(msg, type=None):
    """Write a message in the log file only."""
    ensure_session()
    logger.log(_LEVELS.get(type, logging.INFO), msg, extra={"calins_file_only": True})


def warn(msg, bypass_verbose=False):
    write_and_print(msg, "WARNING", bypass_verbose=bypass_verbose)


_PATH_OR_CASE = re.compile("path|case")
_DETAILED_ARGS = re.compile("iso|reac|threshold|normalize|integrate|energy")
_RETURN_EXCEPTIONS = ("USL", "plot")


def _format_args(signature, args, kwargs, tab_str):
    arg_str = ""
    for key, val in signature.bind(*args, **kwargs).arguments.items():
        if _PATH_OR_CASE.search(key) and isinstance(val, str):
            arg_str += f"\n{11 * ' '}{tab_str}    {key}={val}"
        elif "case" in key and val.__class__.__name__ == "Case":
            arg_str += f"\n{11 * ' '}{tab_str}    {key}=(Case){val.sdf_path}"
        elif _DETAILED_ARGS.search(key):
            arg_str += f"\n{11 * ' '}{tab_str}    {key}={val}"
    return arg_str


def log_exec():
    """Decorator logging the call (and the main arguments) of a CALINS function or method."""

    def log_exec_deco(func):
        signature = inspect.signature(func)
        is_method = "." in func.__qualname__ and "<locals>" not in func.__qualname__
        is_init = func.__name__ == "__init__"
        is_calcul = "calcul" in func.__name__ and not any(
            exc in func.__name__ for exc in _RETURN_EXCEPTIONS
        )

        @wraps(func)
        def log_exec_wrapper(*args, **kwargs):
            caller = sys._getframe(1).f_code.co_name

            if is_method and args:
                tab_str = "" if is_init else 2 * "    "
                parent_str = f"{tab_str}{type(args[0]).__name__} - "
            else:
                tab_str = ""
                parent_str = ""

            if "calcul_bias" not in caller:
                write_and_print(
                    f"{parent_str}{func.__name__}: {_format_args(signature, args, kwargs, tab_str)}"
                )

            ret = func(*args, **kwargs)

            if is_calcul and "calcul" not in caller:
                shown = (
                    ret.value if type(ret).__name__ in ("Uncertainty", "Bias") else ret
                )
                write_and_print(f"{tab_str}    -> {shown}")

            return ret

        return log_exec_wrapper

    return log_exec_deco
