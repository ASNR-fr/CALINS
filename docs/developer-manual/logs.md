# Developer Manual - Configuration and logs

## Configuration (calins.config)

The package-wide options are gathered in the `cl.config` object (formerly module-level variables such as *logs.VERBOSE*):

```python
import calins as cl

cl.config.verbose = False         # only warnings in the terminal (the log file is still written)
cl.config.offline_export = True   # embed plotly.js in the HTML reports (no internet access needed)
cl.config.log_dir = "my/log/dir"  # default: ~/.CALINS
cl.config.max_log_files = 9       # number of daily log files kept
```

## Logs (calins._logging)

These functions track user actions for verification purposes rather than developer debugging. They rely on the standard `logging` module (logger `calins`). Logs are written both to the terminal (unless `cl.config.verbose=False`, in which case only warnings are shown) and to a daily log file located in `cl.config.log_dir` (default *~/.CALINS/*). The log folder is prepared at the first message of the session (not at import), and the oldest files are deleted beyond `cl.config.max_log_files`.

The *log_exec* decorator allows tracking the execution of CALINS's main functions.