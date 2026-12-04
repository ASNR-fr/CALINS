"""HTML primitives shared by the CALINS reports (template, tabs, tables, tooltips)."""

import os
import re
from functools import lru_cache

import plotly.offline as po

from ..config import config
from ..constants import DATA_DIR
from ..version import __version__

__all__ = [
    "block_margin",
    "pkg_fullname",
    "html_setup",
    "create_html_tabs",
    "create_html_tip",
    "apply_interactive_report_layout",
    "create_html_table",
    "offline_control",
]


DATA_HTML_MODEL = os.path.join(DATA_DIR, "html.model")
LOGO_PATH = os.path.join(DATA_DIR, "Logo.PNG")

block_margin = 20

pkg_fullname = f"calins v. {__version__}"

HTML_intro, HTML_tab, HTML_end = [], [], []


def html_setup():

    with open(DATA_HTML_MODEL, encoding="utf-8") as f:
        lines = f.readlines()
    global HTML_intro
    global HTML_tab
    global HTML_end
    HTML_intro, HTML_tab, HTML_end = [], [], []
    idx = 0
    for line in lines:
        if re.search("@", line):
            idx += 1
            continue
        if idx == 1:
            HTML_intro.append(line)
        elif idx == 2:
            HTML_tab.append(line)
        elif idx == 3:
            HTML_end.append(line)


def create_html_tabs(names: list = []):

    txt = HTML_tab[0]
    for name in names:
        txt += HTML_tab[1].replace("$$Name", name)
    txt += HTML_tab[2]

    return txt


def create_html_tip(txt):
    """Return a small '?' icon with a hover tooltip."""
    safe = txt.replace("'", "&#39;").replace('"', "&quot;")
    return f'<span class="tip">?<span class="tiptext">{safe}</span></span>'


def apply_interactive_report_layout(fig, **overrides):
    """Apply the standard layout for a Plotly figure embedded in a CALINS HTML report."""
    layout = {
        "height": 500,
        "width": 1200,
        "font_size": 14,
        "font_family": "Times New Roman",
        "template": "plotly_white",
        "paper_bgcolor": "rgba(255, 255, 255, 0.8)",
        "xaxis_showgrid": True,
        "xaxis_gridcolor": "lightgrey",
        "xaxis_minor": dict(showgrid=True, gridcolor="#f0f0f0"),
        "yaxis_showgrid": True,
        "yaxis_gridcolor": "lightgrey",
        "legend": dict(bordercolor="black", borderwidth=1, font=dict(size=11)),
    }
    layout.update(overrides)
    fig.update_layout(layout)
    return fig


def create_html_table(
    headers=None,
    lines=None,
    color_per_lines=None,
    table_attrs=None,
    header_style=None,
    centered=True,
):
    if color_per_lines is None:
        color_per_lines = ["white" for i in range(len(lines[0]))]

    table = ""
    if centered:
        table += "<h1> </h1>"
        table += '<div style="display: flex; align-items: center; justify-content: center;">\n'

    if table_attrs is None:
        table += '<table style="font-size:14px;" border="0" bordercolor="#363636" bgcolor="#e9d4c9">\n'
    else:
        table += f"<table {table_attrs}>\n"

    # Create the table's column headers
    if headers:
        if header_style:
            table += f"  <tr style='{header_style}'>\n"
        else:
            table += "  <tr>\n"
        for column in headers:
            table += f"    <th>{column}</th>\n"
        table += "  </tr>\n"

    # Create the table's row data
    for r in range(len(lines[0])):
        table += "  <tr>\n"
        for c in range(len(lines)):
            table += f'    <td bgcolor="{color_per_lines[r]}">{lines[c][r]}</td>\n'
        table += "  </tr>\n"

    table += "</table>"
    if centered:
        table += "</div>"
        table += "<h1> </h1>"

    return table


@lru_cache(maxsize=1)
def _offline_html_intro():
    plotly_js = (
        "<script type='text/javascript'>\n" + po.get_plotlyjs() + "\n</script>\n"
    )
    return tuple(line + plotly_js if "<head>" in line else line for line in HTML_intro)


def offline_control():
    """Return ``(html_intro, include_plotlyjs)`` according to ``calins.config.offline_export``.

    In offline mode plotly.js is embedded once in the HTML header and the figures are exported
    without it; otherwise the figures load plotly.js from the CDN.
    """
    if config.offline_export:
        return list(_offline_html_intro()), False
    return list(HTML_intro), "cdn"


html_setup()
