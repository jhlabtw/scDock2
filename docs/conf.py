# Configuration file for the Sphinx documentation builder.
# https://www.sphinx-doc.org/en/master/usage/configuration.html

project = "scDock2"
copyright = "2026, scDock2 contributors"
author = "scDock2 contributors"

extensions = [
    "myst_parser",
    "sphinx_rtd_theme",
    "sphinx_design",
    "sphinx_copybutton",
]

source_suffix = {
    ".md": "markdown",
    ".rst": "restructuredtext",
}

myst_enable_extensions = [
    "colon_fence",
]

# MyST needs the file's own header level made explicit for the very first
# heading of each page (index.md starts at h1), otherwise autosectionlabel
# and the sidebar TOC undercount depth by one on some pages.
myst_heading_anchors = 3

master_doc = "index"

exclude_patterns = ["_build", "Thumbs.db", ".DS_Store", "dev_notes"]

html_static_path = ["_static"]

html_theme = "sphinx_rtd_theme"
html_theme_options = {
    "collapse_navigation": False,
    "navigation_depth": 3,
}
