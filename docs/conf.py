"""Sphinx configuration of the rustjoy documentation (Read the Docs)."""

import importlib.metadata

project = "rustjoy"
author = "Nuclida"
copyright = "2026, Nuclida. NJOY2016: Triad National Security, LLC"
try:
    release = importlib.metadata.version("rustjoy")
except importlib.metadata.PackageNotFoundError:
    release = "0.8.0"
version = release

extensions = [
    "myst_parser",
    "sphinx.ext.autodoc",
    "sphinx.ext.viewcode",
]

source_suffix = {".md": "markdown", ".rst": "restructuredtext"}
exclude_patterns = ["_build", "*_PLAN.md", "VALIDATION.md", "PERFORMANCE.md", "requirements.txt", "reference/_names.md"]

myst_enable_extensions = ["colon_fence", "deflist", "dollarmath", "amsmath"]
myst_heading_anchors = 3

autodoc_member_order = "bysource"
autodoc_typehints = "description"
autodoc_typehints_format = "short"
autodoc_default_options = {"members": True, "undoc-members": False, "show-inheritance": False}
autodoc_class_signature = "separated"
python_use_unqualified_type_names = True

html_theme = "sphinx_rtd_theme"
html_title = f"rustjoy {release}"
html_static_path = ["_static"]
html_css_files = ["deck-and-python.css"]
html_theme_options = {
    "navigation_depth": 3,
    "collapse_navigation": False,
    "style_external_links": True,
}
html_context = {
    "display_github": True,
    "github_user": "nuclidahq",
    "github_repo": "rustjoy",
    "github_version": "main",
    "conf_py_path": "/docs/",
}


def _write_names(app):
    """Write reference/_names.md from rustjoy.names() (the lists in the
    package, so the page is always correct)."""
    import pathlib

    import rustjoy

    titles = {
        "neutron_groups": "Neutron group structures (GroupAverage groups)",
        "photon_groups": "Photon group structures (photon_groups, PhotonGroupAverage groups)",
        "kerma": "Partial kermas (Heating kerma)",
        "weights": "Weight functions (GroupAverage weight)",
    }
    out = []
    for key, names in rustjoy.names().items():
        out.append(f"## {titles.get(key, key)}\n")
        out.append(", ".join(f"`{n}`" for n in names) + "\n")
    path = pathlib.Path(app.srcdir) / "reference" / "_names.md"
    text = "\n".join(out)
    if not path.exists() or path.read_text() != text:
        path.write_text(text)


def setup(app):
    app.connect("builder-inited", _write_names)
