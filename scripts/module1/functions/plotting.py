"""Figure output shared by every stage: the PDF+PNG writer and the scanpy palette.

Split out of the single scdock_common.py on 2026-08-18. The file names mirror the
config-key prefixes (Output_png_dpi) and the stage layout of scDock's own
Essential_files/functions/, so a setting and the code it drives are found together.
"""

import os

from .config import CFG


PNG_DPI = 300      # 300 dpi is the usual print threshold, and the small figures
                   # (the elbow is 6.6 x 4.2 inches) need it to stay legible. This is the
                   # fallback only: Output_png_dpi overrides it through CFG.PNG_DPI, and a
                   # default argument would freeze the value at import time.


def savefig(fig, path, dpi=None, **kw):
    """Write `path`, and whenever it is a PDF write the same figure as a PNG beside it.

    Vector output is what belongs in a manuscript; a PNG is what pastes into a slide,
    a chat window or an HTML page. Every figure the pipeline produces ships as both,
    so neither use has to be served by converting the other after the fact.
    """
    kw.setdefault("bbox_inches", "tight")
    kw.pop("dpi", None)                     # dpi only affects raster output
    dpi = getattr(CFG, "PNG_DPI", PNG_DPI) if dpi is None else dpi
    fig.savefig(path, dpi=dpi, **kw)
    root, ext = os.path.splitext(path)
    if ext.lower() == ".pdf":
        fig.savefig(root + ".png", dpi=dpi, **kw)


def _scanpy_palette(n):
    """The colours scanpy would give n categories, so the QC violins and the UMAP agree.

    Sample 12 is the same colour in qc_violin_preQC.png and umap_samples.png, which is the
    point: the two figures are read side by side. Mirrors the ladder in scanpy's
    _set_default_colors_for_categorical_obs.
    """
    from scanpy.plotting import palettes
    for limit, pal in ((20, palettes.default_20), (28, palettes.default_28),
                       (len(palettes.default_102), palettes.default_102)):
        if n <= limit:
            return list(pal[:n])
    return ["#777777"] * n
