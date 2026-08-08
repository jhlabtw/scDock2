"""module0 — fastq quantification (kb-python) + single-cell preprocessing.

Placeholder package name (`module0_xxx`); rename to something like
`module0_preprocess` once the module is finalized. Re-export the public
entry point here so `pipeline.py` doesn't need to know the internal
file layout.
"""

from .core import quantifyRNA

__all__ = ["quantifyRNA"]
