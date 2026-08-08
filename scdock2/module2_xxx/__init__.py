"""module2 — GRN inference (flashSCENIC) + RNA velocity (RegVelo).

Wraps the real, working pipeline in `run_pipeline.py`
(GRNinference.py -> processDataAddGRN.py -> RegVelo_analysis.py, each run
as its own subprocess). Placeholder package name (`module2_xxx`); rename
to something like `module2_grn_velocity` once finalized.
"""

from .core import run

__all__ = ["run"]
