"""Main orchestration: wires module0 -> module1 -> module2 -> module3 together.

  module0: fastq -> kb-python quantification (spliced/unspliced AnnData)
  module1: single-cell analysis (QC -> normalize -> HVG -> PCA -> cluster)
  module2: GRN inference (flashSCENIC) + RNA velocity (RegVelo)
           -> ranked candidate target genes per cluster
  module3: candidate genes -> protein structures -> GPU docking -> ranked report

This is the single place that knows the modules run in sequence and how
data flows between them. Each `run()` call below is a plain function from
the corresponding module, so this file has (deliberately) almost no logic
of its own — just plumbing + logging.
"""

from __future__ import annotations

import logging
from typing import Any

from scdock2.config import Config
from scdock2.module0_RNAquantification import quantifyRNA as run_module0
from scdock2.module1_scRNAanalysis import run as run_module1
from scdock2.module2_RNAvelocity import run as run_module2
from scdock2.module3_Docking import run as run_module3
from scdock2.utils.io import ensure_dir

logger = logging.getLogger(__name__)


def run_pipeline(config: Config, *, dry_run: bool = False) -> Any:
    """Run the full scDock2 pipeline for one config.

    Parameters
    ----------
    config  : validated `Config` (see `scdock2.config`).
    dry_run : if True, wire everything up and validate the config but skip
              the actual (potentially GPU-heavy / slow) module bodies —
              used by CI's smoke test.

    Returns
    -------
    The final ranked-candidates DataFrame from module3.
    """
    config.validate()
    ensure_dir(config.output_dir)

    if dry_run:
        logger.info("Dry run: config is valid, skipping module execution.")
        return None

    logger.info("Running module0 (fastq -> kb-python quantification)...")
    raw_adata = run_module0(config.module0)

    logger.info("Running module1 (single-cell analysis: QC -> PCA -> cluster)...")
    adata = run_module1(raw_adata, config.module1)

    logger.info("Running module2 (GRN inference + RegVelo)...")
    module2_cfg = {"output_dir": str(config.output_dir / "module2"), **config.module2}
    protein_list = run_module2(adata, module2_cfg)

    logger.info("Running module3 (docking + ranked report)...")
    module3_cfg = {"output_dir": config.output_dir, **config.module3}
    ranked = run_module3(protein_list, module3_cfg)

    logger.info("Done. Results written to %s", config.output_dir)
    return ranked
