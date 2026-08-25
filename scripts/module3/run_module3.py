#!/usr/bin/env python
"""module3: candidate genes -> protein structures -> GPU docking -> ranked report.

Input : module2's candidate target-gene table (`key_TF_table.csv`, from
        `run_module2.py` / `KeyTFidentification.py`) — one row per TF,
        columns `gene_name`, `out_degree`, `degrees`, `average_expression`.
Output: a ranked drug-candidate table, written to `-o`.

Pipeline: map genes to protein structures -> load the ligand library ->
dock every (target structure, ligand) pair on GPU -> rank by score.

`dock_one` is the only function that should actually touch the GPU
docking engine; `map_genes_to_structures`/`load_ligand_library` are the
seams for structure-database lookup and cheminformatics I/O (e.g. RDKit)
respectively — all three are left as explicit placeholders since which
structure DB / docking engine / ligand format to use hasn't been decided
yet.

-i is optional: omit it (e.g. running module3 standalone, or as the first
module in run_pipeline.py's --module selection, with no module2 output to
hand it) and `input` is read from --config instead.

Example:
    python run_module3.py -i key_TF_table.csv -l ligands/library.sdf \\
        -o ranked_candidates.csv --config configs/module3_config.yaml
"""

from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path
from typing import Any

import pandas as pd
import yaml

logger = logging.getLogger(__name__)


def map_genes_to_structures(protein_list: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """Map each candidate gene to a protein structure file (e.g. PDB/AlphaFold id).

    Returns the same rows as `protein_list` with a `target_structure` key
    added. A gene may map to zero structures (drop it) or more than one
    (one row per structure).
    """
    raise NotImplementedError


def load_ligand_library(library_path: str) -> list[Any]:
    """Load candidate drug/ligand molecules (e.g. SDF via RDKit)."""
    raise NotImplementedError


def build_jobs(targets: list[dict[str, Any]], ligands: list[Any]) -> list[dict[str, Any]]:
    """One docking job per (cluster, target_structure), each against the
    whole ligand library.
    """
    return [
        {
            "cluster_id": t["cluster_id"],
            "gene": t["gene"],
            "target_structure": t["target_structure"],
            "ligands": ligands,
        }
        for t in targets
    ]


def dock_one(target_structure: str, ligand: Any, *, engine_config: dict[str, Any]) -> float:
    """Run a single docking calculation, return a binding score.

    This is the only function that should actually touch the GPU docking
    engine. Everything else in this file is orchestration around it.
    """
    raise NotImplementedError


def run_docking(jobs: list[dict[str, Any]], config: dict[str, Any]) -> list[dict[str, Any]]:
    engine_config = config.get("engine", {})
    results: list[dict[str, Any]] = []

    for job in jobs:
        for ligand in job["ligands"]:
            score = dock_one(job["target_structure"], ligand, engine_config=engine_config)
            results.append(
                {
                    "cluster_id": job["cluster_id"],
                    "gene": job["gene"],
                    "target_structure": job["target_structure"],
                    "ligand": ligand,
                    "score": score,
                }
            )
    return results


def to_dataframe(results: list[dict[str, Any]]) -> pd.DataFrame:
    return pd.DataFrame(results)


def rank_per_cluster(df: pd.DataFrame, *, top_k: int = 10) -> pd.DataFrame:
    """Keep the top-k lowest (best) scoring ligands per cluster."""
    return (
        df.sort_values("score")
        .groupby("cluster_id", group_keys=False)
        .head(top_k)
        .reset_index(drop=True)
    )


def run(
    protein_list: list[dict[str, Any]],
    ligand_library_path: str,
    config: dict[str, Any],
    output_path: str | Path,
) -> pd.DataFrame:
    """module3's entry point.

    Parameters
    ----------
    protein_list        : module2's candidate target-gene rows (each needs
                           at least `cluster_id`/`gene`; see
                           `run_module2.py`'s `key_TF_table.csv`).
    ligand_library_path : path to the ligand library (e.g. .sdf).
    config               : `engine` (docking engine settings) + `top_k`.
    output_path           : where to write the ranked results CSV.

    Returns
    -------
    The ranked results DataFrame (also written to `output_path` as a side effect).
    """
    targets = map_genes_to_structures(protein_list)
    ligands = load_ligand_library(ligand_library_path)
    jobs = build_jobs(targets, ligands)
    results = run_docking(jobs, config)

    df = to_dataframe(results)
    ranked = rank_per_cluster(df, top_k=config.get("top_k", 10))

    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    ranked.to_csv(output_path, index=False)
    return ranked


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="module3: candidate genes -> structures -> GPU docking -> ranked report."
    )
    parser.add_argument(
        "-i", "--input",
        help="Path to module2's candidate TF table (key_TF_table.csv). Optional: omit it "
        "to read `input` from --config instead -- e.g. when module3 is run standalone or "
        "as the first module in run_pipeline.py's --module selection.",
    )
    parser.add_argument(
        "-l", "--ligand_library", required=True,
        help="Path to the ligand library file (e.g. .sdf).",
    )
    parser.add_argument("-o", "--output", required=True, help="Path to write ranked_candidates.csv to.")
    parser.add_argument(
        "--config",
        help="Path to module3's config YAML (`engine`/`top_k`, see "
        "configs/module3_config.yaml). `top_k` defaults to 10 if omitted.",
    )
    parser.add_argument("-v", "--verbose", action="store_true", help="Enable debug-level logging.")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    logging.basicConfig(
        level=logging.DEBUG if args.verbose else logging.INFO,
        format="%(asctime)s [%(levelname)s] %(name)s: %(message)s",
    )

    config: dict = {}
    if args.config:
        with open(args.config) as f:
            config = yaml.safe_load(f) or {}

    input_path = args.input or config.get("input")
    if not input_path:
        logger.error(
            "No input table: pass -i/--input, or set `input` in --config (e.g. when "
            "module3 is the first module run in run_pipeline.py's --module selection)."
        )
        sys.exit(1)

    protein_list = pd.read_csv(input_path).to_dict(orient="records")
    ranked = run(protein_list, args.ligand_library, config, args.output)
    logger.info("module3 done. Wrote %s (%d rows).", args.output, len(ranked))


if __name__ == "__main__":
    main()
