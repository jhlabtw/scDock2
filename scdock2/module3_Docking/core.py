"""module3 core logic: candidate protein list -> GPU docking -> ranked report.

Input : the ranked candidate target-gene list from module2
        (`[{"cluster_id", "gene", "score", "is_regulator"}, ...]`).
Output: per-cluster ranked drug candidate tables + a summary report,
        written to `config.output_dir`.

Pipeline: map genes to protein structures -> load the ligand library ->
dock every (target structure, ligand) pair on GPU -> rank by score.

`dock_one` is the only function that should actually touch the GPU
docking engine; `map_genes_to_structures`/`load_ligand_library` are the
seams for structure-database lookup and cheminformatics I/O (e.g.
RDKit) respectively — all three are left as explicit placeholders since
which structure DB / docking engine / ligand format to use hasn't been
decided yet.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import pandas as pd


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


def run(protein_list: list[dict[str, Any]], config: dict[str, Any]) -> pd.DataFrame:
    """Module3 entry point called by `pipeline.py`.

    Parameters
    ----------
    protein_list : output of module2.run() — ranked candidate target genes.
    config       : the `module3` section of the pipeline config, plus
                   `output_dir` (merged in by `pipeline.py`):
                   `ligand_library_path`, `engine` (docking engine
                   settings), `top_k`.

    Returns
    -------
    The ranked results DataFrame (also written to disk as a side effect).
    """
    targets = map_genes_to_structures(protein_list)
    ligands = load_ligand_library(config["ligand_library_path"])
    jobs = build_jobs(targets, ligands)
    results = run_docking(jobs, config)

    df = to_dataframe(results)
    ranked = rank_per_cluster(df, top_k=config.get("top_k", 10))

    output_dir = Path(config["output_dir"])
    output_dir.mkdir(parents=True, exist_ok=True)
    ranked.to_csv(output_dir / "ranked_candidates.csv", index=False)
    return ranked
