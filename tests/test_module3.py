"""Unit tests for module3 (candidate genes -> structures -> GPU docking ->
ranked report).

`map_genes_to_structures`/`load_ligand_library`/`dock_one` are the
placeholder seams (structure DB lookup, ligand I/O, actual GPU docking
engine) — mocked here so these tests validate orchestration, not any
real docking math.
"""

from scdock2.module3_Docking import core


def test_map_genes_to_structures_not_implemented_yet():
    import pytest

    with pytest.raises(NotImplementedError):
        core.map_genes_to_structures([])


def test_build_jobs_pairs_each_target_with_full_ligand_list():
    targets = [
        {"cluster_id": "0", "gene": "GENE_A", "target_structure": "structA"},
        {"cluster_id": "0", "gene": "GENE_B", "target_structure": "structB"},
    ]
    jobs = core.build_jobs(targets, ligands=["l1", "l2"])

    assert len(jobs) == 2
    assert all(job["ligands"] == ["l1", "l2"] for job in jobs)


def test_run_docking_produces_one_row_per_target_ligand_pair(monkeypatch):
    monkeypatch.setattr(core, "dock_one", lambda target, ligand, engine_config: 0.5)

    jobs = [
        {"cluster_id": "0", "gene": "GENE_A", "target_structure": "structA", "ligands": ["l1", "l2"]}
    ]
    results = core.run_docking(jobs, config={"engine": {}})

    assert len(results) == 2
    assert all(r["score"] == 0.5 for r in results)
    assert {r["ligand"] for r in results} == {"l1", "l2"}


def test_rank_per_cluster_keeps_lowest_scores_per_cluster():
    df = core.to_dataframe(
        [
            {"cluster_id": "0", "ligand": "a", "score": 5.0},
            {"cluster_id": "0", "ligand": "b", "score": 1.0},
            {"cluster_id": "1", "ligand": "c", "score": 2.0},
        ]
    )

    ranked = core.rank_per_cluster(df, top_k=1)

    assert set(ranked["ligand"]) == {"b", "c"}


def test_run_writes_output_file(tmp_path, monkeypatch):
    monkeypatch.setattr(
        core,
        "map_genes_to_structures",
        lambda protein_list: [{**p, "target_structure": "structA"} for p in protein_list],
    )
    monkeypatch.setattr(core, "load_ligand_library", lambda path: ["l1"])
    monkeypatch.setattr(core, "dock_one", lambda target, ligand, engine_config: 1.0)

    protein_list = [{"cluster_id": "0", "gene": "GENE_A", "score": 1.0, "is_regulator": True}]

    ranked = core.run(
        protein_list, config={"output_dir": tmp_path, "ligand_library_path": "unused.sdf", "top_k": 5}
    )

    assert (tmp_path / "ranked_candidates.csv").exists()
    assert len(ranked) == 1
