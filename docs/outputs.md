# Output Layout

After `run_pipeline.py` finishes, `--output_dir` contains:

```text
module0_raw.h5ad
module1_processed.h5ad                 ← read by module2's GRNinference.py/
                                          KeyTFidentification.py (.X is RAW counts,
                                          full gene set; .obs carries scType/leiden labels)
module1_processed_hvg.h5ad             ← read by module2's processDataAddGRN.py
                                          (.X is log1p/HVG/scaled, with
                                          PCA/neighbors/UMAP already computed)
module1_processed_gpu_extras/          ← module1's extra outputs: markers.csv,
                                          sctype_scores.csv, LIANA tables and figures,
                                          docking_protein_list.csv/.txt, etc.
                                          (module3 only reads docking_protein_list.txt from here)
module2/04_key_tf_identification/key_TF_table.csv   (+ module2's other subfolders)
module3/                               ← module3's project folder
  protein_list.txt                     ← copied from module1_processed_gpu_extras/
                                          docking_protein_list.txt and renamed (the
                                          original stays in module1_processed_gpu_extras/
                                          untouched; only created when this run's
                                          --module included module1 — running module3
                                          standalone instead uses whatever PROJECT_FOLDER
                                          you set in --module3_config, which won't live here)
  protein/, diffdock_results/          ← receptor structures and docking results
                                          written by run_m3.py itself (the final results)
pipeline_timing.txt
```

## Notes

- `module1_processed.h5ad` and `module1_processed_hvg.h5ad` carry the *same*
  clustering/annotation/UMAP in `.obs`/`.obsm` — they only differ in what
  `.X` (and the gene set) holds. See the
  [Module 1 Tutorial](tutorials/module1.md#what-the-host-side-rebuilds-after-the-container-run)
  for why.
- `module3`'s `protein_list.txt` is a **copy**, not a move — the original
  `docking_protein_list.txt` under `module1_processed_gpu_extras/` is left in
  place so you can always go back and check exactly which proteins were
  selected for docking.
- module2's `key_TF_table.csv` is a separate ranking of GRN transcription
  factors — it is **not** what module3 docks against. See
  [Pipeline Overview](pipeline-overview.md) for why module3's actual target
  list comes from module1's LIANA output instead.
