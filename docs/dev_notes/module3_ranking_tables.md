# Module 3: per-protein ranking tables

Developer note. This folder is excluded from the published documentation
(`exclude_patterns` in `docs/conf.py`).

The tutorials (`docs/tutorials/nb-m1-m3.md`, `docs/tutorials/module3.md`,
`docs/getting-started/quick-start.md`) already describe a module3 that writes one
ranking table for each protein. The module3 code does not do this yet. Until it
does, the published tutorials describe output that is not produced, so the code
change and the tutorial change have to be merged together.

## What the docs promise (the three points the code must follow)

1. **Where.** One file per protein, `<PROJECT_FOLDER>/docking_by_protein/<GENE>.csv`.
   In a full pipeline run `PROJECT_FOLDER` is `--output_dir/module3`.
2. **What.** Exactly two columns, in this order and with these names: `drug` and
   `unidock_affinity_kcal_mol`. Rows are sorted by `unidock_affinity_kcal_mol` from
   low (most negative) to high. The rows are the drugs that have a Uni-Dock score,
   which are the drugs DiffDock kept for that protein (the top 20%). A protein that
   has no scores gets no file.
3. **Drug names.** The name comes from `<DRUG_FOLDER>/drug_info.csv` (columns
   `cas,cid,name`, written by `examples/drug_dataset/download_sdf.py`), looked up
   by the CID in the score file name (`<CID>_rank1_score.txt`). If the file or the
   CID is missing, the `drug` column shows the CID, and nothing fails. module3
   reads the drug folder with `*.sdf`, so the CSV in it does not disturb the
   docking.

## Other points to keep

- Read the affinity only from lines like `affinity(kcal/mol)[0]=-4.73907` in
  `unidock_results/<GENE>/local_refined/<CID>_rank1_score.txt`. Uni-Dock runs with
  `--num_modes 1`, so there is one such line per drug. Warn about a score file that
  has no parsable affinity line, instead of skipping it silently.
- Writing the tables must not fail a protein or stop module3: a problem here is a
  warning only.
- The name and the format of the score files come from the external `unidock`
  program, not from this repository. They are taken from the example READMEs and
  have not been checked against a real module3 run. Check them on one real run
  (for example `examples/Neuroblastoma_M1andM3`).

## When the code lands

Check that these still match the code: the "Expected results" section of
`docs/tutorials/nb-m1-m3.md`, the "Check the results" and "Use your own drug list"
sections of `docs/tutorials/module3.md`, the Output Layout in
`docs/getting-started/quick-start.md`, and the `drug_info.csv` notes in Step 2 of
`nb-m1-m3.md` and Step 4 of `forebrain-m0-m3.md`.
