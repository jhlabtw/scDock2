# Module 3 — Docking

module3 takes the candidate proteins found by module1 and docks a library of
drug molecules against each one, using GPU-accelerated docking. When it
finishes you will have refined docking poses and scores for every ligand that
made it through the screen, for each protein.

:::{note}
module3 docks the proteins from module1's cell-cell communication results
(`docking_protein_list.txt`), including when you run the full pipeline. To
dock module2's key transcription factors (TFs) instead, see
[Docking key TFs from module2](#docking-key-tfs-from-module2).
:::

**Citing the tools:** module3 uses UniProt, the PDB, AlphaFold DB, DiffDock, Uni-Dock (with the AutoDock Vina scoring function) and RDKit. See [References](../references.md#module3) for the papers to cite.

## What you need

- **A list of target proteins**: `protein_list.txt`, one gene symbol per line,
  in the project folder (`PROJECT_FOLDER`). `PROJECT_FOLDER` is module3's
  working folder: it reads `protein_list.txt` from it and writes all its
  results into it. When module1 runs in the same `run_pipeline.py` run, this
  folder is built for you from module1's `docking_protein_list.txt`.
  Otherwise you prepare the folder yourself.
  Receptor structures are looked up for **human** proteins only.
- **A folder of ligands** (`DRUG_FOLDER`): one `.sdf` file per molecule.
  module3 has no built-in drug list. The repository includes two: 43 common
  approved drugs from the original scDock, and an FDA-approved drug list of
  1862 CAS numbers. See [The drug list](#the-drug-list).
- **An NGC API key**, to pull NVIDIA's DiffDock NIM container. See
  [Installation](../getting-started/installation.md#the-ngc-api-key-module3-needs).
- **Docker and a GPU**, because module3 starts the DiffDock NIM container for
  you.

## Step 1: Set the config

Open `configs/module3_config.yaml` and set `DRUG_FOLDER`, plus `NGC_API_KEY`
(or export it as an environment variable) and `PROJECT_FOLDER` if module1 is
not part of the run. The `DRUG_FOLDER` and `PROJECT_FOLDER` in the file are
paths on the author's machine, so replace them. See the
[Configuration Reference](../configuration.md#module3).

## Step 2: Run module3

```bash
python scripts/run_pipeline.py --module 3 \
    --module3_config configs/module3_config.yaml \
    --output_dir outputs/run
```

- `--module 3`: run only module3.
- `--module3_config`: the config file from Step 1. `PROJECT_FOLDER` and
  `DRUG_FOLDER` come from it.
- `--output_dir`: required by `run_pipeline.py`. When module3 runs alone, its
  results go in `PROJECT_FOLDER`, and `--output_dir` only gets
  `pipeline_timing.txt`.

To run module1 and module3 together, use `--module 1,3` and add
`--module1_config`. module3's project folder is then built for you at
`outputs/run/module3/`, and you don't set `PROJECT_FOLDER`.

module3 starts the DiffDock NIM container for you (logging in with your
`NGC_API_KEY`), runs the docking pipeline, see
[What module3 does](#what-module3-does), and stops the container afterward to
release its GPU memory. If the container is already running, module3 reuses it,
so you don't pay the model-load time again.

The first run takes longer: Docker has to download the DiffDock NIM image, and
the model then has to load. module3 waits up to 30 minutes for the container to
be ready, and stops with an error if it isn't.

## What module3 does

The docking pipeline first downloads a receptor structure for every protein,
then docks the ligands against one protein at a time in three stages. It
works as a funnel: a coarse, fast pass over every ligand, then a more
expensive, focused refinement of only the best ones.

1. **Receptor download.** For each gene symbol in `protein_list.txt`, looks it
   up in UniProt and prefers an experimentally solved PDB structure in which a
   single chain covers at least 80% of the protein. If several qualify, it
   takes the one with the highest coverage, then the best resolution. If none
   qualifies, it falls back to an AlphaFold DB predicted model.
2. **Global docking with DiffDock NIM.** Sends the ligands in `DRUG_FOLDER` to
   DiffDock NIM in batches (30 per batch by default), and asks for 10 poses per
   ligand by default. Batches that were already completed are skipped, so an
   interrupted run can resume.
3. **Pose selection.** Takes each ligand's top-ranked pose and its confidence
   score, sorts the ligands by confidence, and keeps only the top 20%.
4. **Local pose refinement with Uni-Dock.** For each surviving pose, builds a search
   box centered on where DiffDock placed it, and refines the pose on the GPU
   with Uni-Dock, using the Vina scoring function. This searches around the
   predicted binding site instead of the whole protein.

Stages 2 to 4 run for one protein after another. A protein that fails (no
structure found, more than one PDB file, or a failure in stages 2 to 4) is
**skipped**, and the remaining proteins keep running. module3 only exits with
an error if every protein fails, or if the receptor download itself fails.

## The drug list

module3 docks every `.sdf` file in `DRUG_FOLDER`, so you can dock any set of
molecules.

**The 43 drugs in the repository.** `examples/drug_dataset/cas.txt` lists the
CAS numbers of 43 common approved drugs, the same list as the original scDock
tutorial. Download their structures from PubChem with:

```bash
python examples/drug_dataset/download_sdf.py \
    --cas examples/drug_dataset/cas.txt \
    --out data/drugs/sdf43 \
    --info data/drugs/sdf43/drug_info.csv
```

The last line should be `43/43 downloaded`. Then set `DRUG_FOLDER` to
`data/drugs/sdf43`.

**The FDA-approved drug list.** `examples/drug_dataset/fda_20261110/fda.txt`
lists 1862 FDA-approved drugs, as the CAS numbers of their parent compounds
(the main active ingredient). It is based on the FDA Drugs Database of
2026-11-10, built the same way as the original scDock's list. Download their
structures the same way:

```bash
python examples/drug_dataset/download_sdf.py \
    --cas examples/drug_dataset/fda_20261110/fda.txt \
    --out data/drugs/fda_20261110 \
    --info data/drugs/fda_20261110/drug_info.csv
```

Then set `DRUG_FOLDER` to `data/drugs/fda_20261110`. Keep in mind:

- The download takes half an hour or more, because PubChem limits how fast
  you can request. If it is interrupted, it starts over, and `drug_info.csv`
  is only written at the end.
- Drugs that have no 3D structure in PubChem are printed as `[FAIL]` and
  skipped, so only the drugs that have a 3D structure are kept. The last line
  then shows 1642 of 1862 downloaded, and the command ends with an error
  code. This is expected.
- Docking that many drugs takes much longer than the 43-drug list.

**Your own list of CAS numbers.** Write a text file with one CAS number per
line, and download the structures the same way:

```bash
python examples/drug_dataset/download_sdf.py \
    --cas my_drugs.txt \
    --out data/drugs/my_sdf \
    --info data/drugs/my_sdf/drug_info.csv
```

It writes `<CAS>.sdf` for every drug in `--out`, and a `cas,cid,name` table
(`drug_info.csv`) next to them. A drug that has no 3D structure in PubChem is
printed as `[FAIL]`, and the other drugs are still downloaded. Some CAS numbers map to a salt or a
hydrate that has no 3D structure, and then the script downloads the parent
compound (the main active ingredient) instead.

**Your own `.sdf` files.** Put one `.sdf` file per molecule in a folder. The file
names don't matter. If a file holds more than one molecule, only the first one
is used.

Then set `DRUG_FOLDER` in `configs/module3_config.yaml` to the folder. The
folder can be anywhere on your machine, not only inside the repository.

**Drug names in the results.** The results name each drug by the **first line
(the title) of its `.sdf` record**, not by the file name. In the files from
PubChem the title is the PubChem CID, which is why the results are named like
`1983_rank1_out.sdf`. To show the drug names in the ranking tables in
`docking_by_protein/`, module3 reads `drug_info.csv` from the drug folder, next
to the `.sdf` files. The download script writes it (columns `cas,cid,name`). If
you bring your own `.sdf` files, give each molecule a unique title and make this
file yourself, with the columns `cid` (the title of the `.sdf`) and `name`.
Without it, the tables show the title instead of the drug name. If a title is
empty, module3 uses the batch file name and the position instead.

## Check the results

The results are saved in your project folder: `PROJECT_FOLDER` when module3
runs alone, or `<output_dir>/module3/` when module1 runs in the same command.

```text
<PROJECT_FOLDER>/
├── protein_list.txt          # your list of proteins
├── protein/
│   ├── <gene>/               # the receptor structure of each gene
│   ├── download_summary.csv
│   └── failed_downloads.csv
├── diffdock_results/
│   └── <gene>/
│       ├── run.log
│       ├── batch/            # DiffDock's raw output (batch_000001.json, ...)
│       └── top20_rank1/      # the ligands that were kept
├── unidock_results/
│   └── <gene>/
│       └── local_refined/    # <CID>_rank1_out.sdf (the refined pose) and
│                             #   <CID>_rank1_score.txt (the affinity)
├── docking_by_protein/
│   └── <gene>.csv            # the final results: a ranking table of the drugs
│                             #   of each gene (drug, unidock_affinity_kcal_mol)
└── module3_timing.txt        # the GPU, CPU cores and RAM; each step's time and peak memory
```

The file names in `local_refined/` use the PubChem CID of the drug. The tables
in `docking_by_protein/` collect them for you: one `.csv` for each gene, with one
row per drug and two columns, the drug name and `unidock_affinity_kcal_mol`,
sorted from the most negative (the strongest predicted binding) to the least.
For every file in more detail, see the
[outputs section](nb-m1-m3.md#expected-results) of the Neuroblastoma drug discovery (M1+M3) example.

For where the project folder sits in a full pipeline run, see the
[Output Layout](../getting-started/quick-start.md#output-layout).


## Docking key TFs from module2

By default module3 docks the proteins from module1's cell-cell communication
results. But `protein_list.txt` is just a list of gene symbols, so you can
also dock the key transcription factors (TFs) that module2 finds in
`TF_list_global.txt`. To do that:

1. **Make a project folder** that contains a `protein_list.txt` built from
   the key TF list. `TF_list_global.txt` already has one gene symbol per
   line, the same format as `protein_list.txt`, so you can copy it:

   ```bash
   mkdir -p my_tf_project
   cp outputs/run/module2/04_key_tf_identification/TF_list_global.txt \
       my_tf_project/protein_list.txt
   ```

   If you ran module2 with `key_tf_method: out_degree`, build the list from
   the first column of `key_TF_table.csv` instead, which is sorted from the
   most to the least important TF. For example, the top 20:

   ```bash
   cut -d, -f1 outputs/run/module2/04_key_tf_identification/key_TF_table.csv \
       | tail -n +2 | head -20 > my_tf_project/protein_list.txt
   ```

   If you also want the proteins from module1, append its list to the file:

   ```bash
   cat outputs/run/module1_processed_gpu_extras/docking_protein_list.txt \
       >> my_tf_project/protein_list.txt
   ```

2. **Point module3 at that folder.** Set `PROJECT_FOLDER` in
   `configs/module3_config.yaml` to `my_tf_project`.

3. **Run module3 on its own**, as described above:

   ```bash
   python scripts/run_pipeline.py --module 3 \
       --module3_config configs/module3_config.yaml \
       --output_dir outputs/tf_docking
   ```

Run module3 separately rather than as part of a full run. When module1 is
selected in the same `run_pipeline.py` run, the pipeline builds
`protein_list.txt` itself from module1's list, so it would not use your TF
list.

Keep in mind that the same rules apply as for any protein: structures are
looked up for human genes only, and a TF with no qualifying PDB or AlphaFold
structure is skipped, with the reason recorded in `module3_timing.txt`.

## Things worth knowing

- **The container settings are fixed.** module3 always runs DiffDock NIM on
  GPU 0 and port 8000, with the image `nvcr.io/nim/mit/diffdock:2.3.0`. There is
  no setting to change them. On a machine with several GPUs it uses the first
  one, and if another program is using port 8000, the container can't start.
- **It docks every folder in `protein/`, not only the genes in
  `protein_list.txt`.** If you reuse a project folder that was used for other
  proteins before, those old proteins are docked again. Use a new project
  folder for each run, or delete the old `protein/` subfolders and their
  results first.
- **The run time grows with the number of proteins times the number of drugs.**
  In [Neuroblastoma drug discovery (M1+M3)](nb-m1-m3.md#step-4-run), 11 proteins and 43 drugs took about 18
  minutes. A longer drug list takes much longer.
  The proteins come from module1's top N interactions, which you can change
  with `Run_LIANA_top_n` (default `20`, see the
  [Configuration Reference](../configuration.md#module1)). More proteins
  usually means a longer run.

## Next

module3 is the last module. The final results are the ranking tables in
`docking_by_protein/`, one `.csv` for each gene, see
[Check the results](#check-the-results). The refined poses are in
`unidock_results/<gene>/local_refined/`.
