# Module 3 — Docking

module3 takes the candidate proteins found by module1 and docks a library of
drug molecules against each one, using GPU-accelerated docking. When it
finishes you will have refined docking poses and scores for every ligand that
made it through the screen, for each protein.

:::{note}
**module3 only uses module1's results automatically.** The proteins it docks
always come from module1's cell-cell communication results
(`docking_protein_list.txt`), including when you run the full pipeline.
module3 does **not** use module2's key transcription factors (TFs)
automatically. To dock the TFs, prepare them as your own `protein_list.txt`
and run module3 on its own. See
[Docking key TFs from module2](#docking-key-tfs-from-module2).
:::

**Citing the tools:** module3 uses UniProt, the PDB, AlphaFold DB, DiffDock, Uni-Dock (with the AutoDock Vina scoring function) and RDKit. See [References](../references.md#module3) for the papers to cite.

## What you need

- **A list of target proteins**: `protein_list.txt`, one gene symbol per line,
  in the project folder (`PROJECT_FOLDER`). When module1 runs in the same
  `run_pipeline.py` run, this is built for you from module1's
  `docking_protein_list.txt`. Otherwise you prepare the folder yourself.
  Receptor structures are looked up for **human** proteins only.
- **A folder of ligands** (`DRUG_FOLDER`): one `.sdf` file per molecule.
- **An NGC API key**, to pull NVIDIA's DiffDock NIM container. See
  [Installation](../getting-started/installation.md#the-ngc-api-key-module3-needs).
- **Docker and a GPU**, because module3 starts the DiffDock NIM container for
  you.

## Step 1: Set the config

Open `configs/module3_config.yaml` and set `DRUG_FOLDER`, plus `NGC_API_KEY`
(or export it as an environment variable) and `PROJECT_FOLDER` if module1 is
not part of the run. See the [Configuration Reference](../configuration.md#module3).

## Step 2: Run module3

```bash
python scripts/module3/run_module3.py --config configs/module3_config.yaml
```

`PROJECT_FOLDER` and `DRUG_FOLDER` come from `--config`. You can override them
on the command line with `--project` and `--drug-folder`.

`run_module3.py` is a wrapper that manages the DiffDock NIM container for you:

1. Runs `docker login nvcr.io` with your `NGC_API_KEY`.
2. Starts the DiffDock NIM container if it isn't already running. If it is
   already up, it is reused, so you don't pay the model-load time again.
3. Waits for the container to report that it is ready.
4. Runs the docking pipeline, `m3main_script/run_m3.py`.
5. Stops the container afterward, to release its GPU memory. This happens
   even if step 4 fails. Pass `--keep-container` to skip it, for example if
   you are about to run module3 again. On a single-GPU machine, leaving the
   container running can cause out-of-memory errors in later GPU work.

## What module3 does

The docking pipeline first downloads a receptor structure for every protein,
then docks the ligands against one protein at a time in three stages. It
works as a funnel: a coarse, fast pass over every ligand, then a more
expensive, focused refinement of only the best ones.

1. **Receptor download** (`receptor_download.py`). For each gene symbol in
   `protein_list.txt`, looks it up in UniProt and prefers an experimentally
   solved PDB structure that covers at least 80% of the protein. If none
   qualifies, it falls back to an AlphaFold DB predicted model.
2. **Blind docking with DiffDock NIM** (`diffdock_nim_runner.py`). Sends the
   ligands in `DRUG_FOLDER` to DiffDock NIM in batches (30 per batch by
   default), and asks for 10 poses per ligand by default. Batches that were
   already completed are skipped, so an interrupted run can resume.
3. **Pose selection** (`extract_pose.py`). Takes each ligand's top-ranked pose
   and its confidence score, sorts the ligands by confidence, and keeps only
   the top 20%.
4. **Local refinement with Uni-Dock** (`unidock_runner.py`). For each
   surviving pose, builds a search box centered on where DiffDock placed it,
   and refines the pose on the GPU with Uni-Dock, using the Vina scoring
   function. This searches around the predicted binding site instead of the
   whole protein.

Stages 2 to 4 run for one protein after another. A protein that fails (no
structure found, more than one PDB file, or a failure in stages 2 to 4) is
**skipped**, and the remaining proteins keep running. module3 only exits with
an error if every protein fails, or if the receptor download itself fails.

## Check the results

The results are saved in your project folder (`PROJECT_FOLDER`), as shown
below.

```text
<PROJECT_FOLDER>/
├── protein_list.txt                    your list of proteins
├── protein/
│   ├── <gene>/                         the receptor structure of each gene
│   ├── download_summary.csv
│   └── failed_downloads.csv
├── diffdock_results/
│   └── <gene>/
│       ├── run.log
│       ├── batch/                      DiffDock's raw output (batch_000001.json, ...)
│       └── top20_rank1/                the ligands that were kept
├── unidock_results/
│   └── <gene>/
│       └── local_refined/              the final results: <CID>_rank1_out.sdf (the refined
│                                       pose) and <CID>_rank1_score.txt (the affinity)
└── module3_timing.txt
```

The file names in `local_refined/` use the PubChem CID of the drug. module3
doesn't collect the scores into one table. To get a ranked table of the drugs,
see [Step 5](nb-m1-m3.md#step-5-make-a-drug-ranking-table) of the NB_M1+M3
example, and for every file in more detail, see its
[outputs section](nb-m1-m3.md#the-outputs-one-by-one).

For where the project folder sits in a full pipeline run, see the
[Output Layout](../getting-started/quick-start.md#output-layout).


## Docking key TFs from module2

By default module3 docks the proteins from module1's cell-cell communication
results. But `protein_list.txt` is just a list of gene symbols, so you can
also dock the key transcription factors (TFs) that module2 ranks in
`key_TF_table.csv`. To do that:

1. **Make a project folder** that contains a `protein_list.txt` built from
   the key TF table. The first column of `key_TF_table.csv` is `gene_name`,
   sorted from the most to the least important TF, so you can take the top
   20 like this:

   ```bash
   mkdir -p my_tf_project
   cut -d, -f1 results/module2/04_key_tf_identification/key_TF_table.csv \
       | tail -n +2 | head -20 > my_tf_project/protein_list.txt
   ```

   Change `20` to however many TFs you want to dock. If you also want the
   proteins from module1, append its list to the file:
   `cat module1_processed_gpu_extras/docking_protein_list.txt >> my_tf_project/protein_list.txt`.

2. **Point module3 at that folder.** Set `PROJECT_FOLDER` in
   `configs/module3_config.yaml` to `my_tf_project`, or pass
   `--project my_tf_project` on the command line.

3. **Run module3 on its own**, as described above:

   ```bash
   python scripts/module3/run_module3.py --config configs/module3_config.yaml
   ```

   You can also run `python scripts/run_pipeline.py --module 3 --module3_config configs/module3_config.yaml --output_dir outputs/tf_docking`.

Run module3 separately rather than as part of a full run. When module1 is
selected in the same `run_pipeline.py` run, the pipeline builds
`protein_list.txt` itself from module1's list, so it would not use your TF
list.

Keep in mind that the same rules apply as for any protein: structures are
looked up for human genes only, and a TF with no qualifying PDB or AlphaFold
structure is skipped, with the reason recorded in `module3_timing.txt`.

## Next

module3 is the last module. The final docking results are the refined poses
in `unidock_results/<gene>/local_refined/`.
