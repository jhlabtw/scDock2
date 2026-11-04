# fda_202509

The full list of FDA-approved drugs: 1829 CAS numbers, one per line
(`fda.txt`). It comes from the original scDock's
[`FDA_parent_compounds_202509`](https://github.com/Andrewneteye4343/scDock/tree/main/FDA_parent_compounds_202509)
and is included under its MIT license. See `LICENSE` for the full text.

| Item | Content |
| --- | --- |
| Source | The [FDA Drugs Database](https://www.fda.gov/drugs/drug-approvals-and-databases/drugsfda-data-files), version of 2025-09-02 (accessed 2025-09-04) |
| Content | The CAS number of each drug's **parent compound** (its main active ingredient). The original scDock used PubChem to map the drug names on the FDA list to their parent compounds, because docking needs the main active ingredient. |
| File | `fda.txt`, in the same format as `../cas.txt` |

The full table that maps drug names to parent compounds
(`FDA_202509_compounds.xlsx`) is not included here. See the original scDock if
you need it.

## Download the SDF files

As with the 43 drugs, the SDF files are not in git. Download them with this
command, run from the repository root:

```bash
python examples/drug_dataset/download_sdf.py \
    --cas examples/drug_dataset/fda_202509/fda.txt \
    --out data/drugs/fda \
    --info data/drugs/fda/drug_info.csv
```

- PubChem limits how fast you can send requests, so the 1829 drugs take at
  least half an hour.
- If it stops partway, running it again starts from the beginning.
  `drug_info.csv` is only written once all the drugs are done.
- Drugs with no 3D structure in PubChem print `[FAIL]` and are skipped, so only
  the drugs that have a 3D structure are kept. The last line then shows fewer
  than 1829 downloaded, and the command exits with an error code. This is
  expected.

When the download is done, set `DRUG_FOLDER` in the module3 config to
`data/drugs/fda`. There are far more drugs than in the 43-drug list, so
module3's docking takes much longer.
