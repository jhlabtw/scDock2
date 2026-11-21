# fda_20261110

The full list of FDA-approved drugs, rebuilt from the latest Drugs@FDA
release: 1862 CAS numbers, one per line (`fda.txt`). It is made with the
same script and the same steps as the original scDock's
[`fda_202509`](https://github.com/Andrewneteye4343/scDock/tree/main/FDA_parent_compounds_202509) list.

| Item | Content |
| --- | --- |
| Source | The [FDA Drugs Database](https://www.fda.gov/drugs/drug-approvals-and-databases/drugsfda-data-files) (`Dafdat20261110.zip`), version of 2026-11-10 (accessed 2026-11-12) |
| Content | The CAS number of each drug's **parent compound** (its main active ingredient), looked up in PubChem on 2026-11-12. |
| Files | See the table below. `fda.txt` has the same format as `../cas.txt`. |

| File | What it is |
| --- | --- |
| `fda.txt` | The list itself: 1862 parent-compound CAS numbers, one per line. |
| `fda_compounds.csv` | The full table that maps each FDA ingredient name to its parent compound (2922 names). Same six columns as the original `FDA_202509_compounds.xlsx`. |
| `fda_ingredients.txt` | The input of the script: the `ActiveIngredient` column of `Products.txt`, one line per product. |
| `Get_CAS_from_compound_name.py` | The original scDock's script, with only its input and output paths filled in. |
| `run_throttled.py` | Runs the script without going over PubChem's rate limit (see step 3). |
| `csv_to_fda_txt.py` | Turns `fda_compounds.csv` into `fda.txt`. |
| `LICENSE` | The original scDock's MIT license, which covers `Get_CAS_from_compound_name.py`. |

## Compared with fda_202509

| | fda_202509 | fda_20261110 |
| --- | --- | --- |
| Drugs@FDA version | 2025-09-02 | 2026-11-10 |
| Ingredient names | 2812 | 2922 |
| Names with a parent CAS | 2092 | 2123 |
| Parent CAS numbers (`fda.txt`) | 1829 | 1862 |

1807 CAS numbers are on both lists. The new list adds 55 and drops 22.

- **Added**: mostly drugs approved since September 2025 (for example
  aficamten, baxdrostat, camizestrant, elinzanetant, ensitrelvir,
  orforglipron, tirzepatide), plus a few older drugs that PubChem now
  resolves.
- **Dropped**: none of them left the FDA list. PubChem changed instead:
  - Some names no longer match any PubChem compound, so they are now
    `Not found`: IVERMECTIN, IRON SUCROSE, POVIDONE-IODINE, TESAMORELIN
    ACETATE, HEPARIN SODIUM, DALTEPARIN SODIUM and several large biologics.
  - For others, PubChem now lists a different CAS number first, so the same
    drug appears under another CAS. Examples: octinoxate went from
    `5466-77-3` to `83834-59-7`, and vitamin E from `1406-18-4` to `59-02-9`.

Ivermectin is the most likely drug to be missed here. If you need it, add
`71827-03-7` to `fda.txt` by hand.

To see the full lists of added and dropped CAS numbers, run from this folder
(the first command downloads fda_202509's `fda.txt` from the original scDock):

```bash
curl -sL https://raw.githubusercontent.com/Andrewneteye4343/scDock/main/FDA_parent_compounds_202509/fda.txt \
    | tr -d '\r' | sort > /tmp/fda_202509.txt
comm -13 /tmp/fda_202509.txt <(sort fda.txt)   # added
comm -23 /tmp/fda_202509.txt <(sort fda.txt)   # dropped
```

## How the original fda.txt was made

The original scDock does not ship the steps as one command, so we worked them
out from its files (`FDA_parent_compounds_202509/` in the
[original scDock](https://github.com/Andrewneteye4343/scDock/tree/main/FDA_parent_compounds_202509)):

1. **Input**: the `ActiveIngredient` column of `Products.txt` in the Drugs@FDA
   release of 2025-09-02, for all products (no filter on marketing status or
   application type). The 2812 names in `FDA_202509_compounds.xlsx` are exactly
   the unique names of that column after splitting on `;`.
2. **`Get_CAS_from_compound_name.py`** (uses
   [PubChemPy](https://github.com/mcs07/PubChemPy)). For each unique name:
   - split multi-ingredient products on `;` (for example
     `ABACAVIR SULFATE; LAMIVUDINE` becomes two names). Other separators such as
     `,`, `AND` or `||` are not split, so those names usually come back as
     `Not found`. Their ingredients are almost always on the list on their own
     anyway.
   - look the name up in PubChem and take the first CID (Input CID), and the
     first synonym that looks like a CAS number (Input CAS).
   - ask PubChem for the parent compound of that CID (`cids_type=parent`), which
     removes salts and hydrates. For example `PENTAMIDINE ISETHIONATE` (CID 8813)
     becomes pentamidine (CID 4735, CAS `100-33-4`). Then take its IUPAC name
     (Parent Name) and first CAS-like synonym (Parent CAS).
   - names PubChem does not know (most biologics, such as antibodies and
     insulins, and mixtures) get `Not found`.
3. The script writes a CSV. The CAS numbers start with `'` so that Excel keeps
   them as text. That CSV was saved as `FDA_202509_compounds.xlsx`.
4. **`fda.txt`** = the unique values of the Parent CAS column, without the `'`
   and without `Not found`, sorted as text ignoring the hyphens (Excel's sort).

We checked step 4: `csv_to_fda_txt.py` run on `FDA_202509_compounds.xlsx`
(saved as CSV) gives back the original `fda.txt` exactly, all 1829 lines in the
same order.

## How to rebuild this list

Run every step from this folder
(`examples/drug_dataset/fda_20261110/`).

**1. Download the Drugs@FDA data.** Get the zip from the
[Drugs@FDA Data Files](https://www.fda.gov/drugs/drug-approvals-and-databases/drugsfda-data-files)
page and unzip it. Only `Products.txt` is needed.

```bash
unzip Dafdat20261110.zip -d /path/to/drugsatfda
```

**2. Make the input list.** Take the `ActiveIngredient` column (the 7th),
without the header, the Windows line endings and the one empty line:

```bash
tail -n +2 /path/to/drugsatfda/Products.txt | cut -f7 | tr -d '\r' | sed '/^$/d' > fda_ingredients.txt
```

This gives 51992 lines, one per product. The script removes the duplicates
itself (2922 unique names after splitting on `;`).

**3. Run the script.** It needs PubChemPy (`pip install pubchempy`, we used
1.0.5). It reads `fda_ingredients.txt` and writes `fda_compounds.csv` in the
current folder.

```bash
python run_throttled.py
```

- Use `run_throttled.py` rather than running `Get_CAS_from_compound_name.py`
  directly. The original script sends requests as fast as it can, and PubChem
  allows at most 5 per second. After a few dozen names PubChem answers
  `429 Too Many Requests`, and the script writes an `Error` row for that name
  (37 of the first 68 names in our test). `run_throttled.py` does not change
  the script. It only makes pubchempy wait 0.25 s between requests and retry
  when PubChem is busy.
- It takes about 1 hour and 15 minutes. If it stops partway, run it again; it starts from
  the beginning.
- The script processes the names in a random order (it goes through a Python
  `set`), so the rows of the CSV come out in a different order each time. The
  content does not depend on the order.
- Check that no row says `Error` (`grep -c "'Error" fda_compounds.csv` should
  print 0). If some do, you do not need to rerun everything. Put only those
  names in a `fda_ingredients.txt` in another folder, run `run_throttled.py`
  there, and replace the `Error` rows with the new ones. For this list, 3
  names got PubChem's `502 Bad Gateway` (which `run_throttled.py` did not
  retry at that time) and were fixed this way. One of them, fluphenazine
  enanthate, added `2746-81-8` to `fda.txt`.

**4. Make fda.txt.**

```bash
python csv_to_fda_txt.py fda_compounds.csv fda.txt
```

PubChem changes over time, so running these steps on another day can give a
few different CAS numbers, even with the same Drugs@FDA file.

## Download the SDF files

The SDF files are not in git. Download them with this command, run from the
repository root:

```bash
python examples/drug_dataset/download_sdf.py \
    --cas examples/drug_dataset/fda_20261110/fda.txt \
    --out data/drugs/fda_20261110 \
    --info data/drugs/fda_20261110/drug_info.csv
```

- PubChem limits how fast you can send requests, so the 1862 drugs take
  at least half an hour (35 minutes when this list was downloaded).
- If it stops partway, running it again starts from the beginning.
  `drug_info.csv` is only written once all the drugs are done.
- Drugs with no 3D structure in PubChem print `[FAIL]` and are skipped, so only
  the drugs that have a 3D structure are kept. The last line then shows fewer
  than 1862 downloaded, and the command exits with an error code. This is
  expected. This list gave **1642 of 1862**, with 220 skipped: mostly the
  biologics, peptides and inorganic salts that PubChem has no conformer for.
  So 1642 is the number of drugs module3 actually docks.

When the download is done, set `DRUG_FOLDER` in the module3 config to
`data/drugs/fda_20261110`. There are far more drugs than in the 43-drug list,
so module3's docking takes much longer.
