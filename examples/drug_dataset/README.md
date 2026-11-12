# drug_dataset

The 43-drug list for module3, used by both the
[Neuroblastoma drug discovery (M1+M3)](../Neuroblastoma_M1andM3/README.md) and the
[Forebrain development (M0 to M3)](../Forebrain_M0toM3/README.md) examples.

| File | What it is |
| --- | --- |
| `cas.txt` | The CAS numbers of the 43 drugs, one per line. The same list as the original scDock tutorial ([`Tutorial/cas.txt`](https://github.com/Andrewneteye4343/scDock/blob/main/Tutorial/cas.txt)), all common approved drugs. |
| `download_sdf.py` | Downloads the 3D structure (SDF) of each drug in `cas.txt` from PubChem. |
| `fda_202509/` | The full list of FDA-approved drugs (1829 CAS numbers) from the original scDock, see [`fda_202509/README.md`](fda_202509/README.md). |
| `fda_20261110/` | The same kind of list, rebuilt from the Drugs@FDA release of 2026-11-10 (1862 CAS numbers), see [`fda_20261110/README.md`](fda_20261110/README.md). |

The SDF files are not in git. Download them with this command, run from the
repository root (it only uses the Python standard library):

```bash
python examples/drug_dataset/download_sdf.py \
    --cas examples/drug_dataset/cas.txt \
    --out data/drugs/sdf43 \
    --info data/drugs/sdf43/drug_info.csv
```

The last line should be `43/43 downloaded`. It creates:

| File | What it is |
| --- | --- |
| `data/drugs/sdf43/<CAS>.sdf` | The 3D structure of each drug. This folder is `DRUG_FOLDER` in the module3 config. |
| `data/drugs/sdf43/drug_info.csv` | A `cas,cid,name` table. It must be inside the drug folder for module3 to find it. module3 names its results with the PubChem CID, and uses this table to map them back to drug names. |

## Use your own drug list

Pass your own file to `--cas`. The format is the same as in the original
scDock: one CAS number per line. A drug with no 3D structure in PubChem prints
`[FAIL]`, and the other drugs are still downloaded.

Some CAS numbers map to a salt or hydrate in PubChem that has no 3D structure.
For example, Lisinopril's `83915-83-7` maps to Lisinopril dihydrate. In that
case the script downloads its parent compound (the main active ingredient)
instead.

## The 43 drugs

| CAS | PubChem CID | Drug |
| --- | --- | --- |
| 103-90-2 | 1983 | Acetaminophen |
| 28981-97-7 | 2118 | Alprazolam |
| 88150-42-9 | 2162 | Amlodipine |
| 26787-78-0 | 33613 | Amoxicillin |
| 50-78-2 | 2244 | Aspirin |
| 29122-68-7 | 2249 | Atenolol |
| 134523-00-5 | 60823 | Atorvastatin |
| 34841-39-9 | 444 | Bupropion |
| 169590-42-5 | 2662 | Celecoxib |
| 83881-51-0 | 2678 | Cetirizine |
| 85721-33-1 | 2764 | Ciprofloxacin |
| 59729-33-8 | 2771 | Citalopram |
| 76-57-3 | 5284371 | Codeine |
| 439-14-5 | 3016 | Diazepam |
| 15307-86-5 | 3033 | Diclofenac |
| 58-73-1 | 3100 | Diphenhydramine |
| 564-25-0 | 54671203 | Doxycycline |
| 75847-73-3 | 5388962 | Enalapril |
| 128196-01-0 | 146570 | Escitalopram |
| 119141-88-7 | 9568614 | Esomeprazole |
| 54910-89-3 | 3386 | Fluoxetine |
| 54-31-9 | 3440 | Furosemide |
| 93479-97-1 | 3476 | Glimepiride |
| 58-93-5 | 3639 | Hydrochlorothiazide |
| 15687-27-1 | 3672 | Ibuprofen |
| 83915-83-7 | 5362119 | Lisinopril |
| 79794-75-5 | 3957 | Loratadine |
| 114798-26-4 | 3961 | Losartan |
| 443-48-1 | 4173 | Metronidazole |
| 57-27-2 | 5288826 | Morphine |
| 22204-53-1 | 156391 | Naproxen |
| 73590-58-6 | 4594 | Omeprazole |
| 111025-46-8 | 4829 | Pioglitazone |
| 50-24-8 | 5755 | Prednisolone |
| 525-66-6 | 4946 | Propranolol |
| 66357-35-5 | 3001055 | Ranitidine |
| 287714-41-4 | 446157 | Rosuvastatin |
| 18559-94-9 | 2083 | Salbutamol |
| 79617-96-2 | 68617 | Sertraline |
| 79902-63-9 | 54454 | Simvastatin |
| 486460-32-6 | 4369359 | Sitagliptin |
| 51-48-9 | 5819 | Thyroxine |
| 27203-92-5 | 33741 | Tramadol |

The names in `drug_info.csv` come from PubChem's compound titles, and three of
them differ from the table above: Glimepiride and Doxycycline appear under
their chemical names, and Ibuprofen appears as `Ibuprofen, (+-)-`.
