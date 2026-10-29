# drug_dataset

module3 用的 43 個藥物清單，[Neuroblastoma_M1andM3](../Neuroblastoma_M1andM3/README.md) 和
[Forebrain_M0toM3](../Forebrain_M0toM3/README.md) 兩個範例都用這一份。

| 檔案 | 說明 |
| --- | --- |
| `cas.txt` | 43 個藥物的 CAS 號碼，一行一個。和原版 scDock 的教學藥單 [`Tutorial/cas.txt`](https://github.com/Andrewneteye4343/scDock/blob/main/Tutorial/cas.txt) 相同，都是常見的上市藥 |
| `download_sdf.py` | 依 `cas.txt` 從 PubChem 下載每個藥物的 3D 結構（SDF） |
| `fda_202509/` | FDA 核准藥物的完整藥單（1829 個 CAS），來自原版 scDock，見 [`fda_202509/README.md`](fda_202509/README.md) |

SDF 檔不放進 git，用下面的指令下載（在 repo 根目錄執行，只用 Python 標準庫）：

```bash
python examples/drug_dataset/download_sdf.py \
    --cas examples/drug_dataset/cas.txt \
    --out data/drugs/sdf43 \
    --info data/drugs/sdf43/drug_info.csv
```

最後一行要是 `43/43 downloaded`。產生的檔案：

| 檔案 | 說明 |
| --- | --- |
| `data/drugs/sdf43/<CAS>.sdf` | 每個藥物一個 3D 結構，這個資料夾就是 module3 config 的 `DRUG_FOLDER` |
| `data/drugs/sdf43/drug_info.csv` | `cas,cid,name` 對照表，要放在藥物資料夾裡 module3 才讀得到。module3 的結果檔名用的是 PubChem CID，用這張表對回藥名 |

## 換成自己的藥單

把 `--cas` 換成你自己的檔案即可，格式和原版 scDock 一樣：一行一個 CAS 號碼。下載不到 3D 結構
的藥物會印出 `[FAIL]`，其他藥物照樣下載。

有些 CAS 號碼在 PubChem 對到的是鹽類或水合物，沒有 3D 結構。例如 Lisinopril 的
`83915-83-7` 對到的是 Lisinopril dihydrate。遇到這種情況，腳本會自動改下載它的 parent
compound（主要的活性成分）。

## 43 個藥物

| CAS | PubChem CID | 藥物 |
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

`drug_info.csv` 的藥名取自 PubChem 的 compound title，有三個和上表不同：Glimepiride 和
Doxycycline 顯示的是化學名，Ibuprofen 顯示為 `Ibuprofen, (+-)-`。
