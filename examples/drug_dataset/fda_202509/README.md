# fda_202509

FDA 核准藥物的完整藥單，1829 個 CAS 號碼，一行一個（`fda.txt`）。來自原版 scDock 的
[`FDA_parent_compounds_202509`](https://github.com/Andrewneteye4343/scDock/tree/main/FDA_parent_compounds_202509)，
依其 MIT 授權收錄，授權全文見 `LICENSE`。

| 項目 | 內容 |
| --- | --- |
| 來源 | [FDA Drugs Database](https://www.fda.gov/drugs/drug-approvals-and-databases/drugsfda-data-files)，2025-09-02 版（2025-09-04 取得） |
| 內容 | 每個藥物的 **parent compound**（主要活性成分）的 CAS 號碼。原版 scDock 用 PubChem 把 FDA 清單上的藥名對到 parent compound，因為 docking 需要的是主要活性成分 |
| 檔案 | `fda.txt`，和 `../cas.txt` 一樣的格式 |

藥名與 parent compound 的完整對照表（`FDA_202509_compounds.xlsx`）沒有放進來，需要時見原版 scDock。

## 下載 SDF

和 43 個藥的做法一樣，SDF 檔不放進 git，用下面的指令下載（在 repo 根目錄執行）：

```bash
python examples/drug_dataset/download_sdf.py \
    --cas examples/drug_dataset/fda_202509/fda.txt \
    --out data/drugs/fda \
    --info data/drugs/fda/drug_info.csv
```

- PubChem 有請求頻率限制，1829 個藥至少要半小時以上。
- 中斷後重跑會從頭下載，`drug_info.csv` 只在全部跑完才寫出。
- PubChem 沒有 3D 結構的藥物會印出 `[FAIL]` 並跳過，所以最後一行不會是 `1829/1829`，指令也會以錯誤碼結束，這是正常的。

下載完把 module3 config 的 `DRUG_FOLDER` 設成 `data/drugs/fda`。藥物數量是 43 個藥單的四十多倍，module3 的 docking 時間也會跟著拉長。
