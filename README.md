# scDock2

The GPU version of scDock — from single-cell data analysis to drug prediction by docking.

scDock2 將原本的 scDock 流程重新整理成一個可重現、可組裝的 pipeline package：
從 single-cell 資料出發，找出各細胞群/細胞型別對應的候選 target，
再透過 GPU 加速的 docking 運算，最終產出藥物候選的預測與排名。

## 目錄結構

```
scDock2/
├── scdock2/          # 主 package：pipeline 邏輯、CLI、各 module 的核心程式碼
├── configs/          # YAML 設定檔（預設值 + 範例）
├── examples/         # toy dataset，供快速測試/demo
├── docs/             # 使用說明文件
├── tests/            # 單元測試 + 整合測試
├── Dockerfile        # 打包整個執行環境（含 GPU / docking 相關依賴）
└── docker-compose.yml
```

## Pipeline 概念

`scdock2/pipeline.py` 依序呼叫四個 module（目前資料夾暫用 `moduleN_xxx` 佔位命名，
待各模組定案後可重新命名，例如 `module0_quantify`、`module1_sc_analysis`、
`module2_grn_velocity`、`module3_docking`）：

1. **module0** — 用 [kb-python](https://www.kallistobus.tools/)（`kb ref` / `kb count`，
   `--workflow nac`）把原始 fastq 定量成 spliced/unspliced 的 `.h5ad`
   （只做定量，不做 QC/clustering；見 `docs/usage.md` 的下載步驟）
2. **module1** — 針對 module0 的 AnnData 做 single-cell analysis：
   QC → normalize → HVG → PCA → clustering（scanpy）
3. **module2** — 四支真的在跑的 script（`GRNinference.py` 用 flashSCENIC 推論 GRN
   → `processDataAddGRN.py` 接上 prior GRN → `RegVelo_analysis.py` 訓練 REGVELOVI
   算 GRN-informed RNA velocity → `KeyTFidentification.py` 依 out_degree/degree/
   平均表現量把 GRN 裡的 TF 排名），各自獨立 subprocess 執行（避免 flashscenic/
   regvelo/scvi 這些較重、彼此可能衝突的套件混在同一個 process），由
   `module2_xxx/run_pipeline.py` 串起來；`identify_candidate_targets` 讀取
   `KeyTFidentification.py` 的輸出表，回傳給 module3 的候選 target gene 清單
4. **module3** — 把候選 gene 對應到蛋白結構、呼叫 GPU docking engine 對每個
   (target, ligand) pair 計算 binding score，依 cluster 排名並輸出報表

每個 module 都是獨立 sub-package（邏輯寫在 `core.py` 的純函式裡，而非獨立 script），
方便單元測試、替換實作，也方便日後平行化或換成其他 docking engine。

## 快速開始

### 使用 Docker（建議，含 GPU 依賴）

```bash
docker build -t scdock2 .
docker run --rm --gpus all -v $(pwd)/examples/toy_dataset:/data scdock2 \
    --config configs/example_config.yaml
```

### 本地安裝

```bash
conda env create -f environment.yml
conda activate scdock2
python -m scdock2.cli --config configs/default_config.yaml
```

## 設定檔

所有可調參數（輸入路徑、cluster 參數、docking engine 設定、輸出路徑…）集中在
`configs/*.yaml`，由 `scdock2/config.py` 讀取並驗證後傳給 pipeline。

## 測試

```bash
pytest tests/
```

## License

見 [LICENSE](LICENSE)（MIT）。
