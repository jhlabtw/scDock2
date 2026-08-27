# scDock2

The GPU version of scDock — from single-cell data analysis to drug prediction by docking.

scDock2 將原本的 scDock 流程重新整理成一組可重現、可獨立執行的 script：
從 single-cell 資料出發，找出各細胞群/細胞型別對應的候選 target，
再透過 GPU 加速的 docking 運算，最終產出藥物候選的預測與排名。

## 目錄結構

```
scDock2/
├── scripts/
│   ├── module0/
│   │   ├── run_module0.py
│   │   └── run_module0_fresh_machine_test.md   # 從全新機器只跑 module0 的逐步指令
│   ├── module1/
│   │   ├── run_module1.py    # wrapper：呼叫 GPU 容器，不自己做分析
│   │   ├── scDock2_gpu.py    # 真正的實作（跑在 docker-compose.gpu.yaml 裡）
│   │   ├── functions/        # scDock2_gpu.py 用的共用邏輯（load_qc / dr_cluster /
│   │   │                     #   sctype_scoring / annotation / run_liana / plotting ...）
│   │   ├── sctype_marker_db.xlsx
│   │   └── GPU_ENVIRONMENT.md  # module1 GPU 容器的細節、版本 pin 的理由
│   ├── module2/
│   │   ├── run_module2.py     # 串起底下 4 支 script（各自 subprocess 執行）
│   │   ├── GRNinference.py
│   │   ├── processDataAddGRN.py
│   │   ├── RegVelo_analysis.py
│   │   └── KeyTFidentification.py
│   ├── module3/
│   │   ├── run_module3.py     # pipeline 介面（部分函式仍是 NotImplementedError 佔位）
│   │   └── m3main_script/     # 實際在跑的 docking 腳本，獨立於 environment.yml
│   │       ├── run_m3.py              # 進入點：--project / --drug-folder
│   │       ├── receptor_download.py   # protein_list.txt → 下載受體結構
│   │       ├── unidock_runner.py      # Uni-Dock GPU docking
│   │       ├── diffdock_nim_runner.py # NVIDIA BioNeMo DiffDock NIM docking
│   │       ├── extract_pose.py        # 從 docking 結果取 top pose / 分數
│   │       ├── env.yml                # module3 專用 conda 環境（scdock2-m3）
│   │       └── prepare.txt            # 資料擺放方式與執行指令
│   └── run_pipeline.py   # 串 module0~3 跑完整條流程，放在 scripts/ 底下
├── configs/                  # 每個 module 各自的 YAML 設定檔（module0~3）
├── examples/
│   └── toy_dataset/README.md # toy dataset 的下載 + checksum 驗證腳本
├── environment.yml           # conda 環境定義（module0/1(wrapper)/2/3 共用；module1 的分析、module3 的 docking 都不在裡面）
├── docker-compose.gpu.yaml   # module1 專用的 GPU 容器，跟 environment.yml 互不相通（見該檔案開頭註解）
└── LICENSE
```

`scripts/` 底下沒有 package 化的分層——每個 module 一個資料夾，裡面就是平舖的
`.py` 檔，函式邏輯跟 CLI（`argparse` + `main()`）寫在同一支檔案裡，直接
`python scripts/moduleN/run_moduleN.py --help` 就能看怎麼用，跟 module2 原本就有的
`GRNinference.py`/`RegVelo_analysis.py` 等 script 風格一致。兩個例外是
module1（wrapper + 容器內的 `scDock2_gpu.py`/`functions/`，`functions/` 是唯一有
`__init__.py` 的地方）跟 module3（`run_module3.py` 之外另有 `m3main_script/`，
用自己的 `env.yml` 環境），見下方「擴充 module」。

## Pipeline 概念

四個 module 依序執行，每個 module 都是**檔案輸入、檔案輸出**（前一步寫的
`.h5ad`/`.csv`，就是後一步 `-i`/`--adata` 吃的東西），可以各自獨立跑，也可以用
`run_pipeline.py` 一次串完：

1. **module0**（[run_module0.py](scripts/module0/run_module0.py)）— 用
   [kb-python](https://www.kallistobus.tools/)（`kb ref` / `kb count`，
   `--workflow nac`）把原始 fastq 定量成 spliced/unspliced 的 `.h5ad`
   （只做定量，不做 QC/clustering；見下方[一次性設定](#一次性設定reference--範例資料module0)的下載步驟）
2. **module1**（[run_module1.py](scripts/module1/run_module1.py)）— 針對
   module0 的 AnnData 做 single-cell analysis：QC → normalize → PCA → Leiden
   clustering → scType 細胞型別 annotation → LIANA 細胞間通訊分析（GPU/
   rapids-singlecell，真正的實作是
   [scDock2_gpu.py](scripts/module1/scDock2_gpu.py)，
   `run_module1.py` 只負責把它包成跟其他 module 一樣的 `-i/-o/--config` CLI；
   詳見下方「擴充 module」跟 [GPU_ENVIRONMENT.md](scripts/module1/GPU_ENVIRONMENT.md)）。
   module2 只吃它的 clustering 結果，annotation/LIANA 是附加產出，見下方「輸出」
3. **module2**（[run_module2.py](scripts/module2/run_module2.py)）— 四支真的
   在跑的 script（[GRNinference.py](scripts/module2/GRNinference.py) 用
   flashSCENIC 推論 GRN
   → [processDataAddGRN.py](scripts/module2/processDataAddGRN.py) 接上 prior GRN →
   [RegVelo_analysis.py](scripts/module2/RegVelo_analysis.py) 訓練 REGVELOVI 算
   GRN-informed RNA velocity → [KeyTFidentification.py](scripts/module2/KeyTFidentification.py)
   依 out_degree/degree/平均表現量把 GRN 裡的 TF 排名），各自獨立 **subprocess**
   執行（避免 flashscenic/regvelo/scvi 這些較重、彼此可能衝突的套件混在同一個
   process），由 `run_module2.py` 串起來；最終輸出的 `key_TF_table.csv` 就是
   module3 要的候選 target gene 清單
4. **module3**（[run_module3.py](scripts/module3/run_module3.py)）— 把候選
   gene 對應到蛋白結構、呼叫 GPU docking engine 對每個 (target, ligand) pair
   計算 binding score，依 cluster 排名並輸出報表

## 快速開始

`scripts/` 底下都是原始碼，不用 pip 安裝，裝好依賴後直接執行 `.py` 檔即可。
`conda env create -f environment.yml` 是 module0/2/3 唯一支援的環境安裝方式，
每個套件版本都鎖死在實際驗證過能動的組合（regvelo/scvi-tools/torch 之間的版本
互相牽制得很緊，放寬任一個都可能解不出可安裝的組合，見檔案內註解）。

module1 是例外：它的分析本身跑在另一個環境裡（見上面目錄結構跟
[GPU_ENVIRONMENT.md](scripts/module1/GPU_ENVIRONMENT.md)），除了 conda env 之外，
還需要主機上有 `docker`（含 compose plugin）跟一張可用的 GPU；
`run_module1.py` 執行時會自動把 `docker-compose.gpu.yaml` 那個容器啟動起來，
不用手動先 `docker compose up`。

```bash
conda env create -f environment.yml
conda activate scdock2

# 每個 module 都能單獨跑，例如只跑 module1：
python scripts/module1/run_module1.py -i module0_raw.h5ad -o module1_processed.h5ad \
    --config configs/module1_config.yaml

# 或者用 run_pipeline.py 一次跑完 module0~3：
python scripts/run_pipeline.py \
    --module0_config configs/module0_config.yaml \
    --module1_config configs/module1_config.yaml \
    --module2_config configs/module2_config.yaml \
    --ligand_library ligands/library.sdf \
    --module3_config configs/module3_config.yaml \
    --output_dir outputs/run1

# module3 還是 NotImplementedError 佔位，上面那個指令目前一定會在最後一步失敗；
# 只想跑到 module2（key_TF_table.csv）就用 --module 只選 0,1,2，不用傳
# --ligand_library/--module3_config：
python scripts/run_pipeline.py \
    --module 0,1,2 \
    --module0_config configs/module0_config.yaml \
    --module1_config configs/module1_config.yaml \
    --module2_config configs/module2_config.yaml \
    --output_dir outputs/run1
```

`--module` 控制要跑哪幾個（空白或逗號分隔都可，例如 `--module 0 1 2 3`
或 `--module 1,2`；不傳就是全部四個，跟以前一樣串起來）。選到的 module 一律
依 0→1→2→3 順序跑；如果選到的第一個 module 前面沒有接著跑的 module（例如只跑
`--module 1,2` 或 `--module 3`），它的輸入就不會自動接上一步的輸出，改成讀該
module 自己 `--moduleN_config` 裡的欄位（跟單獨執行那個 module 時一樣）：

```bash
# 從已經有的 module1_processed.h5ad 接著跑 module2、module3：
# 先把 configs/module2_config.yaml 的 adata 設成那個檔案的路徑，再跑：
python scripts/run_pipeline.py \
    --module 2,3 \
    --module2_config configs/module2_config.yaml \
    --module3_config configs/module3_config.yaml \
    --ligand_library ligands/library.sdf \
    --output_dir outputs/run1
```

| 選到的第一個 module | 要在它的 config 裡設定 |
| ------ | ---- |
| module1 | `Load_QC_input_files`（+ `Load_QC_input_type: h5ad`），見 [configs/module1_config.yaml](configs/module1_config.yaml) |
| module2 | `adata`，見 [configs/module2_config.yaml](configs/module2_config.yaml) |
| module3 | `input`，見 [configs/module3_config.yaml](configs/module3_config.yaml) |

每支 script 的完整參數見 `--help`（例如 `python scripts/module0/run_module0.py --help`）。

## 一次性設定：reference + 範例資料（module0）

module0 用 [kb-python](https://www.kallistobus.tools/)（`kb ref` / `kb count`，
`--workflow nac`）把原始 fastq 定量。在跑 pipeline 之前，需要先下載 reference，
以及（若要用 `configs/module0_config.yaml` 內建的範例路徑）範例資料集——這些是
一次性下載，pipeline 每次執行不會重做。

**10x Cell Ranger ARC GRCh38-2020-A reference：**

```bash
wget https://cf.10xgenomics.com/supp/cell-atac/refdata-cellranger-arc-GRCh38-2020-A-2.0.0.tar.gz
tar zxvf refdata-cellranger-arc-GRCh38-2020-A-2.0.0.tar.gz
mkdir 10x_arc_grch38_2020_a_2_0_0/
cp refdata-cellranger-arc-GRCh38-2020-A-2.0.0/fasta/genome.fa 10x_arc_grch38_2020_a_2_0_0/
cp refdata-cellranger-arc-GRCh38-2020-A-2.0.0/genes/genes.gtf.gz 10x_arc_grch38_2020_a_2_0_0/
cd 10x_arc_grch38_2020_a_2_0_0/ && gunzip genes.gtf.gz
```

**範例 fastq 資料集（SRR6470906 / SRR6470907）：** 見
`examples/toy_dataset/README.md` 裡的下載 + checksum 驗證腳本。也可以參考
[scripts/module0/run_module0_fresh_machine_test.md](scripts/module0/run_module0_fresh_machine_test.md)——
一份從全新機器 clone repo 開始、只跑 module0 的完整逐步指令。

把 `configs/module0_config.yaml` 的 `reference` / `kb_count` 路徑指到你下載的
位置，之後 `run_module0.py` 會：

1. 跑一次 `kb ref --workflow nac ...` 建 index（`index_path` 已存在時後續執行會跳過）。
2. 每個 sample 各跑一次 `kb count --workflow nac --h5ad --cellranger ...`，
   產出 spliced/unspliced 定量後的 `.h5ad`。
3. 把所有 sample 的結果併成一個 raw AnnData，寫到 `-o` 指定的路徑。

QC/normalize/clustering **不屬於** module0，那是 module1 的工作。

`kb`/`kb-python` 已內建 kallisto/bustools 執行檔，所以
`pip install kb-python`（已在 `environment.yml` 裡）即可，
不需另外裝 kallisto/bustools。

## 設定檔

每個 module 各自對應一份 YAML（比原本一份巢狀大 config 簡單——每支 script
只讀自己那份，也可以完全不傳 `--config` 讓每個步驟用自己的預設值）：

| Module | Config | 內容 |
| ------ | ------ | ---- |
| module0 | [configs/module0_config.yaml](configs/module0_config.yaml)（必填） | `reference`（kb ref 參數）+ `kb_count`（kb count 參數 + `samples` 清單）。 |
| module1 | [configs/module1_config.yaml](configs/module1_config.yaml)（選填） | `scDock2_gpu.py` 自己的扁平 key schema（`Load_QC_*`/`DR_Cluster_*`/`Markers_Annotation_*`/`Run_LIANA_*`……），跟其他 module 的巢狀短 key 風格不同，直接沿用上游、沒有轉譯層；省略的話用 scDock2_gpu.py 內建的預設值（mouse/kidney）。`output_dir` 一律由 `run_module1.py` 依 `-o` 覆寫。`Load_QC_input_files`/`Load_QC_input_type` 只在有傳 `-i` 時才會被覆寫（強制成 h5ad）；沒傳 `-i` 就直接讀 config 裡這兩個 key（必須是容器內看得到的路徑：`/work/...` 或 `/data/...`，且 `Load_QC_input_type` 要是 `h5ad`）。 |
| module2 | [configs/module2_config.yaml](configs/module2_config.yaml)（必填） | `tf_list_path` / `feathers_path` / `motif_path` / `species` / `processing` / `class_key` / `top_n_tfs`。只換掉 `run_module2.py` 自己這層的 flag——底下 4 支真實 script（`GRNinference.py` 等）還是吃它們原本的 CLI flag，不受影響。`adata` 只在沒傳 `--adata` 時才會讀。 |
| module3 | [configs/module3_config.yaml](configs/module3_config.yaml)（選填） | `engine`（docking engine 參數）+ `top_k`；`-l/--ligand_library` 是獨立的檔案路徑 flag，不放在 config 裡。`input` 只在沒傳 `-i/--input` 時才會讀。 |

## 擴充 module

module0/2/3 是同一種形狀：一組純函式（可單獨測試/替換實作）+
`parse_args()`/`main()` 的 CLI，都在 `environment.yml` 這一個環境裡跑。
module2 的 GRN/RegVelo 串接已經是真的在跑的實作；module3 的
`map_genes_to_structures` / `load_ligand_library` / `dock_one` 還是
`NotImplementedError` 佔位。要補實作這幾個 module：

1. 直接在對應的 `run_moduleN.py` 裡實作函式。
2. 若參數形狀有變動，同步更新對應的 `configs/moduleN_config.yaml`。

**module1 是唯一的例外**，不是「一組純函式」，是一支 wrapper：
[run_module1.py](scripts/module1/run_module1.py) 本身不做任何分析，它啟動
`docker-compose.gpu.yaml` 定義的 GPU 容器、把
[scDock2_gpu.py](scripts/module1/scDock2_gpu.py)
丟進去跑，再把結果複製回 `-o`。原因是它需要 rapids-singlecell
等 RAPIDS 套件，這些套件的版本跟 module2 的 regvelo/scvi-tools/torch 直接衝突
（`environment.yml` 開頭有寫），沒辦法待在同一個 Python 環境裡，只能用容器隔開。
要改 module1 的分析邏輯，改的是 `scDock2_gpu.py`/`functions/`，
不是 `run_module1.py`；`run_module1.py` 只有在要換容器啟動方式、輸出檔案處理邏輯時才需要動。

## 輸出

- `run_pipeline.py` 執行完，`--output_dir` 底下會有：
  ```
  module0_raw.h5ad
  module1_processed.h5ad                 ← module2 實際讀的檔案（scType 標註後的 AnnData）
  module1_processed_gpu_extras/          ← module1 的附加產出：markers.csv、sctype_scores.csv、
                                            LIANA 表格與圖、docking_protein_list.csv/.txt 等，
                                            module2/3 不讀這個資料夾
  module2/04_key_tf_identification/key_TF_table.csv   （+ module2 其他子資料夾）
  ranked_candidates.csv    ← 最終結果：每個 cluster 依 docking score 排序的 top-k ligand
  pipeline_timing.txt
  ```

## License

見 [LICENSE](LICENSE)（MIT）。
