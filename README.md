# scDock2

The GPU version of scDock — from single-cell data analysis to drug prediction by docking.

scDock2 將原本的 [scDock](https://github.com/Andrewneteye4343/scDock) 流程重新整理成一組可重現、可獨立執行的 script：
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
│   │   ├── run_module3.py     # wrapper：docker login + 啟動 DiffDock NIM 容器，
│   │   │                      #   等它 ready 再呼叫 m3main_script/run_m3.py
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
`__init__.py` 的地方）跟 module3（`run_module3.py` 本身也是 wrapper，實際
docking pipeline 在 `m3main_script/`，用自己的 `env.yml` 環境），見下方「擴充
module」。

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
   依 out_degree/degree/平均表現量把 GRN 裡的 TF 排名，輸出 `key_TF_table.csv`），
   各自獨立 **subprocess** 執行（避免 flashscenic/regvelo/scvi 這些較重、彼此
   可能衝突的套件混在同一個 process），由 `run_module2.py` 串起來
4. **module3**（[run_module3.py](scripts/module3/run_module3.py)）— 候選
   target gene 清單其實來自 module1 的 LIANA 產出
   （`docking_protein_list.txt`，見上面「輸出」），不是 module2 的
   `key_TF_table.csv`。`run_module3.py` 先 `docker login`/啟動 DiffDock NIM
   容器並等它 ready，再跑 `m3main_script/run_m3.py`：對每個候選蛋白下載受體結構
   → DiffDock NIM 對整個 ligand 庫做 batch docking → 取 top 20% pose →
   Uni-Dock 做 GPU 本地 refinement

## 快速開始

`scripts/` 底下都是原始碼，不用 pip 安裝，裝好依賴後直接執行 `.py` 檔即可。
`conda env create -f environment.yml` 是 module0/1（wrapper）/2/3 唯一支援的環境安裝方式，
每個套件版本都鎖死在實際驗證過能動的組合（regvelo/scvi-tools/torch 之間的版本
互相牽制得很緊，放寬任一個都可能解不出可安裝的組合，見檔案內註解）。

module1 是例外：它的分析本身跑在另一個環境裡（見上面目錄結構跟
[GPU_ENVIRONMENT.md](scripts/module1/GPU_ENVIRONMENT.md)），除了 conda env 之外，
還需要主機上有 `docker`（含 compose plugin）跟一張可用的 GPU；
`run_module1.py` 執行時會自動把 `docker-compose.gpu.yaml` 那個容器啟動起來，
不用手動先 `docker compose up`。

這個容器執行完 module1 後**不會自動關閉**，會繼續留著待機（`sleep infinity`），
這是刻意的：容器閒置時不會持續佔用 GPU 顯存，留著才能讓下一次執行跳過約 5
分鐘的套件安裝時間（見 [run_module1.py](scripts/module1/run_module1.py) 內的
註解）。如果要手動關閉，釋放它佔用的資源：
```bash
docker compose -f docker-compose.gpu.yaml down
```

module2 需要下載 GRN 推論相關檔案, 並把這些檔案路徑寫入 Module2 config file 中，TF list 可以至 [SCENICprotocol](https://github.com/aertslab/SCENICprotocol) 進行下載，或是取用由該處下載的範例檔  `./examples/scenic_dataset` 中取用
```bash
# Get the GRN inference requirement files
## Feather file download
wget https://resources.aertslab.org/cistarget/databases/homo_sapiens/hg38/refseq_r80/mc_v10_clust/gene_based/hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather
wget https://resources.aertslab.org/cistarget/databases/homo_sapiens/hg38/refseq_r80/mc_v10_clust/gene_based/hg38_500bp_up_100bp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather
# Check the file content
wget https://resources.aertslab.org/cistarget/databases/homo_sapiens/hg38/refseq_r80/mc_v10_clust/gene_based/hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather.sha1sum.txt
wget https://resources.aertslab.org/cistarget/databases/homo_sapiens/hg38/refseq_r80/mc_v10_clust/gene_based/hg38_500bp_up_100bp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather.sha1sum.txt

# tbl 檔
wget https://resources.aertslab.org/cistarget/motif2tf/motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl
```

module3 也需要事先準備：它會啟動 NVIDIA 的 DiffDock NIM 容器，需要一組 NGC API
key 才能 `docker login`/拉取 image。在跑 module3 之前，先到
https://org.ngc.nvidia.com/account/api-key 申請一組 key，然後二選一填法：

- **環境變數（推薦，key 不落地在檔案裡）：** 執行前 `export NGC_API_KEY=<your key>`，
  [configs/module3_config.yaml](configs/module3_config.yaml) 的 `NGC_API_KEY`
  維持預設的空字串 `""` 不用動，`run_module3.py` 會自動改讀環境變數。
- **寫進 config 檔：** 把 `NGC_API_KEY: ""` 改成
  `NGC_API_KEY: "<your key>"`。這樣 key 會以明文存在檔案裡——若這份 repo 有
  版控或會分享出去，記得別把改完的檔案 commit/上傳出去。

`NGC_API_KEY` 只有在 config 裡**真的填了值**時才會蓋掉環境變數；留空字串
`""`（預設值）或還是註解裡展示用的 `<Your API Key>` 佔位字串，都會被當成沒填，
一律 fallback 去讀環境變數。

```bash
conda env create -f environment.yml
conda activate scdock2

# 每個 module 都能單獨跑，例如只跑 module1：
python scripts/module1/run_module1.py -i module0_raw.h5ad -o module1_processed.h5ad \
    --config configs/module1_config.yaml

# 或者用 run_pipeline.py 一次跑完 module0~3：
# （module3 需要 NGC API key，先在 configs/module3_config.yaml 填好 NGC_API_KEY/
#   DRUG_FOLDER，或直接 export NGC_API_KEY=<your key>）
python scripts/run_pipeline.py \
    --module0_config configs/module0_config.yaml \
    --module1_config configs/module1_config.yaml \
    --module2_config configs/module2_config.yaml \
    --module3_config configs/module3_config.yaml \
    --output_dir outputs/run1

# 只想跑到 module2（key_TF_table.csv）就用 --module 只選 0,1,2，不用傳
# --module3_config：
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
module 自己 `--moduleN_config` 裡的欄位（跟單獨執行那個 module 時一樣）。module3
比較特別：它接的其實是 module1 的產出，不是緊鄰它的 module2，所以只要這次
`--module` 選擇裡沒有包含 module1，就一定要在 `--module3_config` 裡自己填好
`PROJECT_FOLDER`（NGC_API_KEY/DRUG_FOLDER 則不管有沒有 module1 都一定要填）：

```bash
# 從已經有的 module1_processed.h5ad 接著跑 module2、module3：
# 先把 configs/module2_config.yaml 的 adata 設成那個檔案的路徑，
# 並把 configs/module3_config.yaml 的 PROJECT_FOLDER 設成一個已經放好
# protein_list.txt 的資料夾（因為這次選擇沒有 module1，不會自動幫你建），再跑：
python scripts/run_pipeline.py \
    --module 2,3 \
    --module2_config configs/module2_config.yaml \
    --module3_config configs/module3_config.yaml \
    --output_dir outputs/run1
```

| 選到的第一個 module | 要在它的 config 裡設定 |
| ------ | ---- |
| module1 | `Load_QC_input_files`（+ `Load_QC_input_type`，必須明確填成 `h5ad`/`10x`/`multi10x`/`h5`/`txt` 其中一種——漏填會直接報錯，不會偷偷當成 `multi10x`），見 [configs/module1_config.yaml](configs/module1_config.yaml) |
| module2 | `adata`，見 [configs/module2_config.yaml](configs/module2_config.yaml) |
| module3（且這次 `--module` 沒有選 module1） | `PROJECT_FOLDER`，見 [configs/module3_config.yaml](configs/module3_config.yaml) |

每支 script 的完整參數見 `--help`（例如 `python scripts/module0/run_module0.py --help`）。

### 沒有 Docker 的主機（HPC / Slurm）

以上都假設主機有 Docker。如果是在 job 本身就跑在容器裡、沒有 `docker` 指令的叢集上
（例如 Slurm + Pyxis），可以設定下列環境變數，讓 module1/module3 不經過 Docker 執行。
都不設的話，行為跟上面描述的完全一樣。

| 環境變數 | Module | 作用 |
| ------ | ---- | ---- |
| `SCDOCK_MODULE1_CONDA_ENV` | 1 | module1 的 GPU 分析改用這個預先裝好 GPU 套件的 conda env 跑（`conda run -n`），不啟動 Docker 容器。 |
| `SCDOCK_MODULE3_EXTERNAL_NIM` | 3 | 設任意非空值：改用自己在**同一個 node** 上另外啟動的 DiffDock NIM，跳過 `docker login`、啟動與關閉 NIM，也不需要 `NGC_API_KEY`。 |
| `SCDOCK_DIFFDOCK_NIM_BASE_URL` | 3 | 外部 NIM 的位址，預設 `http://localhost:8000`；共用 node 上 8000 可能被別人佔用時改用其他 port。 |
| `SCDOCK_M3_PREFETCH` | 3 | 設成 `1` 時，在目前 gene 做 pose 擷取與 Uni-Dock 時，先送出下一個 gene 的 DiffDock。 |

```bash
export SCDOCK_MODULE1_CONDA_ENV=scdock2_gpu_m1
export SCDOCK_MODULE3_EXTERNAL_NIM=1
export SCDOCK_DIFFDOCK_NIM_BASE_URL=http://localhost:8010
python scripts/run_pipeline.py --module 1,3 \
    --module1_config configs/module1_config.yaml \
    --module3_config configs/module3_config.yaml \
    --output_dir outputs/run1
```

注意：
- `SCDOCK_DIFFDOCK_NIM_BASE_URL` 只能跟 `SCDOCK_MODULE3_EXTERNAL_NIM` 一起改。Docker 模式下
  wrapper 一律把自己的 NIM 開在 8000，改成別的位址會讓它一直等錯的 port，直到 30 分鐘 timeout。
- 只有一張 GPU 時不要開 `SCDOCK_M3_PREFETCH`：只有 NIM 有自己的 GPU 時才會變快；同一張卡上
  NIM 跟 Uni-Dock 會互搶（可能 OOM），而且各 gene 時間互相重疊，加總會對不上總執行時間。

module3 某個蛋白失敗（找不到結構、多個 PDB，或 DiffDock/Uni-Dock 失敗）時會**跳過該蛋白**
繼續跑其他的，最後列出被跳過的清單並寫進 timing 檔；只有全部蛋白都失敗時才會以錯誤結束。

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
| module1 | [configs/module1_config.yaml](configs/module1_config.yaml)（選填） | `scDock2_gpu.py` 自己的扁平 key schema（`Load_QC_*`/`DR_Cluster_*`/`Markers_Annotation_*`/`Run_LIANA_*`……），跟其他 module 的巢狀短 key 風格不同，直接沿用上游、沒有轉譯層；省略的話用 scDock2_gpu.py 內建的預設值（mouse/kidney）。`output_dir` 一律由 `run_module1.py` 依 `-o` 覆寫。`Load_QC_input_files`/`Load_QC_input_type` 只在有傳 `-i` 時才會被覆寫（強制成 `h5ad`）；沒傳 `-i` 就直接讀 config 裡這兩個 key——`Load_QC_input_files` 必須是容器內看得到的路徑（`/work/...` 或 `/data/...`），`Load_QC_input_type` 可以是 `h5ad`/`10x`/`multi10x`/`h5`/`txt` 其中一種，且現在一定要明確填，漏填會直接報錯（不會再偷偷當成 `multi10x`）。 |
| module2 | [configs/module2_config.yaml](configs/module2_config.yaml)（必填） | `tf_list_path` / `feathers_path` / `motif_path` / `species` / `processing` / `class_key` / `top_n_tfs`。只換掉 `run_module2.py` 自己這層的 flag——底下 4 支真實 script（`GRNinference.py` 等）還是吃它們原本的 CLI flag，不受影響。`adata` 只在沒傳 `--adata` 時才會讀。 |
| module3 | [configs/module3_config.yaml](configs/module3_config.yaml)（必填） | `NGC_API_KEY`（也可以改用環境變數 `NGC_API_KEY`，不寫進檔案裡）、`DRUG_FOLDER`（ligand `.sdf` 資料夾）一定會讀；`PROJECT_FOLDER` 只在 `--module 3` 沒有跟 module1 一起選、也沒傳 `--project` 時才會讀。 |

## 擴充 module

module0/2 是同一種形狀：一組純函式（可單獨測試/替換實作）+
`parse_args()`/`main()` 的 CLI，都在 `environment.yml` 這一個環境裡跑。
module2 的 GRN/RegVelo 串接已經是真的在跑的實作。要補實作 module0/module2：

1. 直接在對應的 `run_moduleN.py` 裡實作函式。
2. 若參數形狀有變動，同步更新對應的 `configs/moduleN_config.yaml`。

**module1、module3 是例外**，不是「一組純函式」，是 wrapper：

- [run_module1.py](scripts/module1/run_module1.py) 本身不做任何分析，它啟動
  `docker-compose.gpu.yaml` 定義的 GPU 容器、把
  [scDock2_gpu.py](scripts/module1/scDock2_gpu.py)
  丟進去跑，再把結果複製回 `-o`。原因是它需要 rapids-singlecell
  等 RAPIDS 套件，這些套件的版本跟 module2 的 regvelo/scvi-tools/torch 直接衝突
  （`environment.yml` 開頭有寫），沒辦法待在同一個 Python 環境裡，只能用容器隔開。
  要改 module1 的分析邏輯，改的是 `scDock2_gpu.py`/`functions/`，
  不是 `run_module1.py`；`run_module1.py` 只有在要換容器啟動方式、輸出檔案處理邏輯時才需要動。
- [run_module3.py](scripts/module3/run_module3.py) 本身也不做 docking，它
  `docker login`/啟動 DiffDock NIM 容器、等它 ready，再呼叫
  `m3main_script/run_m3.py`（自己的 `env.yml` 環境，見
  [prepare.txt](scripts/module3/m3main_script/prepare.txt)）。要改 docking
  邏輯本身，改的是 `m3main_script/` 底下的腳本，不是 `run_module3.py`；
  `run_module3.py` 只有在要換容器啟動方式時才需要動。

## 輸出

- `run_pipeline.py` 執行完，`--output_dir` 底下會有：
  ```
  module0_raw.h5ad
  module1_processed.h5ad                 ← module2 的 GRNinference.py/KeyTFidentification.py 讀的
                                            檔案（.X 是 RAW counts、完整基因集；.obs 帶 scType/leiden
                                            標註）
  module1_processed_hvg.h5ad             ← module2 的 processDataAddGRN.py 讀的檔案（.X 是
                                            log1p/HVG/scaled，PCA/neighbors/UMAP 已算好）
  module1_processed_gpu_extras/          ← module1 的附加產出：markers.csv、sctype_scores.csv、
                                            LIANA 表格與圖、docking_protein_list.csv/.txt 等
                                            （module3 只讀其中的 docking_protein_list.txt，見下）
  module2/04_key_tf_identification/key_TF_table.csv   （+ module2 其他子資料夾）
  module3/                               ← module3 的 project folder
    protein_list.txt                     ← 從 module1_processed_gpu_extras/docking_protein_list.txt
                                            複製過來改檔名（原檔留在 module1_processed_gpu_extras/
                                            不動；只在這次 --module 有包含 module1 時才會建立；
                                            單獨跑 module3 則是使用者自己在 --module3_config 指定的
                                            PROJECT_FOLDER，不會長在這裡）
    protein/, diffdock_results/          ← run_m3.py 自己寫的受體結構、docking 結果（最終結果）
  pipeline_timing.txt
  ```

## License

見 [LICENSE](LICENSE)（MIT）。
