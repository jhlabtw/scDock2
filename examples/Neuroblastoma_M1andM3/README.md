# Neuroblastoma (GSE147766)：只跑 module1 + module3

用一組公開的神經母細胞瘤 scRNA-seq 資料，從 GEO 下載開始，跑 module1（QC → 分群 →
scType 註解 → LIANA 高/低風險比較）找出候選蛋白，再用 module3 把 43 個常用藥物對這些蛋白做
docking。module0、module2 不跑。

下面「預期結果」的數字，來自用這兩份 config 實際跑過的一次參考執行（單張 GPU）。

## 資料

| 項目 | 內容 |
| --- | --- |
| GEO | [GSE147766](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE147766) — *The immune cell atlas of human neuroblastoma* |
| 文獻 | PubMed [35688160](https://pubmed.ncbi.nlm.nih.gov/35688160/)、[39217332](https://pubmed.ncbi.nlm.nih.gov/39217332/) |
| 物種 / 平台 | Human / 10x Genomics（GPL18573） |
| 樣本 | 19 個腫瘤樣本（NB01 … NB37），共 86,280 個細胞 |
| 分組 | `risk`：High 13、Low 5、Intermediate 1（LIANA 只比較 Low vs High） |

## 這個資料夾

```
Neuroblastoma_M1andM3/
├── README.md
├── config/
│   ├── module1_config.yaml
│   └── module3_config.yaml
└── figures/                  # 參考執行的 module1 輸出（不含 h5ad），可以拿來對照
    ├── module1_processed_gpu_extras/
    └── pipeline_timing.txt
```

資料、藥物和完整輸出都很大，不放進 git，依下面步驟自己下載、產生。

config 裡的路徑都是相對於 repo 根目錄：

| 放什麼 | 位置 |
| --- | --- |
| scRNA-seq 資料 | `data/GSE147766/` |
| 藥物 | `data/drugs/sdf43/` |
| 輸出 | `outputs/Neuroblastoma_M1andM3/` |

`data/` 和 `outputs/` 都已經列在 `.gitignore` 裡。`data/` 也是 module1 GPU 容器預設會掛載的資料夾，
放在這裡容器才讀得到。

## Step 0：環境

需要準備：

| 項目 | 說明 |
| --- | --- |
| GPU | 一張 NVIDIA GPU；module1 的分析和 module3 的 DiffDock 都跑在 GPU 上 |
| Docker | 含 compose plugin，以及 [NVIDIA Container Toolkit](https://docs.nvidia.com/datacenter/cloud-native/container-toolkit/latest/install-guide.html)（讓 Docker 容器用得到 GPU） |
| conda | 用來建立 `scdock2` 環境 |
| NGC API key | module3 要用來下載 DiffDock 容器，到 https://org.ngc.nvidia.com/account/api-key 免費申請 |
| 磁碟 | 原始資料與轉檔約 1 GB；輸出的 h5ad 共約 3.5 GB |

取得程式碼、建立環境：

```bash
git clone https://github.com/jhlabtw/scDock2.git
cd scDock2
conda env create -f environment.yml
conda activate scdock2
```

確認 Docker 用得到 GPU。這行要印出 GPU 資訊；如果出現 `could not select device driver`，代表
NVIDIA Container Toolkit 還沒裝好：

```bash
docker run --rm --gpus all ubuntu nvidia-smi
```

以下指令（包括最後的 `run_pipeline.py`）都要在 repo 根目錄 `scDock2/` 執行，config 裡的
相對路徑才會對。下面的轉檔腳本也用 `scdock2` 這個環境。

## Step 1：下載 scRNA-seq 資料並轉成 10x 格式

GEO 只提供一個 `GSE147766_RAW.tar`（約 147 MB），裡面每個樣本一個
`GSM*_NB*.count.csv.gz`，格式是「基因 × 細胞」的計數表。module1 的 `multi10x`
要的是「每個樣本一個資料夾，內含 `barcodes.tsv.gz` / `features.tsv.gz` / `matrix.mtx.gz`」，
所以要先轉檔。

```bash
mkdir -p data/GSE147766/geo_raw
wget -O data/GSE147766/GSE147766_RAW.tar \
    https://ftp.ncbi.nlm.nih.gov/geo/series/GSE147nnn/GSE147766/suppl/GSE147766_RAW.tar
tar -xf data/GSE147766/GSE147766_RAW.tar -C data/GSE147766/geo_raw
ls data/GSE147766/geo_raw | wc -l     # 19
```

轉檔腳本：

```bash
cat > data/GSE147766/csv_to_10x.py <<'EOF'
"""Convert GSE147766 per-sample count CSVs (genes x cells) into a multi10x tree."""
import glob
import gzip
import os
import sys

import pandas as pd
import scipy.io
import scipy.sparse

src, dst = sys.argv[1], sys.argv[2]

for path in sorted(glob.glob(os.path.join(src, "GSM*_NB*.count.csv.gz"))):
    sample = os.path.basename(path).split("_")[1].split(".")[0]  # GSM4445608_NB01.count.csv.gz -> NB01
    out = os.path.join(dst, sample)
    os.makedirs(out, exist_ok=True)

    df = pd.read_csv(path, index_col=0)  # rows = genes, columns = cell barcodes
    mat = scipy.sparse.csr_matrix(df.values.astype("int32"))

    with gzip.open(os.path.join(out, "matrix.mtx.gz"), "wb") as f:
        scipy.io.mmwrite(f, mat, field="integer")
    with gzip.open(os.path.join(out, "features.tsv.gz"), "wt") as f:
        for gene in df.index:
            f.write(f"{gene}\t{gene}\tGene Expression\n")
    with gzip.open(os.path.join(out, "barcodes.tsv.gz"), "wt") as f:
        f.write("\n".join(df.columns) + "\n")

    print(f"{sample}: {df.shape[0]} genes x {df.shape[1]} cells")
EOF

python data/GSE147766/csv_to_10x.py data/GSE147766/geo_raw data/GSE147766/raw10x
```

會印出 19 行，NB01–NB26 是 33,868 個基因，NB34、NB37 是 32,966 個基因，細胞數加起來是
86,280。這樣轉出來的內容和參考執行用的 `raw10x` 逐一比對過，完全相同。

接著建立 metadata。第一欄 `sample` 要和 `raw10x/` 底下的資料夾名稱一致，module1 會用它把
其他欄位併進每個細胞；`risk` 就是 LIANA 比較用的分組欄位。內容取自 GEO 每個 GSM 的
characteristics：

```bash
cat > data/GSE147766/meta_scdock2.csv <<'EOF'
sample,gsm,age,risk,tumor_type
NB01,GSM4445608,4,Low,Primary
NB02,GSM4445609,18,Low,Primary
NB09,GSM4445610,82,High,Recurrence
NB11,GSM4445611,138,High,Recurrence
NB12,GSM4445612,101,High,Primary
NB13,GSM4445613,48,High,Recurrence
NB15,GSM4445614,76,High,Primary
NB16,GSM4445615,23,High,Primary
NB17,GSM4445616,63,High,Primary
NB18,GSM4445617,111,High,Primary
NB19,GSM4445618,6,Low,Primary
NB20,GSM4445619,83,High,Primary
NB21,GSM4445620,93,High,Primary
NB22,GSM4445621,33,High,Primary
NB23,GSM4445622,7,Intermediate,Primary
NB24,GSM4445623,128,High,Primary
NB26,GSM4445624,4,Low,Primary
NB34,GSM6058205,100,High,Recurrence
NB37,GSM6058206,60,Low,Primary
EOF
```

轉完後 `geo_raw/` 和 `GSE147766_RAW.tar` 就用不到了，可以刪掉。

## Step 2：下載 43 個藥物（SDF）

這 43 個藥物和原版 scDock 的教學藥單相同，CAS 號碼放在
[`examples/drug_dataset/cas.txt`](../drug_dataset/cas.txt)。用下面的指令從 PubChem 下載每個藥物的
3D 結構（SDF）：

```bash
python examples/drug_dataset/download_sdf.py \
    --cas examples/drug_dataset/cas.txt \
    --out data/drugs/sdf43 \
    --info data/drugs/sdf43/drug_info.csv
```

最後一行要是 `43/43 downloaded`。產生的檔案：

- `data/drugs/sdf43/<CAS>.sdf`：每個藥物一個檔案，就是 module3 config 的 `DRUG_FOLDER`。
- `data/drugs/sdf43/drug_info.csv`：`cas,cid,name` 對照表。docking 結果的檔名用的是 PubChem
  **CID**（例如 `1983_rank1.sdf`），用這張表對回藥名。

43 個藥物的完整清單、腳本怎麼處理下載不到 3D 結構的藥物，以及怎麼換成自己的藥單，見
[examples/drug_dataset/README.md](../drug_dataset/README.md)。

## Step 3：確認 config

照上面的位置下載的話，config 不用改。三個路徑欄位：

| Config | 欄位 | 值 |
| --- | --- | --- |
| module1 | `Load_QC_input_files` | `./data/GSE147766/raw10x` |
| module1 | `Load_QC_metadata_file` | `./data/GSE147766/meta_scdock2.csv` |
| module3 | `DRUG_FOLDER` | `./data/drugs/sdf43` |

資料想放在別的地方，就改這三個欄位。module1 的兩個路徑必須在 repo 底下，或在 `$SCDOCK_DATA`
指向的資料夾底下，因為 GPU 容器只掛載這兩個地方。

module1 config 裡的 `output_dir: "/out/GSE147766_gpu"` 不用改，`run_pipeline.py` 會用
`--output_dir` 蓋掉它。module3 的 `PROJECT_FOLDER` 留空即可，因為有跑 module1，pipeline
會自己建好。`NGC_API_KEY` 也留空，改用環境變數。

這份範例和 repo 預設 config（小鼠腎臟）不同的主要設定：

| 設定 | 值 |
| --- | --- |
| `Load_QC_input_type` | `multi10x` |
| `Load_QC_species` | `human` |
| `Normalization_Scale_nVariableFeatures` | `3000` |
| `Run_Integration_run_integration` | `false` |
| `Markers_Annotation_tissue_type` | `Neuroblastoma` |
| `Run_LIANA_resource` | `consensus` |
| `Run_LIANA_multigroup` / `group_key` / `groups` | `true` / `risk` / `["Low", "High"]` |
| `Run_LIANA_comparison_type` | `directional`（只留在 High 比較強的 L-R pair） |

## Step 4：執行

```bash
export NGC_API_KEY=<your key>

python scripts/run_pipeline.py \
    --module 1,3 \
    --module1_config examples/Neuroblastoma_M1andM3/config/module1_config.yaml \
    --module3_config examples/Neuroblastoma_M1andM3/config/module3_config.yaml \
    --output_dir outputs/Neuroblastoma_M1andM3
```

參考執行（單張 GPU）的時間：

| 步驟 | 時間 |
| --- | --- |
| module1 | 1 分 31 秒 |
| module3（11 個蛋白 × 43 個藥物） | 18 分 7 秒 |
| 合計 | 19 分 38 秒 |

module1 第一次執行還要另外加上 GPU 容器安裝套件的時間（約 5 分鐘）。

## 預期結果

以下是參考執行的結果。你的數字可能會有些微不同：GPU 上的 Leiden 分群和 DiffDock 都有隨機性，
cluster 數、各細胞型別的數量、選出的蛋白，以及藥物的排名都可能略有差異，這是正常的。QC 前後
的細胞數和基因數不受影響，應該完全相同，可以用來確認資料有沒有準備對。

### module1

| 項目 | 結果 |
| --- | --- |
| QC 前 → 後 | 86,280 → 80,357 個細胞；33,868 → 25,130 個基因 |
| 分群 | Leiden，resolution 1.0，PC 50 → 47 個 cluster |
| scType 細胞型別 | T cell 29,594、Neuroendocrine tumor cell 17,504、NK cell 6,148、Monocyte 4,642、B cell 4,601、Mesenchyme 4,595、Macrophage 4,310、Endothelial cell 3,317、Unknown 3,057、Fibroblast 1,494、Schwann cell 646、Plasmacytoid dendritic cell 437、Neuron 12 |
| LIANA | Low vs High，用了 77,733 個細胞（Intermediate 的 NB23 不納入），12 種細胞型別 |
| 候選蛋白 | top 20 L-R pair 去重後是 6 組 pair、11 個蛋白 |

`top20_LR_multiGroup.csv` 裡的 6 組 L-R pair（都是在 High 比較強）：

| source → target | ligand → receptor |
| --- | --- |
| Unknown → NK cell | B2M → KLRD1 |
| Schwann cell → Macrophage | VIM → CD44 |
| Endothelial cell → NK cell | LGALS1 → PTPRC |
| NK cell → Schwann cell | TGFB1 → ITGB8 |
| Endothelial cell → Schwann cell | APP → CD74 |
| NK cell → NK cell | HLA-B → KLRD1 |

`docking_protein_list.txt`（module3 的輸入）：
`KLRD1, APP, B2M, CD44, CD74, HLA-B, ITGB8, LGALS1, PTPRC, TGFB1, VIM`

### module3

每個蛋白都做一樣的流程：

1. 從 AlphaFold 下載受體結構（`protein/<GENE>/`）。
2. 43 個藥物全部用 DiffDock 做 blind docking。Sitagliptin（CID 4369359）在每個蛋白上都
   回傳失敗，記在 `dropout.csv`，所以實際排名的是 42 個。
3. 依 DiffDock confidence 取前 20%（42 個裡取 9 個），寫進 `top20_rank1/`。
4. 這 9 個 pose 再用 Uni-Dock 在 pose 附近做 local refinement，算出結合親和力（kcal/mol）。

`top20_rank1` 這個名稱指的是「前 20%」，不是「前 20 名」。

最後要看的結果：

- DiffDock 排名：`diffdock_results/<GENE>/top20_rank1/selected_ligands.csv`
- Uni-Dock 親和力：`unidock_results/<GENE>/local_refined/<CID>_rank1_score.txt`
- 最終 pose：`unidock_results/<GENE>/local_refined/<CID>_rank1_out.sdf`

## Step 5：整理成一張藥物排名表

module3 的結果分散在每個蛋白、每個藥物各自的檔案裡，檔名用的是 CID。下面這支腳本把它們整理成
一張表，並對回藥名：

```bash
cat > data/drugs/summarize_docking.py <<'EOF'
"""Collect module3's per-protein docking results into one table, sorted by Uni-Dock affinity."""
import csv
import glob
import os
import re
import sys

module3_dir, drugs_csv, out_csv = sys.argv[1], sys.argv[2], sys.argv[3]

drugs = {row["cid"]: row for row in csv.DictReader(open(drugs_csv))}

rows = []
for gene_dir in sorted(glob.glob(os.path.join(module3_dir, "unidock_results", "*"))):
    gene = os.path.basename(gene_dir)

    # DiffDock rank / confidence of the ligands that were passed on to Uni-Dock
    selected = os.path.join(module3_dir, "diffdock_results", gene, "top20_rank1", "selected_ligands.csv")
    diffdock = {row["ligand_id"]: row for row in csv.DictReader(open(selected))} if os.path.exists(selected) else {}

    for score_file in sorted(glob.glob(os.path.join(gene_dir, "local_refined", "*_score.txt"))):
        cid = os.path.basename(score_file).split("_")[0]  # 1983_rank1_score.txt -> 1983
        # one line per pose: affinity(kcal/mol)[0]=-4.73907 -- keep the best (most negative)
        values = [float(v) for v in re.findall(r"=\s*(-?[\d.]+)", open(score_file).read())]
        if not values:
            continue
        drug = drugs.get(cid, {})
        dd = diffdock.get(cid, {})
        rows.append({
            "gene": gene,
            "cid": cid,
            "cas": drug.get("cas", ""),
            "drug": drug.get("name", ""),
            "diffdock_rank": dd.get("rank", ""),
            "diffdock_confidence": dd.get("confidence", ""),
            "unidock_affinity_kcal_mol": min(values),
        })

rows.sort(key=lambda r: r["unidock_affinity_kcal_mol"])
with open(out_csv, "w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    writer.writeheader()
    writer.writerows(rows)

print(f"{len(rows)} protein-drug pairs -> {out_csv}")
print("Top 10 (most negative affinity = strongest predicted binding):")
for r in rows[:10]:
    print(f"  {r['gene']:<8} {r['drug']:<22} {r['unidock_affinity_kcal_mol']:>8.2f} kcal/mol")
EOF

python data/drugs/summarize_docking.py \
    outputs/Neuroblastoma_M1andM3/module3 \
    data/drugs/sdf43/drug_info.csv \
    outputs/Neuroblastoma_M1andM3/docking_summary.csv
```

`docking_summary.csv` 每一列是一組「蛋白 × 藥物」，欄位如下：

| 欄位 | 意思 |
| --- | --- |
| `gene` | 蛋白（基因名稱） |
| `cid` / `cas` / `drug` | 藥物的 PubChem CID、CAS 號碼和名稱 |
| `diffdock_rank` | 這個藥物在該蛋白的 DiffDock 排名（1 = confidence 最高） |
| `diffdock_confidence` | DiffDock 對這個 pose 的信心分數，越高（越接近 0 或正值）越可信 |
| `unidock_affinity_kcal_mol` | Uni-Dock 估計的結合親和力，**越負代表預測的結合越強** |

表格依 `unidock_affinity_kcal_mol` 由小到大排序。可以優先看 affinity 比較負、DiffDock 排名也在
前面的組合。這些都只是計算預測，要再用實驗驗證。

參考執行會得到 99 組（11 個蛋白 × 9 個藥物），前 10 名：

| gene | drug | affinity (kcal/mol) |
| --- | --- | --- |
| TGFB1 | Atorvastatin | −7.38 |
| TGFB1 | Prednisolone | −7.36 |
| TGFB1 | Citalopram | −7.30 |
| APP | Sertraline | −7.05 |
| CD44 | Alprazolam | −7.02 |
| APP | Propranolol | −6.36 |
| PTPRC | Hydrochlorothiazide | −6.36 |
| CD44 | Diazepam | −6.34 |
| CD74 | Diazepam | −6.31 |
| TGFB1 | Salbutamol | −6.30 |

## 輸出結構

`outputs/Neuroblastoma_M1andM3/` 底下（以 APP 為例；module3 的 11 個蛋白資料夾結構都一樣）：

```
outputs/Neuroblastoma_M1andM3/
├── module1_processed.h5ad                 # 約 0.8 GB；.X 是 raw counts、完整基因，.obs 有 cell_type / leiden / risk …
├── module1_processed_hvg.h5ad             # 約 1.9 GB；log1p + HVG + scaled，PCA / UMAP 已算好
├── module1_processed_gpu_extras/
│   ├── config_resolved.yaml               # 實際生效的 module1 設定（含預設值）
│   ├── adata_annotated_sctype.h5ad        # 同 module1_processed_hvg.h5ad
│   ├── adata_raw_counts_full.h5ad         # QC 後、HVG 前的完整 raw counts
│   ├── obs_annotated.csv.gz               # 每個細胞的 metadata + UMAP 座標
│   ├── qc_violin_preQC.png
│   ├── qc_violin_postQC.png
│   ├── ElbowPlot.{pdf,png}
│   ├── ElbowPlot_cumvar.{pdf,png}
│   ├── umap_clusters.png
│   ├── umap_samples.png
│   ├── umap_celltype_sctype.png
│   ├── markers.csv                        # 每個 cluster 的 marker genes
│   ├── sctype_scores.csv                  # 每個 cluster × 細胞型別的 scType 分數
│   ├── liana_res_Low.csv                  # Low 組的 LIANA 結果
│   ├── liana_res_High.csv                 # High 組的 LIANA 結果
│   ├── multiGroup_significant_LR.csv      # Low vs High 合併比較
│   ├── top20_LR_multiGroup.csv            # 排名前 20 的 L-R pair
│   ├── Bubble_comparison_LowvsHigh_all.{pdf,png}
│   ├── Bubble_comparison_LowvsHigh_top20.{pdf,png}
│   ├── Circle_plot_Low.{pdf,png}
│   ├── Circle_plot_High.{pdf,png}
│   ├── docking_protein_list.csv           # 11 個蛋白，含 ligand/receptor 角色與對應的 L-R pair
│   ├── docking_protein_list.txt           # 同上，只有基因名稱，一行一個
│   ├── gpu_step_timing.json
│   └── pipeline_timing.json
├── module3/
│   ├── protein_list.txt                   # 從 docking_protein_list.txt 複製過來
│   ├── protein/
│   │   ├── download_summary.csv           # 每個蛋白的 UniProt ID 與結構來源
│   │   └── APP/
│   │       ├── P05067.pdb                 # AlphaFold 結構（AF-P05067-F1）
│   │       └── info.json                  # UniProt ID、結構來源、下載網址
│   ├── diffdock_results/
│   │   └── APP/
│   │       ├── run.log
│   │       ├── batch/
│   │       │   ├── batch_000001.json      # 藥物 1–30 的 DiffDock 原始輸出
│   │       │   └── batch_000002.json      # 藥物 31–43
│   │       └── top20_rank1/
│   │           ├── selected_ligands.csv   # 前 20% 的藥物，依 confidence 排序
│   │           ├── dropout.csv            # DiffDock 失敗的藥物（Sitagliptin）
│   │           ├── ligand_index.txt
│   │           └── sdf/
│   │               └── <CID>_rank1.sdf    # 9 個
│   ├── unidock_results/
│   │   └── APP/
│   │       ├── receptor/
│   │       │   └── P05067.pdbqt
│   │       ├── prepared/
│   │       │   └── <CID>_rank1.sdf        # 9 個，Uni-Dock 的輸入
│   │       ├── paired_grids/
│   │       │   └── <CID>_rank1_grid.json  # 9 個，以 DiffDock pose 為中心的搜尋範圍
│   │       ├── paired_batch.json
│   │       └── local_refined/
│   │           ├── <CID>_rank1_out.sdf    # 9 個，refine 後的 pose
│   │           └── <CID>_rank1_score.txt  # 9 個，affinity (kcal/mol)
│   └── module3_timing.txt                 # 每個蛋白各步驟的時間
├── docking_summary.csv                    # Step 5 產生的藥物排名表
└── pipeline_timing.txt
```
