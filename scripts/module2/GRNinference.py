import argparse
import os
import random
import scanpy as sc
import flashscenic as fs
import numpy as np
import mygene # Transfer the gene Ensembl ID to gene symbol
import pandas as pd
import torch


def parse_args():
    parser = argparse.ArgumentParser(description="Infer a Gene Regulatory Network (GRN) using flashSCENIC.")
    parser.add_argument("--adata", required=True, help="Path to input .h5ad file")
    parser.add_argument("--tf_list_path", required=True, help="Path to TF list txt file")
    parser.add_argument("--feathers_path", required=True, nargs="+",
                         help="One or more paths to cisTarget ranking .feather databases")
    parser.add_argument("--motif_path", required=True, help="Path to motif annotation .tbl file")
    parser.add_argument("--species", required=True, choices=["human", "mouse"], help="Species of the dataset")
    parser.add_argument("--output_dir", required=True, help="Directory to write output files to")
    parser.add_argument("--seed", type=parse_seed, default=0,
                        help="Random seed for GRN inference, so a rerun gives the same GRN (default: 0). "
                             "'none' picks a random seed and prints it, so that run can still be reproduced.")
    return parser.parse_args()


def parse_seed(value):
    if value.strip().lower() in ("none", "null"):
        return None
    seed = int(value)
    if seed < 0:
        raise argparse.ArgumentTypeError(f"--seed must be >= 0, got {seed}")
    return seed


def set_seed(seed):
    # run_flashscenic() passes its seed only to AUCell, not to RegDiffusion, so seed globally too
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)


def convert_ensembl_to_symbol(adata, species="human"):
    """ Transfer the Ensembl ID to Gene Symbol in adata.var_names"""
    # 1. 拿掉 Ensembl ID 的版本號（例如把 'ENSG00000144644.14' 變成 'ENSG00000144644'）
    cleaned_ensg = [g.split(".")[0] for g in adata.var_names]

    # 2. 使用 mygene 查詢對應的 Gene Symbol
    mg = mygene.MyGeneInfo()
    queries = mg.querymany(
        cleaned_ensg, scopes="ensembl.gene", fields="symbol", species=species
    )

    # 3. 建立對照字典
    mapping = {}
    for q in queries:
        if "symbol" in q:
            mapping[q["query"]] = q["symbol"]

    # 4. 把對應成功的 Symbol 換上去，沒對應成功的保留原樣（或捨棄）
    new_gene_names = [mapping.get(eng, eng) for eng in cleaned_ensg]

    # 5. 檢查是否有重複的基因名（Symbol 常常會有重複，必須去重）
    adata.var_names = new_gene_names
    adata.var_names_make_unique()

    print("轉換完成！現在的基因名範例:", adata.var_names[:10])
    return adata


def main():
    args = parse_args()
    os.makedirs(args.output_dir, exist_ok=True)

    if args.seed is None:
        seed = random.SystemRandom().randrange(2 ** 31)
        print(f"GRN seed: {seed} (randomly chosen; set seed: {seed} to reproduce this run)")
    else:
        seed = args.seed
        print(f"GRN seed: {seed}")
    set_seed(seed)

    adata = sc.read_h5ad(args.adata)

    # Filter low expressed gene and cells
    sc.pp.filter_genes(adata, min_cells=10)
    sc.pp.filter_cells(adata, min_genes=200)

    # Transfer the gene names to symbol
    if "ENSG" in adata.var_names[0]:
        adata = convert_ensembl_to_symbol(adata, species=args.species)

    sc.pp.normalize_total(adata, target_sum=1e4)  # 轉換為 CP10K
    sc.pp.log1p(adata)                            # 計算 log(X + 1)

    exp_matrix = adata.X.toarray() if hasattr(adata.X, "toarray") else adata.X
    gene_names = adata.var_names.tolist()

    result = fs.run_flashscenic(exp_matrix, gene_names, species=args.species,
                                tf_list_path=args.tf_list_path,
                                ranking_db_paths=args.feathers_path,
                                motif_annotation_path=args.motif_path,
                                seed=seed)

    # Results
    regulon_names = result['regulon_names']  # regulon labels
    regulon_adj = result['regulon_adj']      # (n_regulons, n_genes) adjacency

    # 1. 將 binary 鄰接矩陣 (regulon_adj) 轉換成 DataFrame
    # Index (Row) 設定為 regulon 名稱，Columns 設定為你的 gene 列表 (gene_names)
    res = pd.DataFrame(
        regulon_adj,
        index=regulon_names,
        columns=gene_names
    )

    # 2. 如果 regulon_adj 是 boolean 格式 (True/False)，可將其轉換為 0 和 1
    res = res.astype(int)

    # 3. 匯出成與舊版完全一致的 CSV 檔案
    regulon_csv_path = os.path.join(args.output_dir, "regulon_mat_all_regulons.csv")
    res.to_csv(regulon_csv_path)

    reg = pd.read_csv(regulon_csv_path, index_col=0)

    # 只去掉結尾的 "(+)" / "(-)"；TF 名稱本身可能含 "-"（例如 NKX2-1），不能用 \w+ 截斷
    reg.index = reg.index.str.replace(r"\([+-]\)$", "", regex=True)
    reg = reg.groupby(reg.index).sum()

    reg[reg != 0] = 1

    TF = np.unique(list(map(lambda x: x.split("(")[0], reg.index.tolist())))
    genes = np.unique(TF.tolist() + reg.columns.tolist())

    GRN = pd.DataFrame(0, index=genes, columns=genes)
    GRN.loc[TF, reg.columns.tolist()] = np.array(reg)

    mask = (GRN.sum(0) != 0) | (GRN.sum(1) != 0)
    GRN = GRN.loc[mask, mask].copy()

    GRN.to_parquet(os.path.join(args.output_dir, "regulon_mat_processed_all_regulons.parquet"))
    print("Done! processed GRN with " + str(reg.shape[0]) + " TFs and " + str(reg.shape[1]) + " targets")

    tf_rows = GRN.loc[GRN.index.isin(TF)]
    final_TF = tf_rows.index[tf_rows.sum(axis=1) != 0]

    tf_list_out_path = os.path.join(args.output_dir, "GRN_TF_list.txt")
    with open(tf_list_out_path, "w") as f:
        f.write("\n".join(final_TF))

    print(f"Saved {len(final_TF)} TFs to {tf_list_out_path}")


if __name__ == "__main__":
    main()