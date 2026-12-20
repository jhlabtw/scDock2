"""Run_LIANA stage: one LIANA call, the significance filter, and every stage-6 figure.
"""

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from .config import CFG
from .plotting import savefig

try:                       # LIANA is only needed for stage 6
    import liana as li
except Exception:          # noqa: BLE001 - absence is reported by the pipeline, not here
    li = None


def _liana_one(ad):
        # use_raw=True：用 adata.raw（log-normalized 全基因），避免 L-R 基因因不在 HVG 而漏失
        li.mt.rank_aggregate(
            ad, groupby=CFG.LIANA_GROUPBY, resource_name=CFG.LIANA_RESOURCE,
            expr_prop=CFG.LIANA_EXPR_PROP, min_cells=CFG.LIANA_MIN_CELLS,
            n_perms=CFG.LIANA_N_PERMS, use_raw=True, seed=CFG.SEED,
            verbose=(int(CFG.VERBOSE) >= 2),
        )
        df = ad.uns["liana_res"].copy()
        df["-log10_magnitude_rank"]   = -np.log10(df["magnitude_rank"]   + 1e-300)
        df["-log10_specificity_rank"] = -np.log10(df["specificity_rank"] + 1e-300)
        return df


def _sig(df):
        # 顯著性過濾：magnitude_rank < 門檻（specificity 門檻為 null 時不過濾）
        m = df["magnitude_rank"] < CFG.LIANA_MAG_THR
        if CFG.LIANA_SPEC_THR is not None:
            m = m & (df["specificity_rank"] < CFG.LIANA_SPEC_THR)
        return df[m].copy()


def _circle_counts(df):
        """Significant interactions per sender->receiver pair (CellChat's edge weight)."""
        d = _sig(df)
        return d.groupby(["source", "target"]).size()


def _circle(df, label, path, node_order=None, vmax=None, min_edge=None):
        """Circle plot whose edge weight is the NUMBER of significant interactions.

        This used to average -log10(magnitude_rank) over every ligand-receptor pair,
        significant or not. Only ~5% of pairs clear the significance threshold, so that
        mean was set by the non-significant background: the two condition plots came out
        correlated at r=0.91, and the darkest edge drawn still sat ~4x above the
        significance cutoff, i.e. nothing on the figure was actually significant. It also
        took the top quartile per group independently, so the two plots did not even show
        the same cell types.

        node_order / vmax are supplied by the caller when several conditions are drawn, so
        the panels share their layout and colour scale and can be compared directly.
        """
        import networkx as nx
        # min_edge is the smallest number of significant interactions an arrow needs to be
        # drawn. It was a frozen default of 1, i.e. no filtering; Run_LIANA_circle_min_edge
        # raises it when a dense graph is unreadable.
        min_edge = CFG.LIANA_CIRCLE_MIN_EDGE if min_edge is None else min_edge
        agg = _circle_counts(df)
        agg = agg[agg >= int(min_edge)]
        if not len(agg):
            print(f"    No significant edges for {label}, skipping circle plot."); return

        G = nx.DiGraph()
        G.add_nodes_from(node_order if node_order is not None
                         else sorted(set(agg.index.get_level_values(0)) |
                                     set(agg.index.get_level_values(1))))
        for (s, t), n in agg.items():
            G.add_edge(s, t, weight=int(n))
        weights = [G[u][v]["weight"] for u, v in G.edges()]
        hi = float(vmax) if vmax else float(max(weights))

        fig, ax = plt.subplots(figsize=(12, 12))
        pos = nx.circular_layout(G)
        nx.draw_networkx_nodes(G, pos, ax=ax, node_size=2500, node_color="#AED6F1", alpha=0.9)
        nx.draw_networkx_labels(G, pos, ax=ax, font_size=8, font_weight="bold")
        nx.draw_networkx_edges(G, pos, ax=ax, width=[w / hi * 5 for w in weights],
                               edge_color=weights, edge_cmap=plt.cm.YlOrRd,
                               edge_vmin=0, edge_vmax=hi, arrows=True,
                               arrowsize=25, connectionstyle="arc3,rad=0.1")
        ax.set_title(f"Cell-Cell Communication Network — {label}\n"
                     f"edge = number of significant interactions "
                     f"(magnitude_rank < {CFG.LIANA_MAG_THR}"
                     + (f", specificity_rank < {CFG.LIANA_SPEC_THR}" if CFG.LIANA_SPEC_THR is not None else "")
                     + ")",
                     fontsize=14, pad=15)
        ax.axis("off")
        sm = plt.cm.ScalarMappable(cmap=plt.cm.YlOrRd, norm=plt.Normalize(0, hi))
        sm.set_array([])
        plt.colorbar(sm, ax=ax, label="Significant interactions", shrink=0.5)
        plt.tight_layout(); savefig(fig, path); plt.close()


def _diff_table(rg1, rg2, g1, g2, comparison_type="absolute"):
        """Between-group difference computed on the FULL LIANA tables, not on the
        significance-filtered ones.

        Filling the missing side with 1.0 -- the worst possible magnitude_rank -- would
        give any pair that merely fell short of the cutoff in one group a |mag_diff| near
        1, crowding out the pairs whose strength genuinely differs. Both groups have a real
        rank for almost every pair, so the comparison is made on those and significance is
        reported alongside instead of being applied first. Pairs measurable in only one
        group are kept but marked, and always rank below the ones present in both.
        """
        KEY = ["source", "target", "ligand_complex", "receptor_complex"]
        C = ["magnitude_rank", "specificity_rank", "-log10_magnitude_rank"]
        m = pd.merge(rg1[KEY + C], rg2[KEY + C], on=KEY,
                     suffixes=(f"_{g1}", f"_{g2}"), how="outer")
        m["interaction_name"] = m["ligand_complex"] + "_" + m["receptor_complex"]
        r1, r2 = m[f"magnitude_rank_{g1}"], m[f"magnitude_rank_{g2}"]
        m["comparison"] = np.where(r1.notna() & r2.notna(), "both",
                          np.where(r1.notna(), f"only_{g1}", f"only_{g2}"))
        # smaller magnitude_rank = stronger, so g2-minus-g1 on -log10 is "higher in g2"
        m["mag_diff"] = m[f"-log10_magnitude_rank_{g2}"] - m[f"-log10_magnitude_rank_{g1}"]
        m["higher_group"] = np.where(m["mag_diff"] > 0, g2, g1)
        m[f"sig_{g1}"] = r1 < CFG.LIANA_MAG_THR
        m[f"sig_{g2}"] = r2 < CFG.LIANA_MAG_THR
        if CFG.LIANA_SPEC_THR is not None:                   # same rule as _sig, applied per group
            m[f"sig_{g1}"] &= m[f"specificity_rank_{g1}"] < CFG.LIANA_SPEC_THR
            m[f"sig_{g2}"] &= m[f"specificity_rank_{g2}"] < CFG.LIANA_SPEC_THR
        m["sig_either"] = m[f"sig_{g1}"] | m[f"sig_{g2}"]
        m["_rank_block"] = (m["comparison"] != "both").astype(int)   # both-groups rows first
        # "directional" ranks by the signed difference, so the pairs stronger in g2 sit at
        # the top of the file in the same order the figure and the protein list use.
        # Rows stronger in g1 are kept, not dropped -- this file is the record of the run,
        # and higher_group makes them one filter away -- but they fall to the bottom.
        # "absolute" ranks by |mag_diff| and treats both directions alike.
        _abs = comparison_type != "directional"
        return (m.sort_values(["_rank_block", "sig_either", "mag_diff"],
                              key=lambda s: (s.abs() if (_abs and s.name == "mag_diff") else s),
                              ascending=[True, False, False])
                 .drop(columns="_rank_block").reset_index(drop=True))



# --------------------------------------------------------------------------- #
# Top-N selection, shared by the bubble figures and the docking protein list.
# The two used to be one block inside _comparison_bubble/_single_bubble, so the
# only record of WHICH pairs a figure drew was the figure. Pulling the selection
# out means the protein list handed to docking is the same set the reader sees.
# --------------------------------------------------------------------------- #

def select_top_comparison(rg1, rg2, g1, g2, top_n, comparison_type="absolute"):
        """Top-N differential cell-pairs of a two-group comparison.

        Returns (cc, sel_keys, sel):
          cc        every cell-pair measured in both groups and significant in one
          sel_keys  the top-N rows of cc (= the top-N rows of multiGroup_significant_LR.csv
                    under the same filters)
          sel       one row per distinct L-R in sel_keys, kept at its strongest cell-pair
        top_n = None or 0 keeps everything (the overview figure).

        comparison_type "directional" keeps only the pairs stronger in g2, the second entry
        of Run_LIANA_groups, and ranks them by the signed difference. "absolute" keeps both
        directions and ranks by |difference|.

        Direction is not a presentation choice: the two settings surface substantially
        different pairs, so pick the one that matches the question being asked.
        """
        LR = ["ligand_complex", "receptor_complex"]
        # Per-cell-pair like-for-like diff, from the same _diff_table as the CSV: the SAME
        # sender->receiver compared across both groups on real ranks (no 1.0 fill), keeping
        # only pairs measured in both and significant somewhere.
        cc = _diff_table(rg1, rg2, g1, g2)
        cc = cc[(cc["comparison"] == "both") & cc["sig_either"]].copy()
        if CFG.LIANA_SOURCE:                                     # restrict to chosen sender cell types
            cc = cc[cc["source"].isin(CFG.LIANA_SOURCE)]
        if CFG.LIANA_TARGET:                                     # restrict to chosen receiver cell types
            cc = cc[cc["target"].isin(CFG.LIANA_TARGET)]
        cc["signed"] = cc["mag_diff"]                        # >0 stronger in g2
        cc["absd"] = cc["signed"].abs()
        # To rank the other direction, swap the two names in Run_LIANA_groups: the order of
        # that list is what says which group is the baseline, so direction lives in one place.
        rank_on = "absd"
        pool = cc
        if comparison_type == "directional":
            pool = cc[cc["signed"] > 0]
            rank_on = "signed"
        # Select the top-N most differential CELL-PAIRS (= the top-N rows of the CSV/Excel),
        # then keep their L-R pairs. An L-R that tops several cell-pairs collapses to one row,
        # but every significant cell-pair of the kept L-R pairs is still drawn below.
        if top_n in (None, 0):
            sel_keys = pool.copy()                           # overview: every significant cell-pair
        else:
            sel_keys = pool.nlargest(int(top_n), rank_on)
        if sel_keys.empty:
            return cc, sel_keys, sel_keys
        sel = sel_keys.loc[sel_keys.groupby(LR)["absd"].idxmax()].reset_index(drop=True)  # one row per distinct L-R, ranked by its strongest selected cell-pair
        return cc, sel_keys, sel


def select_top_single(df, top_n):
        """Top-N strongest cell-pairs of a single-group run.

        Returns (s, sel_keys, sel) with the same meaning as select_top_comparison,
        ranked by magnitude_rank (smaller is stronger) instead of a between-group diff.
        """
        LR = ["ligand_complex", "receptor_complex"]
        s = _sig(df)
        if CFG.LIANA_SOURCE:
            s = s[s["source"].isin(CFG.LIANA_SOURCE)]
        if CFG.LIANA_TARGET:
            s = s[s["target"].isin(CFG.LIANA_TARGET)]
        if s.empty:
            return s, s, s
        # keep the strongest cell-pairs, then draw every significant cell-pair of their L-R pairs
        sel_keys = s if top_n in (None, 0) else s.nsmallest(int(top_n), "magnitude_rank")
        sel = sel_keys.loc[sel_keys.groupby(LR)["magnitude_rank"].idxmin()].reset_index(drop=True)
        return s, sel_keys, sel


def _split_complex(name):
        """Subunits of a LIANA complex.

        LIANA joins the subunits of a complex with an underscore (IL1R1_IL1RAP), and a
        docking run needs one structure per subunit, not the joined string. HGNC symbols
        contain no underscore, so the split is unambiguous.
        """
        return [p.strip() for p in str(name).split("_") if p.strip()]


def protein_list(sel):
        """Deduplicated protein table for the selected L-R pairs.

        One row per protein, complexes already split into subunits. A protein that acts as
        a ligand in one pair and a receptor in another is kept once with role "both", so a
        docking run never prepares the same structure twice.
        """
        cols = ["protein", "role", "n_lr_pairs", "lr_pairs"]
        rows = []
        for _, r in sel.iterrows():
            pair = f"{r['ligand_complex']} -> {r['receptor_complex']}"
            for role, col in (("ligand", "ligand_complex"), ("receptor", "receptor_complex")):
                for prot in _split_complex(r[col]):
                    rows.append({"protein": prot, "role": role, "lr_pair": pair})
        if not rows:
            return pd.DataFrame(columns=cols)
        d = pd.DataFrame(rows).drop_duplicates()
        out = (d.groupby("protein")
                .agg(role=("role", lambda x: "both" if x.nunique() > 1 else x.iloc[0]),
                     n_lr_pairs=("lr_pair", "nunique"),
                     lr_pairs=("lr_pair", lambda x: "; ".join(sorted(set(x)))))
                .reset_index()
                .sort_values(["n_lr_pairs", "protein"], ascending=[False, True])
                .reset_index(drop=True))
        return out[cols]


def write_docking_inputs(sel, out_dir, tag, top_n, sort_col, ascending, lr_rows=None):
        """Write the top-N L-R table and the protein list that goes to docking.

        Three files, because the list alone is not traceable:
          top{N}_LR_{tag}.csv      the top-N cell-pair rows behind the list (lr_rows), one row
                                   per sender->receiver cell-pair, so the same L-R can appear
                                   in several rows. Falls back to sel (one row per distinct
                                   L-R) when lr_rows is not given.
                                   ligand/receptor duplicate ligand_complex/receptor_complex
                                   under the names scDock's Vina_Docking.R reads.
          docking_protein_list.csv protein, role, how many of the N pairs it appears in
          docking_protein_list.txt the same proteins, one per line, for the docking step
        """
        import os
        LR = ["ligand_complex", "receptor_complex"]
        rows = sel if lr_rows is None else lr_rows
        top = rows.sort_values(sort_col, ascending=ascending, kind="stable").reset_index(drop=True)
        top.insert(0, "rank", range(1, len(top) + 1))
        top["ligand"] = top["ligand_complex"]                # scDock's Vina_Docking.R column names
        top["receptor"] = top["receptor_complex"]
        lr_path = os.path.join(out_dir, f"top{top_n}_LR_{tag}.csv")
        top.to_csv(lr_path, index=False)

        prot = protein_list(sel)
        csv_path = os.path.join(out_dir, "docking_protein_list.csv")
        txt_path = os.path.join(out_dir, "docking_protein_list.txt")
        prot.to_csv(csv_path, index=False)
        with open(txt_path, "w") as fh:
            fh.write("".join(f"{p}\n" for p in prot["protein"]))
        n_both = int((prot["role"] == "both").sum())
        n_lr = len(top[LR].drop_duplicates())
        print(f"    [Run_LIANA] top {top_n} cell-pair rows ({n_lr} distinct L-R) -> {os.path.basename(lr_path)}")
        print(f"    [Run_LIANA] {len(prot)} unique proteins for docking "
              f"({int((prot['role'] == 'ligand').sum())} ligand, "
              f"{int((prot['role'] == 'receptor').sum())} receptor, {n_both} both) "
              f"-> docking_protein_list.csv + .txt")
        return prot


# Two type scales for the comparison bubbles. The wide figures keep the small one: with
# 240-310 columns they are read zoomed in anyway, and bigger type only grows the file.
# The narrow figure is meant to be read at a glance and has room for it -- at top_n = 20
# it is at most 20 rows x 40 columns, and a column is a fixed 0.34in = 24.5pt wide however
# many there are. Measured on a rendered 20 x 40 grid, adjacent labels first touch at 26pt
# (25pt still clears by 1.3pt), and past 20pt a label stands taller than the largest dot
# (0.82 x 24.5 = 20.1pt). 12pt leaves 13.4pt between neighbours, half the room available.
# xrot is the x-label angle. Slanting reads better than upright, but what keeps slanted
# labels apart is not the column width, it is the width across the text: cell x sin(angle),
# so 24.5pt upright becomes 17.3pt at 45 degrees and 12.2pt at 30. At 12pt type, 45 still
# clears by 5pt and 30 would touch, so 45 is as shallow as this can go without shrinking
# the type again. The wide figures stay upright: at 240-310 columns the labels would run
# far off the side of an already very wide figure.
_LABELS_SMALL = dict(xtick=6, ytick=7.5, axis=9, title=12, cbar=8, cbar_tick=7, legend=7, xrot=90)
_LABELS_LARGE = dict(xtick=12, ytick=12, axis=13, title=14, cbar=11, cbar_tick=10, legend=10, xrot=45)


def _bubble_grid(allv, x_order, y_order, title, path, labels=None):
        """Draw one comparison grid and write it.

        The body shared by the wide and narrow comparison bubbles, which differ only in
        what they put on the axes, so the marks, scales, separators and legends live here
        and cannot drift apart between the figures of a single run.

        allv needs columns xlab, ylab, -log10_magnitude_rank, -log10_specificity_rank.
        x_order and y_order give the axes, bottom-up and left-to-right. labels picks the
        type scale, _LABELS_SMALL by default. Returns (ny, nx).
        """
        from matplotlib.lines import Line2D
        fs = _LABELS_SMALL if labels is None else labels
        allv = allv.copy()
        allv["x"] = allv["xlab"].map({v: i for i, v in enumerate(x_order)})
        allv["y"] = allv["ylab"].map({v: i for i, v in enumerate(y_order)})
        allv = allv.dropna(subset=["x", "y"])
        nx, ny = len(x_order), len(y_order)
        cell = 0.34
        fig_w, fig_h = nx * cell + 5.5, ny * cell + 2.2
        fig, ax = plt.subplots(figsize=(fig_w, fig_h))
        ax.set_xlim(-0.5, nx - 0.5); ax.set_ylim(-0.5, ny - 0.5); ax.set_aspect("equal")
        ax.set_xticks(range(nx)); ax.set_yticks(range(ny))
        ax.set_xticks([i - 0.5 for i in range(nx + 1)], minor=True)
        ax.set_yticks([i - 0.5 for i in range(ny + 1)], minor=True)
        ax.grid(True, which="minor", color="#dddddd", linewidth=0.6, zorder=0)
        ax.grid(False, which="major"); ax.tick_params(which="minor", length=0)
        # scale dot area so the largest fills ~0.82 of a square cell
        d_max = cell * 72 * 0.82; s_max = d_max ** 2 * np.pi / 4; s_min = s_max * 0.10
        spec = allv["-log10_specificity_rank"]
        sp_n = (spec - spec.min()) / (spec.max() - spec.min() + 1e-9)
        allv["s"] = s_min + sp_n * (s_max - s_min)
        sc = ax.scatter(allv["x"], allv["y"], s=allv["s"], c=allv["-log10_magnitude_rank"],
                        cmap="RdYlBu_r", alpha=0.95, edgecolors="none", zorder=3)
        for i in range(2, nx, 2):                            # separator between cell-pairs
            ax.axvline(i - 0.5, color="#888888", linewidth=1.0, zorder=2)
        _rot = fs.get("xrot", 90)
        # A slanted label is anchored at its right end so it points at its own column;
        # upright ones keep matplotlib's default centring.
        _kw = {} if _rot == 90 else dict(ha="right", rotation_mode="anchor")
        ax.set_xticklabels(x_order, rotation=_rot, fontsize=fs["xtick"], **_kw)
        ax.set_yticklabels(y_order, fontsize=fs["ytick"])
        ax.set_xlabel(""); ax.set_ylabel("Ligand \u2212 Receptor", fontsize=fs["axis"])
        ax.set_title(title, fontsize=fs["title"], pad=8)
        cb = plt.colorbar(sc, ax=ax, shrink=0.35, pad=0.01)
        cb.set_label("-log10(magnitude_rank)", fontsize=fs["cbar"])
        cb.ax.tick_params(labelsize=fs["cbar_tick"])
        lv = np.linspace(spec.min(), spec.max(), 3)
        ls = s_min + (lv - spec.min()) / (spec.max() - spec.min() + 1e-9) * (s_max - s_min)
        handles = [Line2D([0], [0], marker="o", linestyle="", markersize=np.sqrt(v) * 0.9,
                          markerfacecolor="#888888", markeredgecolor="none") for v in ls]
        ax.legend(handles, [f"{v:.1f}" for v in lv], title="-log10(specificity)",
                  loc="upper left", bbox_to_anchor=(1.02, 1.0), labelspacing=1.4,
                  frameon=False, fontsize=fs["legend"], title_fontsize=fs["legend"])
        savefig(fig, path); plt.close()
        return ny, nx


def _bubble_axes(rg1, rg2, g1, g2, cc, sel, keep_cps):
        """Build the plotting frame and the x axis for a comparison bubble.

        cc is the eligible pool, sel the kept L-R rows. keep_cps = None draws every
        cell-pair of cc where a kept L-R is significant; a list of (source, target) holds
        the x axis to those cell-pairs. Every value available at the columns on screen is
        drawn, not only the cell-pair that selected a row, so an L-R that is strong across
        several kept cell-pairs reads as a band rather than a single dot.
        """
        LR = ["ligand_complex", "receptor_complex"]; KEY = ["source", "target"] + LR
        sigkeys = cc[KEY].drop_duplicates().merge(sel[LR], on=LR, how="inner")
        if keep_cps is not None:
            sigkeys = sigkeys.merge(pd.DataFrame(keep_cps, columns=["source", "target"]),
                                    on=["source", "target"], how="inner")
        def _vals(df, g):
            v = df.merge(sigkeys, on=KEY, how="inner")[KEY + ["-log10_magnitude_rank", "-log10_specificity_rank"]].copy()
            v["group"] = g; return v
        allv = pd.concat([_vals(rg1, g1), _vals(rg2, g2)], ignore_index=True)
        allv["cp"] = allv["source"] + " \u2192 " + allv["target"]
        allv["ylab"] = allv["ligand_complex"] + " \u2212 " + allv["receptor_complex"]
        allv["xlab"] = allv["cp"] + " (" + allv["group"] + ")"
        x_order = [f"{cp} ({g})" for cp in sorted(allv["cp"].unique()) for g in (g1, g2)]
        return allv, x_order


def _comparison_bubble(rg1, rg2, g1, g2, top_n, comparison_type, path, x_scope="all"):
        # Combined cross-condition comparison (CellChat netVisual_bubble comparison style):
        # one square grid with both groups' columns interleaved per cell-pair. The y-axis
        # shows L-R pairs ranked by |between-group magnitude difference|, largest at top.
        # top_n = None plots every significant pair (overview); an integer keeps the top N.
        # comparison_type "absolute" shows both directions; "directional" keeps only the
        # L-R pairs stronger in g2, the second entry of Run_LIANA_groups.
        # Dot colour = magnitude strength, dot size = specificity.
        #
        # top_n counts CELL-PAIRS, so neither axis comes out at exactly N. The y axis
        # collapses rows that share an L-R (20 cell-pairs came to 8 L-R on the
        # neuroblastoma run, VIM-CD44 alone accounting for 8 of them) and the x axis
        # collapses rows that share a cell-pair (those 20 came to 19, because Unknown ->
        # NK cell was picked for both B2M-KLRD1 and B2M-KLRC1).
        #
        # x_scope "all" (the default, and what the figure has always done) draws every
        # cell-pair where a kept L-R is significant: that is what answers "where else does
        # this interaction fire", and it is also what makes the figure wide -- 240 columns
        # for those 8 L-R. "selected" holds the x axis to the cell-pairs the top-N rows were
        # actually chosen at, 38 columns for the same 8 rows. "selected" also gets the larger
        # type scale, because at that size the labels fit.
        if x_scope not in ("all", "selected"):
            raise ValueError(f'x_scope must be "all" or "selected", got {x_scope!r}.')
        cc, sel_keys, sel = select_top_comparison(rg1, rg2, g1, g2, top_n, comparison_type)
        if sel_keys.empty:
            print("    No differential interactions, skipping comparison bubble."); return
        n_g2 = int((sel["signed"] > 0).sum()); n_g1 = int((sel["signed"] < 0).sum())
        keep_cps = (None if x_scope == "all"
                    else sorted(set(zip(sel_keys["source"], sel_keys["target"]))))
        allv, x_order = _bubble_axes(rg1, rg2, g1, g2, cc, sel, keep_cps)
        sel["ylab"] = sel["ligand_complex"] + " \u2212 " + sel["receptor_complex"]
        _y_on = "signed" if comparison_type == "directional" else "absd"
        y_order = sel.sort_values(_y_on, ascending=True)["ylab"].tolist()      # largest difference at top
        _scope = "all significant cell-pairs" if top_n in (None, 0) else f"top {int(top_n)} differential cell-pairs"
        _mg = f"  [stronger in {g2} only]" if comparison_type == "directional" else ""
        _xs = "" if x_scope == "all" else "  [selected cell-pairs only]"
        ny, nx = _bubble_grid(allv, x_order, y_order, f"{g1} vs {g2}  ({_scope}){_mg}{_xs}", path,
                              labels=_LABELS_SMALL if x_scope == "all" else _LABELS_LARGE)
        _scope = "all" if top_n in (None, 0) else f"top {int(top_n)}"
        print(f"    [Run_LIANA] comparison bubble ({_scope}: {n_g2} {g2}-up + {n_g1} {g1}-up, {ny} LR x {nx} cols) -> {path}")


def _single_bubble(df, top_n, path):
        # Single-group counterpart of _comparison_bubble, drawn in the same visual language:
        # y = L-R pair (strongest at top), x = sender -> receiver, colour = magnitude,
        # dot size = specificity, vertical separators between senders.
        # top_n = None draws every significant cell-pair; an integer keeps the top N.
        from matplotlib.lines import Line2D
        LR = ["ligand_complex", "receptor_complex"]
        s, sel_keys, sel = select_top_single(df, top_n)
        if sel_keys.empty:
            print("    No significant interactions, skipping bubble."); return
        allv = s.merge(sel[LR], on=LR, how="inner").copy()
        allv["cp"] = allv["source"] + " → " + allv["target"]
        allv["ylab"] = allv["ligand_complex"] + " − " + allv["receptor_complex"]
        sel["ylab"] = sel["ligand_complex"] + " − " + sel["receptor_complex"]
        x_pairs = sorted(allv[["source", "cp"]].drop_duplicates().itertuples(index=False, name=None))
        x_order = [cp for _src, cp in x_pairs]
        x_src = [src for src, _cp in x_pairs]
        y_order = sel.sort_values("magnitude_rank", ascending=False)["ylab"].tolist()  # strongest at top
        allv["x"] = allv["cp"].map({v: i for i, v in enumerate(x_order)})
        allv["y"] = allv["ylab"].map({v: i for i, v in enumerate(y_order)})
        allv = allv.dropna(subset=["x", "y"])
        nx, ny = len(x_order), len(y_order)
        cell = 0.34
        fig, ax = plt.subplots(figsize=(nx * cell + 5.5, ny * cell + 2.2))
        ax.set_xlim(-0.5, nx - 0.5); ax.set_ylim(-0.5, ny - 0.5); ax.set_aspect("equal")
        ax.set_xticks(range(nx)); ax.set_yticks(range(ny))
        ax.set_xticks([i - 0.5 for i in range(nx + 1)], minor=True)
        ax.set_yticks([i - 0.5 for i in range(ny + 1)], minor=True)
        ax.grid(True, which="minor", color="#dddddd", linewidth=0.6, zorder=0)
        ax.grid(False, which="major"); ax.tick_params(which="minor", length=0)
        d_max = cell * 72 * 0.82; s_max = d_max ** 2 * np.pi / 4; s_min = s_max * 0.10
        spec = allv["-log10_specificity_rank"]
        sp_n = (spec - spec.min()) / (spec.max() - spec.min() + 1e-9)
        allv["s"] = s_min + sp_n * (s_max - s_min)
        sc = ax.scatter(allv["x"], allv["y"], s=allv["s"], c=allv["-log10_magnitude_rank"],
                        cmap="RdYlBu_r", alpha=0.95, edgecolors="none", zorder=3)
        for i in range(1, nx):                               # separator between senders
            if x_src[i] != x_src[i - 1]:
                ax.axvline(i - 0.5, color="#888888", linewidth=1.0, zorder=2)
        ax.set_xticklabels(x_order, rotation=90, fontsize=6)
        ax.set_yticklabels(y_order, fontsize=7.5)
        ax.set_xlabel(""); ax.set_ylabel("Ligand − Receptor", fontsize=9)
        _scope = "all significant cell-pairs" if top_n in (None, 0) else f"top {int(top_n)} cell-pairs"
        ax.set_title(f"{CFG.LIANA_GROUPBY}  ({_scope})", fontsize=12, pad=8)
        cb = plt.colorbar(sc, ax=ax, shrink=0.35, pad=0.01)
        cb.set_label("-log10(magnitude_rank)", fontsize=8); cb.ax.tick_params(labelsize=7)
        lv = np.linspace(spec.min(), spec.max(), 3)
        ls = s_min + (lv - spec.min()) / (spec.max() - spec.min() + 1e-9) * (s_max - s_min)
        handles = [Line2D([0], [0], marker="o", linestyle="", markersize=np.sqrt(v) * 0.9,
                          markerfacecolor="#888888", markeredgecolor="none") for v in ls]
        ax.legend(handles, [f"{v:.1f}" for v in lv], title="-log10(specificity)",
                  loc="upper left", bbox_to_anchor=(1.02, 1.0), labelspacing=1.4,
                  frameon=False, fontsize=7, title_fontsize=7)
        savefig(fig, path); plt.close()
        print(f"    [Run_LIANA] bubble ({_scope}: {ny} LR x {nx} cell-pairs) -> {path}")


def _reproducibility(ad, sig_df, key, min_cells):
        # re-run LIANA per sample; count in how many samples each L-R pair is significant
        KEY = ["source", "target", "ligand_complex", "receptor_complex"]
        if key not in ad.obs.columns:
            print(f"    [Run_LIANA] reproducibility key '{key}' not in obs; skipped"); return sig_df
        samples = [s for s in ad.obs[key].dropna().unique().tolist()
                   if (ad.obs[key] == s).sum() >= min_cells]
        if len(samples) < 2:
            print(f"    [Run_LIANA] only {len(samples)} sample(s) with >= {min_cells} cells; reproducibility skipped")
            return sig_df
        print(f"    [Run_LIANA] reproducibility over {len(samples)} '{key}' values...")
        hits = []
        for s in samples:
            sub = ad[ad.obs[key] == s].copy()
            try:
                d = _sig(_liana_one(sub))
            except Exception as e:
                print(f"      [{s}] failed ({type(e).__name__}: {e}); skipped"); continue
            hits.append(d[KEY].drop_duplicates().assign(**{key: s}))
            print(f"      [{s}] n={sub.n_obs} cells, {len(d)} significant")
        if not hits:
            return sig_df
        cnt = (pd.concat(hits, ignore_index=True)
                 .groupby(KEY).size().reset_index(name="n_samples_significant"))
        out = sig_df.merge(cnt, on=KEY, how="left")
        out["n_samples_significant"] = out["n_samples_significant"].fillna(0).astype(int)
        out["frac_samples_significant"] = (out["n_samples_significant"] / len(samples)).round(3)
        out["n_samples_tested"] = len(samples)
        return out.sort_values(["n_samples_significant", "magnitude_rank"],
                               ascending=[False, True]).reset_index(drop=True)
