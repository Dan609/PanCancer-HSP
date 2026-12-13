#!/usr/bin/env python3
"""HSP26: Supplementary Figure S11 - CGGA external-consistency analysis (SAP endpoints E1-E4).

Читает только сохранённые таблицы; модели НЕ пересчитывает (как HSP15/HSP16).
Запуск из корня репозитория:  python3 scripts/HSP26_render_cgga_figure_S9.py
Зависимости: pip install pandas numpy matplotlib

Входы:
  manuscript/tables/cgga_vs_tcga_concordance.tsv   (HSP25)
  results/cgga/cgga_{control_contrast,grade_gradient,cox,cox_meta,family_coordination,pair_corr,
                     rna_protein_concordance,hsp_phospho_rows,protein_score_samples}.tsv   (HSP23, HSP24)
  results/hsp_network/tables/HSP11_cohort_edges.tsv  (панель E; необязательно)
Выходы:
  manuscript/data/FigureS11_CGGA.pdf                  6.75 x 9.6 in, шрифты Type 42, буквы панелей 15 pt
  manuscript/tables/FigureS11_CGGA_source_data.tsv         все отображённые числа (panel, label, est, lo, hi)
Переменные окружения: HSP_ROOT, CGGA_OUT_DIR, HSP_NET_TABLES, CGGA_FIG_PDF, CGGA_FIG_PNG=1 (предпросмотр),
                      CGGA_FIG_STRICT=1 (ошибка при отсутствии входов), CGGA_SAP_COMMIT.
"""
import os
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ROOT = Path(os.environ.get("HSP_ROOT", Path(__file__).resolve().parents[1]))
CGGA = Path(os.environ.get("CGGA_OUT_DIR", ROOT / "results" / "cgga"))
NET = Path(os.environ.get("HSP_NET_TABLES", ROOT / "results" / "hsp_network" / "tables"))
CONC = ROOT / "manuscript" / "tables" / "cgga_vs_tcga_concordance.tsv"
OUT_PDF = Path(os.environ.get("CGGA_FIG_PDF", ROOT / "manuscript" / "data" / "FigureS11_CGGA.pdf"))
OUT_SRC = Path(os.environ.get("CGGA_FIG_SOURCE", ROOT / "manuscript" / "tables" / "FigureS11_CGGA_source_data.tsv"))
STRICT = os.environ.get("CGGA_FIG_STRICT", "0") == "1"
SAP_COMMIT = os.environ.get("CGGA_SAP_COMMIT", "b95fea9")

warnings.filterwarnings("ignore", message=".*tight_layout.*")
plt.rcParams.update({
    "pdf.fonttype": 42, "ps.fonttype": 42, "font.family": "DejaVu Sans", "font.size": 6.5,
    "axes.titlesize": 8, "axes.titleweight": "bold", "axes.labelsize": 7, "xtick.labelsize": 7, "ytick.labelsize": 7,
    "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "axes.spines.top": False, "axes.spines.right": False,
})
COH = {"mRNAseq_693": "#0072B2", "mRNAseq_325": "#D55E00", "CGGA_pooled_DL": "#222222"}
TCGA_COL = "#8a8a8a"
SCORES = ["HSP_family_balanced", "HSF1_curated", "ER_UPR_Hallmark"]
SHORT = {"HSP_family_balanced": "HSP", "HSF1_curated": "HSF1", "ER_UPR_Hallmark": "ER/UPR"}
SUBLAB = {"all": "all primary", "IDHwt_GBM": "IDH-wt grade IV", "GBM": "GBM", "LGG": "LGG"}

missing, src, problems = [], [], []


def rd(path):
    p = Path(path)
    if not p.exists():
        missing.append(str(p))
        return None
    return pd.read_csv(p, sep="\t")


def rec(panel, label, est, lo=np.nan, hi=np.nan, group=""):
    src.append({"panel": panel, "group": group, "label": label, "estimate": est, "lo": lo, "hi": hi})


def nodata(ax, msg):
    ax.text(0.5, 0.5, msg, ha="center", va="center", transform=ax.transAxes, fontsize=6.5, color="#a33")
    ax.set_xticks([]); ax.set_yticks([])


def coh_short(c):
    return c.replace("mRNAseq_", "").replace("CGGA_pooled_DL", "pooled")


def forest_axes(ax, ylabels, xlabel, vline=0.0):
    ax.axvline(vline, color="#444", lw=0.6, ls=(0, (3, 2)))
    ax.set_yticks(range(len(ylabels)))
    ax.set_yticklabels(ylabels)
    ax.set_ylim(-0.8, len(ylabels) - 0.2)
    ax.set_xlabel(xlabel)


# ---------------- A: E1 - контраст опухоль / контроль без глиомы ----------------
def panel_A(ax, conc):
    d = conc[conc.endpoint == "E1"].copy()
    keys = d[["cgga_cohort", "cgga_subset", "metric"]].drop_duplicates()
    keys["so"] = keys.metric.map({s: i for i, s in enumerate(SCORES)})
    keys = keys.sort_values(["cgga_subset", "so", "cgga_cohort"]).reset_index(drop=True)
    n = len(keys)
    labels = []
    for i, k in keys.iterrows():
        y = n - 1 - i
        sub = d[(d.cgga_cohort == k.cgga_cohort) & (d.cgga_subset == k.cgga_subset) & (d.metric == k.metric)]
        r = sub.iloc[0]
        ax.plot([r.cgga_lo, r.cgga_hi], [y, y], color=COH[k.cgga_cohort], lw=1.3, solid_capstyle="butt")
        ax.plot(r.cgga_est, y, "o", ms=3.4, color=COH[k.cgga_cohort])
        rec("A", f"{k.cgga_subset}|{SHORT[k.metric]}|{k.cgga_cohort}", r.cgga_est, r.cgga_lo, r.cgga_hi, "CGGA")
        for j, (_, t) in enumerate(sub.dropna(subset=["ref_est"]).drop_duplicates(["comparator", "ref_est", "ref_lo", "ref_hi"]).iterrows()):
            yy = y - 0.2 - 0.14 * j
            ax.plot([t.ref_lo, t.ref_hi], [yy, yy], color=TCGA_COL, lw=0.7)
            ax.plot(t.ref_est, yy, "D", ms=2.4, color=TCGA_COL)
            rec("A", f"{k.cgga_subset}|{SHORT[k.metric]}|{t.comparator}", t.ref_est, t.ref_lo, t.ref_hi, "Toil")
        bad = (sub.sign_concordant == False).any()  # noqa: E712
        labels.append(("× " if bad else "") + f"{k.cgga_subset} · {SHORT[k.metric]} · {coh_short(k.cgga_cohort)}")
    forest_axes(ax, labels[::-1], "Rank-score shift, tumor − control")
    for tl, lab in zip(ax.get_yticklabels(), labels[::-1]):
        if lab.startswith("×"):
            tl.set_color("#b22")
    ax.set_title("Tumor vs non-glioma control", loc="left", pad=3)
    ax.legend(handles=[Line2D([], [], marker="o", color=COH["mRNAseq_693"], lw=1.3, ms=3, label="CGGA 693"),
                       Line2D([], [], marker="o", color=COH["mRNAseq_325"], lw=1.3, ms=3, label="CGGA 325"),
                       Line2D([], [], marker="D", color=TCGA_COL, lw=0.7, ms=2.4, label="Toil (TCGA vs GTEx)")],
              frameon=False, fontsize=6, loc="lower right")


# ---------------- B: градиент GBM vs LGG внутри IDH-страт ----------------
def panel_B(ax, g):
    keys = g[["idh", "score"]].drop_duplicates()
    keys["so"] = keys.score.map({s: i for i, s in enumerate(SCORES)})
    keys = keys.sort_values(["idh", "so"]).reset_index(drop=True)
    n = len(keys)
    labels = []
    for i, k in keys.iterrows():
        y = n - 1 - i
        labels.append(f"{k.idh} · {SHORT[k.score]}")
        for off, coh in ((0.15, "mRNAseq_693"), (-0.15, "mRNAseq_325")):
            r = g[(g.idh == k.idh) & (g.score == k.score) & (g.cohort == coh)]
            if r.empty:
                continue
            r = r.iloc[0]
            ax.plot([r.lo, r.hi], [y + off, y + off], color=COH[coh], lw=1.3, solid_capstyle="butt")
            ax.plot(r.beta, y + off, "o", ms=3.2, color=COH[coh])
            rec("B", f"{k.idh}|{SHORT[k.score]}|{coh}", r.beta, r.lo, r.hi, f"n_GBM={r.n_GBM};n_LGG={r.n_LGG}")
    forest_axes(ax, labels[::-1], "Grade IV − II/III (rank units)")
    ax.set_title("Grade shift by IDH", loc="left", pad=3)


# ---------------- C: E2 - HR на 1 SD ----------------
def panel_C(ax, cx, cm, conc):
    cx = cx[cx.score == "HSP_family_balanced"]
    cm = cm[cm.score == "HSP_family_balanced"]
    rows = []
    for sub in ("all", "IDHwt_GBM"):
        for coh in ("mRNAseq_693", "mRNAseq_325"):
            r = cx[(cx.cohort == coh) & (cx["subset"] == sub)]
            if len(r):
                r = r.iloc[0]
                rows.append((sub, f"{coh_short(coh)} (n={int(r.n)}, ev={int(r.events)})", r.HR, r.lo, r.hi, COH[coh], "o"))
        r = cm[cm["subset"] == sub]
        if len(r):
            r = r.iloc[0]
            rows.append((sub, f"CGGA pooled (k={int(r.k)})", r.HR, r.lo, r.hi, COH["CGGA_pooled_DL"], "s"))
        if conc is not None:
            e2 = conc[(conc.endpoint == "E2") & (conc.cgga_subset == sub)].drop_duplicates("comparator")
            for _, t in e2.dropna(subset=["ref_est"]).iterrows():
                rows.append((sub, t.comparator.split(" (")[0], t.ref_est, t.ref_lo, t.ref_hi, TCGA_COL, "D"))
        rows.append((None, "", np.nan, np.nan, np.nan, None, None))
    rows = rows[:-1]
    n = len(rows)
    ylab = []
    for i, (sub, lab, hr, lo, hi, col, mk) in enumerate(rows):
        y = n - 1 - i
        if sub is None:
            ylab.append("")
            continue
        ax.plot([lo, hi], [y, y], color=col, lw=1.3, solid_capstyle="butt")
        ax.plot(hr, y, mk, ms=3.3, color=col)
        ylab.append(lab)
        rec("C", f"{sub}|{lab}", hr, lo, hi, "HR per 1 SD")
    ax.axvline(1.0, color="#444", lw=0.6, ls=(0, (3, 2)))
    ax.set_xscale("log")
    ax.set_xticks([0.7, 0.85, 1, 1.2, 1.5]); ax.set_xticklabels(["0.7", "0.85", "1", "1.2", "1.5"])
    ax.minorticks_off()
    ax.set_yticks(range(n)); ax.set_yticklabels(ylab[::-1]); ax.set_ylim(-0.8, n - 0.2)
    ax.set_xlabel("Hazard ratio per 1 SD (adjusted Cox)")
    # подписи страт
    for sub in ("all", "IDHwt_GBM"):
        idx = [i for i, r in enumerate(rows) if r[0] == sub]
        if idx:
            ax.text(0.99, 1 - (min(idx) - 0.4) / n, SUBLAB[sub], transform=ax.transAxes, ha="right", va="top", fontsize=6, fontweight="bold")
    ax.set_title("Overall survival", loc="left", pad=3)


# ---------------- D: E3 - координация семейств ----------------
def panel_D(ax, co, conc):
    subs = ["all", "IDHwt_GBM"]
    offs = {"mRNAseq_693": -0.14, "mRNAseq_325": 0.14}
    if conc is not None:
        e3 = conc[(conc.endpoint == "E3") & conc.metric.str.startswith("mean Fisher z")]
        if len(e3):
            r = e3.iloc[0]
            ax.axhspan(r.ref_lo, r.ref_hi, color="#e3e3e3", zorder=0)
            ax.axhline(r.ref_est, color="#777", lw=0.7, ls="--", zorder=1)
            rec("D", "TCGA tumors: median", r.ref_est, r.ref_lo, r.ref_hi, "range across cohorts")
            ax.text(1.46, r.ref_est, "TCGA cohorts\n(median, range)", fontsize=5.5, color="#555", va="center", ha="right")
    for i, s in enumerate(subs):
        for coh, off in offs.items():
            r = co[(co.cohort == coh) & (co["subset"] == s)]
            if r.empty:
                continue
            r = r.iloc[0]
            ax.plot([i + off] * 2, [r.lo, r.hi], color=COH[coh], lw=1.4)
            ax.plot(i + off, r.mean_fisher_z, "o", ms=3.6, color=COH[coh], zorder=3)
            ax.text(i + off, r.hi + 0.012, f"n={int(r.n)}", ha="center", fontsize=5.5, color=COH[coh])
            rec("D", f"{s}|{coh}", r.mean_fisher_z, r.lo, r.hi, f"n={int(r.n)}")
    ax.set_xticks(range(len(subs))); ax.set_xticklabels([SUBLAB[s] for s in subs])
    ax.set_xlim(-0.5, 1.5)
    ax.set_ylabel("Mean Fisher z, 28 family pairs")
    ax.set_title("Family coordination", loc="left", pad=3)


# ---------------- E: структура связей CGGA vs TCGA ----------------
def panel_E(ax, pc, edges):
    edges = edges.copy()
    edges["key"] = [("|".join(sorted([a, b]))) for a, b in zip(edges.family1, edges.family2)]
    tp = edges.groupby("key").rho_tumor.mean().rename("tcga")
    pc = pc.copy()
    pc["key"] = ["|".join(sorted([a, b])) for a, b in zip(pc.fam1, pc.fam2)]
    lim = [min(tp.min(), pc.rho.min()) - 0.05, max(tp.max(), pc.rho.max()) + 0.05]
    ax.plot(lim, lim, color="#aaa", lw=0.6, ls="--")
    txt = []
    for coh in ("mRNAseq_693", "mRNAseq_325"):
        m = pc[pc.cohort == coh].merge(tp, on="key")
        if m.empty:
            continue
        ax.scatter(m.tcga, m.rho, s=9, color=COH[coh], alpha=0.85, lw=0)
        rho = m.tcga.corr(m.rho, method="spearman")
        txt.append((coh, rho, len(m)))
        for _, r in m.iterrows():
            rec("E", f"{coh}|{r.key}", r.rho, np.nan, np.nan, f"tcga_mean_rho={r.tcga:.4f}")
    for i, (coh, rho, n) in enumerate(txt):
        ax.text(0.04, 0.95 - 0.09 * i, f"{coh_short(coh)}: Spearman ρ = {rho:.2f} (n = {n} pairs)", transform=ax.transAxes,
                fontsize=6, color=COH[coh], va="top")
    ax.set_xlim(lim); ax.set_ylim(lim)
    ax.set_xlabel(f"TCGA: mean tumor edge ρ ({edges.project.nunique()} cohorts)")
    ax.set_ylabel("CGGA tumor edge ρ")
    ax.set_title("Edges: all primary tumors", loc="left", pad=3)


# ---------------- F: РНК-белок по генам ----------------
def panel_F(ax, cn):
    fams = sorted(cn.family.dropna().unique())
    rng = np.random.default_rng(20261213)
    for i, f in enumerate(fams):
        z = cn[cn.family == f]
        y = np.full(len(z), i) + rng.uniform(-0.18, 0.18, len(z))
        sig = (z.FDR < 0.05).to_numpy()
        ax.scatter(z.rho[sig], y[sig], s=10, color="#0072B2", lw=0)
        ax.scatter(z.rho[~sig], y[~sig], s=10, facecolor="none", edgecolor="#0072B2", lw=0.5)
        ax.plot([z.rho.median()] * 2, [i - 0.3, i + 0.3], color="#222", lw=1.2)
        rec("F", f"{f}", z.rho.median(), z.rho.min(), z.rho.max(), f"n_genes={len(z)}")
        for r in z.itertuples():
            rec("F", r.symbol, r.rho, group=f"{f}; n={r.n}; q={r.FDR:.6g}")
    ax.axvline(0, color="#444", lw=0.6, ls=(0, (3, 2)))
    ax.set_yticks(range(len(fams)))
    ax.set_yticklabels([f"{f} ({(cn.family == f).sum()})" for f in fams])
    ax.invert_yaxis()
    ax.set_xlabel("RNA–protein Spearman ρ per gene")
    ax.set_title(f"RNA vs protein: {cn.symbol.nunique()} genes", loc="left", pad=3)


# ---------------- G: скор РНК vs скор белка ----------------
def panel_G(ax, ps):
    ax.scatter(ps.RNA_HSP, ps.PROT_HSP, s=12, color="#0072B2", alpha=0.85, lw=0)
    ok = ps[["RNA_HSP", "PROT_HSP"]].dropna()
    rho = ok.RNA_HSP.corr(ok.PROT_HSP, method="spearman")
    ax.text(0.04, 0.95, f"Spearman ρ = {rho:.3f}, n = {len(ok)}", transform=ax.transAxes, va="top", fontsize=6.5)
    rec("G", "RNA_HSP vs PROT_HSP Spearman", rho, np.nan, np.nan, f"n={len(ok)}")
    ax.set_xlabel("RNA score (family-balanced rank)")
    ax.set_ylabel("Protein chaperone score (z)")
    ax.set_title("RNA vs protein scores", loc="left", pad=3)


# ---------------- H: фосфо-сайты HSF1 ----------------
def panel_H(ax, ph):
    rng = np.random.default_rng(20261213)
    allr = ph.rho_vs_PROT_HSP.dropna()
    hs = ph[ph.hsf1_related].dropna(subset=["rho_vs_PROT_HSP"]).sort_values("feature")
    labels = [f"all panel rows ({len(allr)})"] + list(hs.feature)
    n = len(labels)
    ax.scatter(allr, n - 1 + rng.uniform(-0.2, 0.2, len(allr)), s=6, color="#bbbbbb", lw=0)
    ax.plot([allr.median()] * 2, [n - 1.3, n - 0.7], color="#444", lw=1.1)
    rec("H", "all panel phospho rows (median)", allr.median(), allr.min(), allr.max(), f"n={len(allr)}")
    for i, (_, r) in enumerate(hs.iterrows()):
        y = n - 2 - i
        ax.plot([0, r.rho_vs_PROT_HSP], [y, y], color="#D55E00", lw=1.6)
        ax.plot(r.rho_vs_PROT_HSP, y, "o", ms=3.6, color="#D55E00")
        rec("H", r.feature, r.rho_vs_PROT_HSP, np.nan, np.nan, "HSF1 phosphosite vs protein score")
    ax.axvline(0, color="#444", lw=0.6, ls=(0, (3, 2)))
    ax.set_yticks(range(n)); ax.set_yticklabels(labels[::-1]); ax.set_ylim(-0.8, n - 0.2)
    ax.set_xlabel("Spearman ρ with protein score")
    ax.set_title("HSF1 phosphosites", loc="left", pad=3)


def safe(name, ax, fn, *args):
    try:
        if any(a is None for a in args):
            raise FileNotFoundError("нет входного файла")
        fn(ax, *args)
    except Exception as e:  # noqa: BLE001
        problems.append(f"{name}: {type(e).__name__}: {e}")
        ax.cla()
        nodata(ax, f"{name}: нет данных\n({type(e).__name__})")


def main():
    conc = rd(CONC)
    cc = {k: rd(CGGA / f"cgga_{k}.tsv") for k in
          ("grade_gradient", "cox", "cox_meta", "family_coordination", "pair_corr",
           "rna_protein_concordance", "hsp_phospho_rows", "protein_score_samples")}
    edges = rd(NET / "HSP11_cohort_edges.tsv")
    if STRICT and missing:
        sys.exit("Нет входов:\n" + "\n".join(missing))

    fig = plt.figure(figsize=(6.75, 9.6))
    gs = fig.add_gridspec(4, 2, left=0.20, right=0.966, top=0.945, bottom=0.075, hspace=0.62, wspace=0.95)
    axes = {L: fig.add_subplot(gs[i // 2, i % 2]) for i, L in enumerate("ABCDEFGH")}

    safe("A", axes["A"], panel_A, conc)
    safe("B", axes["B"], panel_B, cc["grade_gradient"])
    safe("C", axes["C"], panel_C, cc["cox"], cc["cox_meta"], conc)
    safe("D", axes["D"], panel_D, cc["family_coordination"], conc)
    safe("E", axes["E"], panel_E, cc["pair_corr"], edges)
    safe("F", axes["F"], panel_F, cc["rna_protein_concordance"])
    safe("G", axes["G"], panel_G, cc["protein_score_samples"])
    safe("H", axes["H"], panel_H, cc["hsp_phospho_rows"])

    if STRICT and problems:
        sys.exit("Panel errors:\n" + "\n".join(problems))
    fig.canvas.draw()
    for L, ax in axes.items():
        pos = ax.get_position()
        x0 = 0.012 if L in "ACEG" else pos.x0 - 0.205
        fig.text(x0, pos.y1 + 0.022, L, fontsize=15, fontweight="bold", va="bottom", ha="left")
    fig.text(0.012, 0.012,
             f"CGGA external-consistency analysis; plan fixed before analysis (SAP commit {SAP_COMMIT}). "
             "Control contrast is batch-confounded; × = sign differs from Toil. Non-confirmatory.\n"
             "Values from saved tables (HSP23-HSP25); no model refit. Grey = TCGA/Toil references.",
             fontsize=5.5, color="#444", va="bottom")

    OUT_PDF.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT_PDF, format="pdf")
    if os.environ.get("CGGA_FIG_PNG") == "1":
        fig.savefig(OUT_PDF.with_suffix(".png"), dpi=200)
    OUT_SRC.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(src).to_csv(OUT_SRC, sep="\t", index=False, float_format="%.6g")
    print(f"Записано: {OUT_PDF} ({OUT_PDF.stat().st_size} байт); source data: {OUT_SRC} ({len(src)} строк)")
    if missing:
        print("Нет входов:", *missing, sep="\n  ")
    if problems:
        print("Проблемы по панелям:", *problems, sep="\n  ")
        if STRICT:
            sys.exit(1)


if __name__ == "__main__":
    main()
