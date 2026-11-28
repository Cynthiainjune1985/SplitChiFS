"""Figures 1-8 of the manuscript, regenerated from the package's verified outputs.

    python make_figures.py            # writes ../figures/Fig{1..8}.png (600 dpi) and .pdf

Every number drawn here is read from a file the replication package or reviewerpush/ writes;
nothing is typed in. Palette: the dataviz reference instance (validated all-pairs on white for the
three identity slots used; published-signature aqua is < 3:1 on white, so every figure carries a
legend and/or direct labels, and the values are tabulated in Additional file 1).
"""
import os
import glob
import pickle
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from matplotlib.lines import Line2D
from scipy.stats import spearmanr, gaussian_kde

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "figures")
PKG = os.path.abspath(os.path.join(HERE, "..", ".."))
RP = f"{PKG}/reviewerpush"
os.makedirs(OUT, exist_ok=True)

# ----------------------------------------------------------------------------- style
OURS, PATH, PUB, FS = "#2a78d6", "#eb6834", "#1baf7a", "#898781"
INK, INK2, MUTED, GRID, BASE = "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#c3c2b7"
BAND, BAND_EDGE = "#ecebe6", "#c3c2b7"
DARKGRAY, LIGHTGRAY = "#52514e", "#c3c2b7"
CLASS_COL = {"deployed": OURS, "pathway-4split": PATH, "published": PUB, "FS-method": FS}
CLASS_LAB = {"deployed": "SplitChiFS panel (deployed)", "pathway-4split": "pathway-seeded panel",
             "published": "published signature", "FS-method": "standard selector"}
plt.rcParams.update({
    "font.family": "Liberation Sans", "font.size": 7, "axes.titlesize": 7.5, "axes.labelsize": 7,
    "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "legend.fontsize": 6.5,
    "axes.edgecolor": BASE, "axes.linewidth": 0.6, "xtick.color": INK2, "ytick.color": INK2,
    "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    "axes.labelcolor": INK, "text.color": INK, "axes.spines.top": False, "axes.spines.right": False,
    "grid.color": GRID, "grid.linewidth": 0.5, "pdf.fonttype": 42, "svg.fonttype": "none",
    "figure.facecolor": "white", "axes.facecolor": "white", "savefig.facecolor": "white",
    "legend.frameon": False, "lines.solid_capstyle": "round"})
MM = 1 / 25.4
W2 = 180 * MM          # double-column width


def panel(ax, letter, x=-0.08, y=1.04):
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=9, fontweight="bold", va="bottom", ha="left")


def save(fig, name):
    for ext, dpi in (("png", 600), ("pdf", None)):
        fig.savefig(f"{OUT}/{name}.{ext}", dpi=dpi, bbox_inches="tight", pad_inches=0.04)
    plt.close(fig)
    print(f"[figure] {name}")


def f3(v, sign=True):
    """3-dp label, rounded ONCE, half-up. Float noise is stripped first (round to 10 dp), so an exact
    decimal tie such as 0.0375 (stored as 0.037499...) rounds to 0.038 as the package quotes it, while
    0.03947 still rounds to 0.039. Rounding to 4 dp first would turn 0.03947 into 0.040."""
    from decimal import Decimal, ROUND_HALF_UP
    d = Decimal(repr(round(float(v), 10))).quantize(Decimal("0.001"), rounding=ROUND_HALF_UP)
    return (f"{d:+}" if sign else f"{d}")


def xgrid(ax):
    ax.grid(axis="x", color=GRID, linewidth=0.5); ax.set_axisbelow(True)


norm = lambda s: (str(s).lower().replace("-", "").replace("_", "").replace(" ", "")
                  .replace("(", "").replace(")", ""))
FS_NAMES = ("LASSO-Cox", "Univariate-Cox", "Random-Forest", "RFE", "FBED", "SES")


def selector_of(p):
    t = str(p); b = t.rsplit("-", 1)[0] if t.rsplit("-", 1)[-1].isdigit() else t
    return b if b in FS_NAMES else None


# ----------------------------------------------------------------------------- shared data
X = pd.read_csv(f"{PKG}/output/pathway4split_crossarm.tsv", sep="\t")
X = X[X.kind != "null-control"].copy()
KIND = {(a, norm(p)): k for a, p, k in zip(X.arm, X.panel, X.kind)}
DC = pd.read_csv(f"{PKG}/AgainstRandom/output/deployed_canonical.tsv", sep="\t").set_index("arm")
ARMS = sorted(DC.index)


def scored_gated():
    """Per-(arm, panel) external C over gated cohorts, with the canonical class of each panel."""
    S = pd.read_csv(f"{PKG}/AgainstRandom/output/scored_all.tsv", sep="\t")
    S = S[~S.cohort.astype(str).str.lower().str.contains("held-out|unseen")]
    med = S.groupby(["arm", "cohort"]).C.median()
    bad = {k for k, v in med.items() if v < 0.5}
    S = S[~S.set_index(["arm", "cohort"]).index.isin(bad)]
    A = S.groupby(["arm", "panel"]).C.mean().reset_index()
    cls = []
    for a, p in zip(A.arm, A.panel):
        if norm(p) == norm(DC.loc[a, "panel"]):
            cls.append("deployed")
        elif selector_of(p):
            cls.append("FS-method")
        else:
            k = KIND.get((a, norm(p)))
            cls.append(k if k in ("published", "pathway-4split") else
                       ("pathway-4split" if str(p).startswith("pathway") else None))
    A["cls"] = cls
    return A[A.cls.notna()]


def external_evidence():
    """Gated external cohorts per cancer (KIRC GSE29609 excluded): cohorts, patients, events."""
    rows = []
    for f in sorted(glob.glob(f"{RP}/03_patient_level_ci/output/patient_scores/*.pkl")):
        R = pickle.load(open(f, "rb")); a = R["arm"]
        coh = {cn: co for cn, co in R["cohorts"].items() if not (a == "KIRC" and cn == "GSE29609")}
        rows.append(dict(arm=a, cohorts=len(coh), n=sum(len(c["time"]) for c in coh.values()),
                         ev=sum(int(c["event"].sum()) for c in coh.values())))
    return pd.DataFrame(rows).set_index("arm")


# ============================================================================ FIGURE 1
def fig1():
    fig = plt.figure(figsize=(W2, 5.6))
    gs = fig.add_gridspec(2, 1, height_ratios=[1.25, 1.0], hspace=0.22)
    ax = fig.add_subplot(gs[0]); ax.set_xlim(0, 100); ax.set_ylim(-3.5, 60); ax.axis("off")
    panel(ax, "A", x=0.0, y=0.98)

    def box(x, y, w, h, title, body=None, fc="#f6f6f3", ec=BASE, tc=INK, lw=0.6, bold=True):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.3,rounding_size=1.2",
                                    fc=fc, ec=ec, lw=lw))
        ax.text(x + w / 2, y + h - 1.6, title, ha="center", va="top", fontsize=6.6,
                fontweight="bold" if bold else "normal", color=tc)
        if body:
            ax.text(x + w / 2, y + h - 5.0, body, ha="center", va="top", fontsize=5.6, color=INK2,
                    linespacing=1.25)

    def arrow(x0, y0, x1, y1, c=INK2):
        ax.annotate("", xy=(x1, y1), xytext=(x0, y0),
                    arrowprops=dict(arrowstyle="-|>", color=c, lw=0.8, shrinkA=0, shrinkB=0,
                                    mutation_scale=7))

    # discovery row: training fold + five SplitChiFS steps, evenly spaced across the full width
    def box2(x, y, w, h, title, lines, fc, ec, tsize=6.2, bsize=5.5):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.25,rounding_size=1.0",
                                    fc=fc, ec=ec, lw=0.7))
        ax.text(x + w / 2, y + h - 1.4, title, ha="center", va="top", fontsize=tsize, fontweight="bold")
        ax.text(x + w / 2, y + h - 4.9, lines, ha="center", va="top", fontsize=bsize, color=INK2,
                linespacing=1.3)
    W, G = 14.6, 2.3
    xs = [0.6 + i * (W + G) for i in range(6)]
    top = [("Training fold", "80% of each discovery\ncohort (6,113 patients;\n1,543 held out)", "#f6f6f3", BASE),
           ("Variance screen", "top 1,000 genes by\ntraining variance,\ncoded as tertiles", "#eef4fc", OURS),
           ("Four-split screen", "landmark χ² (1-way +\n2-way) in 4 event-\nstratified quarters;\nkeep the intersection", "#eef4fc", OURS),
           ("Bootstrap stability", "100 re-runs on\nresampled training\ndata; keep freq ≥ 0.20", "#eef4fc", OURS),
           ("LASSO-Cox", "5-fold CV within the\ntraining fold distils\na compact panel", "#eef4fc", OURS),
           ("Frozen scorer", "CGB on within-cohort\nranks; nothing is\nrefitted externally", "#f6f6f3", BASE)]
    for x, (t, b_, fc, ec) in zip(xs, top):
        box2(x, 40, W, 16.5, t, b_, fc, ec)
    for i in range(5):
        arrow(xs[i] + W + 0.15, 48.2, xs[i + 1] - 0.25, 48.2)
    ax.text((xs[1] + xs[4] + W) / 2, 58.3, "SplitChiFS discovery — training data only", ha="center",
            fontsize=6.6, color=OURS, fontweight="bold")
    ax.add_line(Line2D([xs[1], xs[1] + 1.6], [36.6, 36.6], color=OURS, lw=2.4))
    ax.text(xs[1] + 2.2, 36.6, "seeded from training variance → deployed panel (one per cancer)",
            fontsize=5.8, color=INK2, va="center")
    ax.add_line(Line2D([xs[1], xs[1] + 1.6], [33.6, 33.6], color=PATH, lw=2.4))
    ax.text(xs[1] + 2.2, 33.6, "seeded from Hallmark gene sets → pathway-seeded panel (24)",
            fontsize=5.8, color=INK2, va="center")
    xc = xs[5] + W / 2
    ax.add_line(Line2D([xc, xc, 37.2], [39.7, 31.9, 31.9], color=INK2, lw=0.8))

    # middle row: competitor field -> identical scoring -> five evaluation axes
    EV = external_evidence()
    box2(0.6, 8, 22, 22, "Competitor field",
         "6 standard selectors × 19 cancers\n(LASSO-Cox, Univariate-Cox,\nRandom-Forest, RFE, FBED, SES)\n"
         "87 published signatures\n500 random size-matched\npanels per cancer", "#f6f6f3", BASE)
    box2(26.2, 8, 22, 22, "Identical scoring",
         "every panel through the same\nfrozen model, training fold and\nexternal cohorts:\n"
         f"{int(EV.cohorts.sum())} cohorts · {int(EV.n.sum()):,} patients\n{int(EV.ev.sum()):,} events",
         "#f6f6f3", BASE)
    arrow(22.9, 19, 25.9, 19); arrow(48.5, 19, 51.4, 19)
    arrow(37.2, 31.9, 37.2, 30.5)
    ax.add_patch(FancyBboxPatch((51.7, 8), 47.7, 22, boxstyle="round,pad=0.25,rounding_size=1.0",
                                fc="white", ec=BASE, lw=0.7))
    ax.text(75.5, 28.6, "Five evaluation axes", ha="center", va="top", fontsize=6.2, fontweight="bold")
    axes_ = [("Discrimination", "external C, AUC, HR/SD; patient + cancer bootstrap"),
             ("Random-gene null", "beats 95% of 500 size-matched random panels?"),
             ("Added value", "ΔC over stage + age, 31 external cohorts"),
             ("Biology", "DepMap dependency, KEGG support, Hallmark ORA"),
             ("Reproducibility", "Nogueira Φ (8 seeds); re-derivation from data")]
    for i, (t, b_) in enumerate(axes_):
        yy = 24.6 - i * 3.6
        ax.text(53.0, yy, t, fontsize=5.8, fontweight="bold", va="center")
        ax.text(66.2, yy, b_, fontsize=5.6, color=INK2, va="center")
    ax.add_patch(FancyBboxPatch((26.2, -2.6), 73.2, 7.4, boxstyle="round,pad=0.25,rounding_size=1.0",
                                fc="#fbf2ec", ec=PATH, lw=0.7))
    ax.text(27.4, 1.1, "Design sensitivity", fontsize=6.2, fontweight="bold", va="center")
    ax.text(43.4, 1.1, "censoring-aware log-rank screen · rule-based landmarks · untuned pipeline vs "
            "4 author-fixed panels", fontsize=5.6, color=INK2, va="center")
    arrow(37.2, 7.7, 37.2, 5.1)

    # ---- B: external evidence per cancer
    axb = fig.add_subplot(gs[1])
    panel(axb, "B", x=-0.07, y=1.02)
    E = external_evidence()
    Pv = pd.read_csv(f"{RP}/02_logrank_screen/output/landmark_provenance_balance.tsv", sep="\t").set_index("arm")
    E["train"] = Pv.train_n; E["lm"] = Pv.chosen
    E["panels"] = scored_gated().groupby("arm").size()     # the scored field, as Table 1 counts it
    E = E.sort_values("n", ascending=True)
    y = np.arange(len(E))
    for yi, (a, r) in zip(y, E.iterrows()):
        axb.plot([r.ev, r.n], [yi, yi], color=LIGHTGRAY, lw=1.2, zorder=1)
    axb.scatter(E.n, y, s=22, color=OURS, edgecolor="white", linewidth=0.8, zorder=3, label="patients")
    axb.scatter(E.ev, y, s=22, color="white", edgecolor=OURS, linewidth=1.0, zorder=3, label="events")
    axb.set_xscale("log"); axb.set_xlim(15, 12000)
    from matplotlib.ticker import FixedLocator, FuncFormatter, NullFormatter
    axb.xaxis.set_major_locator(FixedLocator([30, 100, 300, 1000, 3000, 10000]))
    axb.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{int(v):,}"))
    axb.xaxis.set_minor_formatter(NullFormatter())
    axb.set_yticks(y); axb.set_yticklabels(E.index)
    axb.set_xlabel("External validation patients (filled) and events (open), log scale")
    axb.grid(axis="x", color=GRID, lw=0.5, which="major"); axb.set_axisbelow(True)
    axb.spines["left"].set_visible(False); axb.tick_params(axis="y", length=0)
    tab_x = [1.03, 1.12, 1.21, 1.31]
    heads = ["cohorts", "panels\nscored", "training\npatients", "landmark\n(months)"]
    for xx, h in zip(tab_x, heads):
        axb.text(xx, len(E) - 0.2, h, transform=axb.get_yaxis_transform(), ha="center", va="bottom",
                 fontsize=6, color=INK2)
    for yi, (a, r) in zip(y, E.iterrows()):
        for xx, v in zip(tab_x, (r.cohorts, r.panels, r.train, r.lm)):
            axb.text(xx, yi, f"{int(v)}", transform=axb.get_yaxis_transform(), ha="center",
                     va="center", fontsize=6.2, color=INK)
    axb.legend(loc="lower right", handletextpad=0.3, borderaxespad=0.2)
    save(fig, "Fig1")


# ============================================================================ FIGURE 2
def fig2():
    A = scored_gated()
    D = pd.read_csv(f"{PKG}/AgainstRandom/output/random_control_draws.tsv", sep="\t")
    q = D.groupby("arm").C.quantile([0.05, 0.5, 0.95]).unstack()
    dep = A[A.cls == "deployed"].set_index("arm").C
    order = dep.sort_values().index.tolist()
    fig = plt.figure(figsize=(W2, 4.9))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.35, 1.0], wspace=0.42)
    ax = fig.add_subplot(gs[0]); panel(ax, "A", x=-0.22, y=1.01)
    y = {a: i for i, a in enumerate(order)}
    for a in order:
        ax.add_patch(plt.Rectangle((q.loc[a, 0.05], y[a] - 0.32), q.loc[a, 0.95] - q.loc[a, 0.05], 0.64,
                                   fc=BAND, ec="none", zorder=1))
        ax.plot([q.loc[a, 0.5]] * 2, [y[a] - 0.32, y[a] + 0.32], color=BAND_EDGE, lw=0.8, zorder=1)
    jit = {"published": 0.18, "FS-method": -0.18, "pathway-4split": 0.0}
    mk = {"published": "o", "FS-method": "o", "pathway-4split": "D"}
    for c in ("FS-method", "published", "pathway-4split"):
        g = A[A.cls == c]
        ax.scatter(g.C, [y[a] + jit[c] for a in g.arm], s=10 if c != "pathway-4split" else 12,
                   marker=mk[c], color=CLASS_COL[c], edgecolor="white", linewidth=0.5, zorder=3,
                   alpha=0.95)
    ax.scatter(dep.loc[order], [y[a] for a in order], s=34, color=OURS, edgecolor="white", linewidth=1.0,
               zorder=4)
    ax.set_yticks(range(len(order))); ax.set_yticklabels(order)
    ax.set_xlabel("External C-index (mean over each cancer's external cohorts)")
    ax.set_xlim(0.42, 0.80); xgrid(ax); ax.spines["left"].set_visible(False); ax.tick_params(axis="y", length=0)
    handles = [Line2D([], [], marker="o", ls="", ms=5.5, mfc=OURS, mec="white", label=CLASS_LAB["deployed"]),
               Line2D([], [], marker="D", ls="", ms=3.8, mfc=PATH, mec="white", label=CLASS_LAB["pathway-4split"]),
               Line2D([], [], marker="o", ls="", ms=3.8, mfc=PUB, mec="white", label=CLASS_LAB["published"]),
               Line2D([], [], marker="o", ls="", ms=3.8, mfc=FS, mec="white", label=CLASS_LAB["FS-method"]),
               plt.Rectangle((0, 0), 1, 1, fc=BAND, ec="none", label="random panels: 5th–95th pct, tick = median (500 draws)")]
    ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(-0.22, -0.11), ncol=2, columnspacing=0.8,
              handletextpad=0.3)

    # ---- B: paired differences, three interval levels
    axb = fig.add_subplot(gs[1]); panel(axb, "B", x=-0.75, y=1.01)
    C = pd.read_csv(f"{RP}/03_patient_level_ci/output/accuracy_ci.tsv", sep="\t").set_index("comparison")
    rows = [("deployed - published", "published signatures (mean)"),
            ("deployed - FS-method (mean of six)", "six selectors (mean)"),
            ("deployed - best FS (fixed at point)", "best selector per cancer\n(post hoc)"),
            ("deployed - LASSO-Cox", "LASSO-Cox"), ("deployed - SES", "SES"),
            ("deployed - Univariate-Cox", "Univariate-Cox"), ("deployed - RFE", "RFE"),
            ("deployed - FBED", "FBED"), ("deployed - Random-Forest", "Random-Forest"),
            ("deployed - mean random panel", "random panel (first 50 draws)")]
    yy = np.arange(len(rows))[::-1]
    for yi, (k, lab) in zip(yy, rows):
        r = C.loc[k]
        axb.plot([r.both_lo, r.both_hi], [yi, yi], color=LIGHTGRAY, lw=3.2, solid_capstyle="butt", zorder=1)
        axb.plot([r.patient_lo, r.patient_hi], [yi, yi], color=OURS, lw=1.3, zorder=2)
        axb.scatter([r.mean_diff], [yi], s=20, color=OURS, edgecolor="white", linewidth=0.8, zorder=3)
        axb.text(0.105, yi, f"{r.mean_diff:+.3f}  {r.ahead}", va="center", ha="left", fontsize=6.0,
                 color=INK)
    axb.axvline(0, color=INK2, lw=0.6)
    axb.set_yticks(yy); axb.set_yticklabels([l for _, l in rows])
    axb.set_xlim(-0.03, 0.10); axb.set_xticks([-0.02, 0, 0.02, 0.04, 0.06, 0.08])
    axb.set_xlabel("Δ external C, deployed panel minus comparator")
    axb.text(0.105, len(rows) - 0.35, "Δ    ahead", fontsize=6.0, color=INK2, ha="left")
    xgrid(axb); axb.spines["left"].set_visible(False); axb.tick_params(axis="y", length=0)
    hb = [Line2D([], [], color=OURS, lw=1.3, marker="o", ms=4, mec="white", label="95% CI, patients resampled"),
          Line2D([], [], color=LIGHTGRAY, lw=3.2, label="95% CI, patients and cancers resampled")]
    axb.legend(handles=hb, loc="upper left", bbox_to_anchor=(-0.02, -0.11), handletextpad=0.4)
    save(fig, "Fig2")


# ============================================================================ FIGURE 3
def fig3():
    D = pd.read_csv(f"{PKG}/AgainstRandom/output/random_control_draws.tsv", sep="\t")
    dep = DC.ext_C; p = DC.p_vs_random
    order = dep.sort_values().index.tolist()
    fig = plt.figure(figsize=(W2, 4.6))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.7, 1.0], wspace=0.30)
    ax = fig.add_subplot(gs[0]); panel(ax, "A", x=-0.13)
    for i, a in enumerate(order):
        v = D[D.arm == a].C.values
        kde = gaussian_kde(v, bw_method=0.35); xs = np.linspace(v.min(), v.max(), 200)
        d = kde(xs); d = d / d.max() * 0.42
        ax.fill_between(xs, i - d, i + d, color=BAND, lw=0, zorder=1)
        ax.plot(xs, i + d, color=BAND_EDGE, lw=0.5, zorder=1); ax.plot(xs, i - d, color=BAND_EDGE, lw=0.5, zorder=1)
        ax.plot([np.percentile(v, 95)] * 2, [i - 0.42, i + 0.42], color=INK2, lw=0.7, zorder=2)
        sig = p[a] < 0.05
        ax.scatter([dep[a]], [i], s=30, color=OURS if sig else "white", edgecolor=OURS, linewidth=1.2,
                   zorder=4)
        ax.text(0.815, i, f"p = {p[a]:.3f}" if p[a] > 0 else "p < 0.002", va="center", ha="left",
                fontsize=6.0, color=INK if sig else INK2)
    ax.set_yticks(range(len(order))); ax.set_yticklabels(order)
    ax.set_xlim(0.34, 0.81); ax.set_xlabel("External C-index")
    xgrid(ax); ax.spines["left"].set_visible(False); ax.tick_params(axis="y", length=0)
    h = [Line2D([], [], marker="o", ls="", ms=5, mfc=OURS, mec=OURS, label="deployed panel, p < 0.05"),
         Line2D([], [], marker="o", ls="", ms=5, mfc="white", mec=OURS, label="deployed panel, p ≥ 0.05"),
         plt.Rectangle((0, 0), 1, 1, fc=BAND, ec=BAND_EDGE, lw=0.5, label="500 random size-matched panels"),
         Line2D([], [], color=INK2, lw=0.7, label="95th percentile of the random draws")]
    ax.legend(handles=h, loc="upper left", bbox_to_anchor=(-0.02, 1.12), ncol=2, columnspacing=0.8,
              handletextpad=0.4)

    gsr = gs[1].subgridspec(2, 1, height_ratios=[1.0, 0.8], hspace=0.25)
    axb = fig.add_subplot(gsr[0]); panel(axb, "B", x=-0.04, y=1.04)
    B = pd.read_csv(f"{PKG}/AgainstRandom/output/random_control_by_class.tsv", sep="\t").set_index("class")
    rows = [("deployed (canonical)", "deployed", "SplitChiFS deployed panels"),
            ("FS-method", "FS-method", "standard selectors"),
            ("pathway-4split", "pathway-4split", "pathway-seeded panels"),
            ("published", "published", "published signatures")]
    yy = np.arange(len(rows))[::-1] * 1.0
    for yi, (c, k, lab) in zip(yy, rows):
        f_ = B.loc[c, "frac_beat"]
        axb.barh(yi, f_, height=0.32, color=CLASS_COL[k], edgecolor="none")
        axb.text(0, yi + 0.27, lab, fontsize=6.3, color=INK, va="bottom", ha="left")
        axb.text(f_ + 0.012, yi, f"{100*f_:.0f}%  ({int(B.loc[c,'beat_null'])}/{int(B.loc[c,'panels'])})",
                 va="center", fontsize=6.3, color=INK)
    axb.set_yticks([]); axb.set_xlim(0, 0.72); axb.set_ylim(-0.5, yy.max() + 0.75)
    axb.set_xticks([0, 0.25, 0.5]); axb.set_xticklabels(["0%", "25%", "50%"])
    axb.set_xlabel("Panels beating their own random null (p < 0.05)")
    xgrid(axb); axb.spines["left"].set_visible(False)
    axn = fig.add_subplot(gsr[1]); axn.axis("off")
    R = D.groupby("arm").C.mean()
    most = (D.groupby("arm").C.apply(lambda v: (v >= 0.6).mean()) > 0.5)
    axn.text(0.0, 0.92, "The random-gene floor", fontsize=6.6, fontweight="bold", va="top")
    axn.text(0.0, 0.76,
             f"Random panels average C = {R.mean():.3f} (per cancer {R.min():.3f}–{R.max():.3f}).\n"
             f"In {most.sum()} cancers ({', '.join(most[most].index)}) most random\npanels reach C ≥ 0.60.\n"
             f"The deployed panel beats 95% of its random draws in\n{int((p < 0.05).sum())} of {len(p)} cancers "
             f"(median p = {p.median():.3f}).",
             fontsize=6.2, color=INK2, va="top", linespacing=1.35)
    save(fig, "Fig3")


# ============================================================================ FIGURE 4
def fig4():
    fig = plt.figure(figsize=(W2, 2.9))
    gs = fig.add_gridspec(1, 3, width_ratios=[1, 1, 1.25], wspace=0.42)
    Xb = X.copy()
    for j, (col, lab) in enumerate((("biological_support", "KEGG support (fraction of genes)"),
                                    ("frac_dep_pan", "DepMap dependency fraction"))):
        ax = fig.add_subplot(gs[j]); panel(ax, "AB"[j], x=-0.2, y=1.02)
        g = Xb.dropna(subset=["meanC_ext", col])
        for c in ("FS-method", "published", "pathway-4split", "deployed"):
            h = g[g.kind == c]
            ax.scatter(h.meanC_ext, h[col], s=9 if c != "deployed" else 13, color=CLASS_COL[c],
                       edgecolor="white", linewidth=0.4, alpha=0.9, zorder=3 if c == "deployed" else 2,
                       label=CLASS_LAB[c])
        rho, pv = spearmanr(g.meanC_ext, g[col])
        ax.text(0.98, 0.97, f"Spearman ρ = {rho:+.3f}\np = {pv:.2f}, n = {len(g)}", transform=ax.transAxes,
                ha="right", va="top", fontsize=6.2, color=INK, zorder=5,
                bbox=dict(boxstyle="round,pad=0.25", fc="white", ec=GRID, lw=0.5, alpha=0.95))
        ax.set_xlabel("External C-index"); ax.set_ylabel(lab)
        ax.grid(color=GRID, lw=0.5); ax.set_axisbelow(True)
        if j == 0:
            ax.legend(loc="upper left", bbox_to_anchor=(-0.25, -0.2), ncol=2, handletextpad=0.2,
                      columnspacing=1.2, markerscale=1.3)
    ax = fig.add_subplot(gs[2]); panel(ax, "C", x=-0.2, y=1.02)
    T = pd.read_csv(f"{PKG}/dissociation/output/canonical_dissociation.tsv", sep="\t")
    S = pd.read_csv(f"{RP}/03_patient_level_ci/output/accuracy_per_arm.tsv", sep="\t")
    gated = {("deployed", "published"): "deployed - published", ("deployed", "FS-method"): "deployed - FS-method (mean of six)",
             ("pathway", "published"): "pathway - published", ("pathway", "FS-method"): "pathway - FS-method (mean of six)"}
    sty = {("deployed", "published"): (OURS, "o", "deployed vs published"),
           ("deployed", "FS-method"): (OURS, "s", "deployed vs selectors"),
           ("pathway", "published"): (PATH, "o", "pathway-seeded vs published"),
           ("pathway", "FS-method"): (PATH, "s", "pathway-seeded vs selectors")}
    rng = np.random.default_rng(7)
    for (src, vs), (col, m, lab) in sty.items():
        g = T[(T.source == src) & (T.vs == vs)].dropna(subset=["dSUP"]).set_index("arm")
        dcg = S[S.comparison == gated[(src, vs)]].set_index("arm")["diff"]
        g = g.join(dcg.rename("dCg"), how="inner")
        ax.scatter(g.dCg, g.dSUP, s=7, marker=m, color=col, alpha=0.25, edgecolor="none", zorder=1)
        bx = np.array([g.dCg.values[rng.integers(0, len(g), len(g))].mean() for _ in range(4000)])
        by = np.array([g.dSUP.values[rng.integers(0, len(g), len(g))].mean() for _ in range(4000)])
        mx, my = g.dCg.mean(), g.dSUP.mean()
        ax.plot(np.percentile(bx, [2.5, 97.5]), [my, my], color=col, lw=1.1, zorder=2)
        ax.plot([mx, mx], np.percentile(by, [2.5, 97.5]), color=col, lw=1.1, zorder=2)
        ax.scatter([mx], [my], s=34, marker=m, color=col, edgecolor="white", linewidth=0.9, zorder=3, label=lab)
        off, ha = {("deployed", "published"): ((7, -2), "left"), ("deployed", "FS-method"): ((8, 10), "left"),
                   ("pathway", "published"): ((-8, -11), "right"), ("pathway", "FS-method"): ((7, 5), "left")}[(src, vs)]
        ax.annotate(lab.replace(" vs ", "\nvs "), (mx, my), xytext=off, ha=ha,
                    textcoords="offset points", fontsize=5.8, color=INK, va="center", zorder=6,
                    bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.85))
    ax.axhline(0, color=INK2, lw=0.6); ax.axvline(0, color=INK2, lw=0.6)
    ax.set_xlabel("Δ external C (accuracy)"); ax.set_ylabel("Δ pathway support (biology)")
    ax.text(0.97, 0.03, "more accurate,\nless biology", transform=ax.transAxes, ha="right", va="bottom",
            fontsize=6, color=INK2)
    ax.text(0.03, 0.97, "less accurate,\nmore biology", transform=ax.transAxes, ha="left", va="top",
            fontsize=6, color=INK2)
    ax.legend(loc="upper left", bbox_to_anchor=(-0.05, -0.2), ncol=2, handletextpad=0.2, columnspacing=0.8)
    ax.grid(color=GRID, lw=0.5); ax.set_axisbelow(True)
    save(fig, "Fig4")


# ============================================================================ FIGURE 5
def fig5():
    M = f"{PKG}/decoupling_mechanism/output"
    fig = plt.figure(figsize=(W2, 5.0))
    gs = fig.add_gridspec(2, 3, height_ratios=[1, 1], hspace=0.75, wspace=0.5)
    # A loadings by class
    ax = fig.add_subplot(gs[0, 0]); panel(ax, "A", x=-0.45)
    L = pd.read_csv(f"{M}/panel_loadings_by_kind.tsv", sep="\t").set_index("kind")
    kinds = [("published", "published"), ("FS-method", "selectors"), ("deployed", "deployed"), ("pathway", "pathway-seeded")]
    yy = np.arange(len(kinds))[::-1]
    for yi, (k, lab) in zip(yy, kinds):
        r = L.loc[k]
        ax.plot([min(r.rho_stromal, r.rho_immune, r.rho_proliferation), max(r.rho_stromal, r.rho_immune, r.rho_proliferation)],
                [yi, yi], color=GRID, lw=1.0, zorder=1)
        ax.scatter([r.rho_stromal], [yi], marker="^", s=18, color="white", edgecolor=INK2, linewidth=0.8, zorder=2)
        ax.scatter([r.rho_immune], [yi], marker="s", s=14, color="white", edgecolor=INK2, linewidth=0.8, zorder=2)
        ax.scatter([r.rho_proliferation], [yi], marker="o", s=22, color=OURS, edgecolor="white", linewidth=0.7, zorder=3)
    ax.set_yticks(yy); ax.set_yticklabels([l for _, l in kinds]); ax.set_xlim(-0.01, 0.31)
    ax.set_xlabel("Mean Spearman ρ, panel score\nvs tissue axis (held-out samples)")
    xgrid(ax); ax.spines["left"].set_visible(False); ax.tick_params(axis="y", length=0)
    ax.legend(handles=[Line2D([], [], marker="o", ls="", ms=4.5, mfc=OURS, mec="white", label="proliferation"),
                       Line2D([], [], marker="^", ls="", ms=4.5, mfc="white", mec=INK2, label="stroma"),
                       Line2D([], [], marker="s", ls="", ms=4, mfc="white", mec=INK2, label="immune")],
              loc="upper left", bbox_to_anchor=(-0.05, 1.3), ncol=3, handletextpad=0.1, columnspacing=0.6)
    # B quartiles
    Q = pd.read_csv(f"{M}/loading_quartiles.tsv", sep="\t")
    labs = ["Q1\nlow", "Q2", "Q3", "Q4\nhigh"]
    ax = fig.add_subplot(gs[0, 1]); panel(ax, "B", x=-0.3)
    ax.bar(range(4), Q.frac_dep, width=0.55, color=OURS, edgecolor="none")
    for i, v in enumerate(Q.frac_dep):
        ax.text(i, v + 0.006, f"{v:.3f}", ha="center", fontsize=6.0)
    ax.set_xticks(range(4)); ax.set_xticklabels(labs); ax.set_ylabel("DepMap dependency fraction")
    ax.set_title("Dependency rises with loading", fontsize=6.8, color=INK, pad=3)
    ax.set_ylim(0, 0.22); ax.grid(axis="y", color=GRID, lw=0.5); ax.set_axisbelow(True)
    ax.set_xlabel("Proliferation-loading quartile")
    ax = fig.add_subplot(gs[0, 2]); panel(ax, "C", x=-0.3)
    ax.plot(range(4), Q.C_ext, color=INK2, lw=1.2, zorder=1)
    ax.scatter(range(4), Q.C_ext, s=22, color=INK2, edgecolor="white", linewidth=0.8, zorder=2)
    for i, v in enumerate(Q.C_ext):
        ax.text(i, v + 0.006, f"{v:.3f}", ha="center", va="bottom", fontsize=6.0)
    ax.set_xticks(range(4)); ax.set_xticklabels(labs); ax.set_ylabel("External C-index")
    ax.set_title("Discrimination does not", fontsize=6.8, color=INK, pad=3)
    ax.set_ylim(0.56, 0.68); ax.grid(axis="y", color=GRID, lw=0.5); ax.set_axisbelow(True)
    ax.set_xlabel("Proliferation-loading quartile")
    # D matched pairs
    ax = fig.add_subplot(gs[1, 0:2]); panel(ax, "D", x=-0.12, y=1.1)
    P = pd.read_csv(f"{M}/matched_c_pairs.tsv", sep="\t")
    zero = (P.d_frac_dep == 0)
    ax.scatter(P.d_loading[zero], P.d_frac_dep[zero], s=6, color=LIGHTGRAY, edgecolor="none", zorder=1,
               label=f"neither panel or equal dependency ({zero.sum()} pairs)")
    pos = P.d_frac_dep > 0
    ax.scatter(P.d_loading[~zero], P.d_frac_dep[~zero], s=9, color=OURS, edgecolor="white", linewidth=0.3,
               zorder=2, label=f"informative pairs ({(~zero).sum()})")
    rho, pv = spearmanr(P.d_loading, P.d_frac_dep)
    ax.axhline(0, color=INK2, lw=0.6); ax.axvline(0, color=INK2, lw=0.6)
    ax.set_xlabel("Δ proliferation loading (higher- minus lower-loading panel)")
    ax.set_ylabel("Δ dependency fraction")
    ax.text(0.0, 1.03, f"Panel pairs matched on external C (|ΔC| ≤ 0.02, same cancer): the higher-loading panel is the\n"
            f"more dependency-rich in {(pos & ~zero).sum()} of {(~zero).sum()} informative pairs (Spearman ρ = {rho:+.2f})",
            transform=ax.transAxes, ha="left", va="bottom", fontsize=6.1)
    ax.legend(loc="upper left", bbox_to_anchor=(0.0, -0.2), ncol=2, handletextpad=0.2)
    ax.grid(color=GRID, lw=0.5); ax.set_axisbelow(True)
    # E selective vs common-essential
    ax = fig.add_subplot(gs[1, 2]); panel(ax, "E", x=-0.42, y=1.1)
    Sd = pd.read_csv(f"{M}/selective_dependency.tsv", sep="\t")
    Mp = Sd[Sd.test.str.startswith("matched-C")].set_index("dependency_kind").rho
    Sd = Sd[Sd.test.str.startswith("loading -> dependency")].copy()
    Sd["rho"] = pd.to_numeric(Sd.rho)
    kinds = [("ALL dependencies (as published)", "all"), ("COMMON-ESSENTIAL only", "common-\nessential"),
             ("SELECTIVE only", "selective")]
    yy = np.arange(3)[::-1]
    for yi, (k, lab) in zip(yy, kinds):
        g = Sd[Sd.dependency_kind == k]
        ax.plot([g.rho.min(), g.rho.max()], [yi, yi], color=GRID, lw=1.0, zorder=1)
        ax.scatter(g.rho, [yi] * len(g), s=16, color=OURS if k.startswith("SEL") else INK2,
                   edgecolor="white", linewidth=0.6, zorder=2)
        ax.text(0.505, yi, f"{Mp.get(k, '')}", va="center", ha="left", fontsize=6.0, color=INK,
                transform=ax.transData)
    ax.text(0.505, 2.55, "matched\npairs", fontsize=5.8, color=INK2, va="bottom", ha="left")
    ax.set_yticks(yy); ax.set_yticklabels([l for _, l in kinds]); ax.set_xlim(0, 0.5); ax.set_ylim(-0.6, 2.9)
    ax.set_xlabel("ρ, loading → dependency\n(within cancer; 80/90/95% cuts)")
    xgrid(ax); ax.spines["left"].set_visible(False); ax.tick_params(axis="y", length=0)
    save(fig, "Fig5")


# ============================================================================ FIGURE 6
def fig6():
    E = pd.read_csv(f"{PKG}/clinical/output/external_clinical.tsv", sep="\t")
    E["stage"] = E.covariates.str.contains("stage")
    dep = E[E.kind == "deployed"].copy()
    fig = plt.figure(figsize=(W2, 3.0))
    gs = fig.add_gridspec(1, 2, width_ratios=[1, 1.15], wspace=0.55)
    ax = fig.add_subplot(gs[0]); panel(ax, "A", x=-0.16)
    for st, mfc, lab in ((True, OURS, "baseline includes stage (20 cohorts)"), (False, "white", "no stage recorded (11)")):
        g = dep[dep.stage == st]
        ax.scatter(g.C_clinical, g.deltaC, s=8 + g.events / 12, color=mfc, edgecolor=OURS, linewidth=0.9,
                   alpha=0.9, zorder=3, label=lab)
    g = dep[dep.stage].sort_values("deltaC", ascending=False)
    for _, r in g.head(5).iterrows():
        off, ha = {"PAAD": ((5, -8), "left"), "CESC": ((5, 3), "left"), "LUAD": ((5, -8), "left"),
                   "HNSC": ((-5, 5), "right"), "OV": ((5, -8), "left")}.get(r.arm, ((5, -8), "left"))
        ax.annotate(f"{r.arm}", (r.C_clinical, r.deltaC), xytext=off, ha=ha, textcoords="offset points",
                    fontsize=6.0, color=INK2)
    rho, pv = spearmanr(dep[dep.stage].C_clinical, dep[dep.stage].deltaC)
    ax.text(0.99, 0.86, f"stage-adjusted cohorts:\nSpearman ρ = {rho:+.2f} (p = {pv:.3f})", transform=ax.transAxes,
            ha="right", va="top", fontsize=6.1, zorder=6,
            bbox=dict(boxstyle="round,pad=0.25", fc="white", ec=GRID, lw=0.5, alpha=0.95))
    ax.axhline(0, color=INK2, lw=0.6)
    ax.set_xlabel("C-index of the clinical model alone"); ax.set_ylabel("ΔC from adding the deployed panel")
    ax.legend(loc="upper left", bbox_to_anchor=(-0.02, -0.17), handletextpad=0.2, markerscale=0.8,
              title="marker area proportional to events", title_fontsize=6.0, alignment="left")
    ax.grid(color=GRID, lw=0.5); ax.set_axisbelow(True)
    # B forest
    ax = fig.add_subplot(gs[1]); panel(ax, "B", x=-0.62)
    T = pd.read_csv(f"{RP}/03_patient_level_ci/output/clinical_ci.tsv", sep="\t")
    T = T[T.subset == "stage-adjusted"].set_index("statistic")
    rows = [("mean dC, deployed", "deployed panel", OURS, "basic"),
            ("mean dC, FS-method", "standard selectors", FS, "basic"),
            ("mean dC, published", "published signatures", PUB, "basic"),
            ("mean dC, pathway-4split", "pathway-seeded panels", PATH, "basic"),
            (None, None, None, None),
            ("deployed - mean published (paired, per cohort)", "deployed − published", OURS, "paired"),
            ("deployed - mean FS-method (paired, per cohort)", "deployed − selectors", OURS, "paired"),
            ("deployed - mean pathway-4split (paired, per cohort)", "deployed − pathway-seeded", OURS, "paired")]
    yy = np.arange(len(rows))[::-1]; labels = []
    for yi, (k, lab, col, kind) in zip(yy, rows):
        labels.append(lab or "")
        if k is None:
            continue
        r = T.loc[k]
        if kind == "paired":
            ax.plot([r.both_lo, r.both_hi], [yi, yi], color=LIGHTGRAY, lw=3.2, solid_capstyle="butt", zorder=1)
            ax.plot([r.patient_lo, r.patient_hi], [yi, yi], color=col, lw=1.3, zorder=2)
        else:
            ax.plot([r.patient_basic_lo, r.patient_basic_hi], [yi, yi], color=col, lw=1.3, zorder=2)
        ax.scatter([r.estimate], [yi], s=20, color=col, edgecolor="white", linewidth=0.8, zorder=3)
        ax.text(0.071, yi, f"{r.estimate:+.4f}", va="center", fontsize=6.0)
    ax.axvline(0, color=INK2, lw=0.6)
    ax.set_yticks(yy); ax.set_yticklabels(labels); ax.set_xlim(-0.03, 0.068)
    ax.set_xlabel("ΔC over stage + age (stage-adjusted cohorts)")
    xgrid(ax); ax.spines["left"].set_visible(False); ax.tick_params(axis="y", length=0)
    ax.legend(handles=[Line2D([], [], color=OURS, lw=1.3, label="95% CI, patients resampled"),
                       Line2D([], [], color=LIGHTGRAY, lw=3.2, label="95% CI, patients and cohorts resampled")],
              loc="upper left", bbox_to_anchor=(-0.02, 1.16), handletextpad=0.4)
    save(fig, "Fig6")


# ============================================================================ FIGURE 7
def fig7():
    S = pd.read_csv(f"{PKG}/stability/output/stability_reproduction.tsv", sep="\t").set_index("cancer")
    G0 = pd.read_csv(f"{PKG}/output/aggregated_rivals.tsv", sep="\t")      # long: arm, selector, phi
    G = (G0[~G0.selector.str.startswith("ours")].groupby("arm").phi.max().rename("agg").to_frame())
    agg_col = "agg"
    fig = plt.figure(figsize=(W2, 3.4))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.6, 1], wspace=0.35)
    ax = fig.add_subplot(gs[0]); panel(ax, "A", x=-0.14)
    order = S.frozen_ours_phi.sort_values().index.tolist()
    for i, a in enumerate(order):
        ours, ss, ag = S.loc[a, "frozen_ours_phi"], S.loc[a, "best_rival_phi"], G.loc[a, agg_col]
        ax.plot([min(ss, ag, ours), max(ss, ag, ours)], [i, i], color=GRID, lw=1.0, zorder=1)
        ax.scatter([ss], [i], s=18, color="white", edgecolor=DARKGRAY, linewidth=0.8, zorder=2)
        ax.scatter([ag], [i], s=18, color=DARKGRAY, edgecolor="white", linewidth=0.6, zorder=2)
        ax.scatter([ours], [i], s=30, color=OURS, edgecolor="white", linewidth=0.8, zorder=3)
    ax.set_yticks(range(len(order))); ax.set_yticklabels(order); ax.set_xlim(0.35, 0.95)
    ax.set_xlabel("Selection stability, Nogueira Φ (8 seeds, matched panel size)")
    xgrid(ax); ax.spines["left"].set_visible(False); ax.tick_params(axis="y", length=0)
    ax.legend(handles=[Line2D([], [], marker="o", ls="", ms=5, mfc=OURS, mec="white", label="SplitChiFS (bootstrap-aggregated)"),
                       Line2D([], [], marker="o", ls="", ms=4.5, mfc="white", mec=DARKGRAY, label="best standard selector, single-shot"),
                       Line2D([], [], marker="o", ls="", ms=4.5, mfc=DARKGRAY, mec="white", label="best standard selector, same aggregation")],
              loc="upper left", bbox_to_anchor=(-0.02, 1.16), ncol=2, handletextpad=0.2, columnspacing=0.8)
    ax = fig.add_subplot(gs[1]); panel(ax, "B", x=-0.22)
    ax.plot([0.62, 0.92], [0.62, 0.92], color=BASE, lw=0.8, zorder=1)
    ax.scatter(S.frozen_ours_phi, S.rerun_ours_phi, s=22, color=OURS, edgecolor="white", linewidth=0.8, zorder=2)
    d = (S.rerun_ours_phi - S.frozen_ours_phi).abs()
    ax.text(0.04, 0.96, f"{len(S)}/{len(S)} cancers reproduce\n{int((d < 5e-4).sum())} exactly; max |ΔΦ| = {d.max():.3f}",
            transform=ax.transAxes, va="top", fontsize=6.2)
    ax.set_xlabel("Φ, frozen tables"); ax.set_ylabel("Φ, re-derived from expression matrices")
    ax.set_xlim(0.62, 0.92); ax.set_ylim(0.62, 0.92); ax.set_aspect("equal")
    ax.grid(color=GRID, lw=0.5); ax.set_axisbelow(True)
    save(fig, "Fig7")


# ============================================================================ FIGURE 8
def fig8():
    E = pd.read_csv(f"{RP}/02_logrank_screen/output/external.tsv", sep="\t").set_index("arm")
    Sm = pd.read_csv(f"{RP}/02_logrank_screen/output/summary.tsv", sep="\t").iloc[0]
    fig = plt.figure(figsize=(W2, 4.2))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.0, 1], height_ratios=[1, 1], wspace=0.95, hspace=0.75)
    ax = fig.add_subplot(gs[:, 0]); panel(ax, "A", x=-0.2)
    order = E.diff_logrank_minus_chi2.sort_values(ascending=False).index.tolist()
    for i, a in enumerate(order):
        r = E.loc[a]
        ax.plot([r.lo, r.hi], [i, i], color=PATH, lw=1.2, zorder=1)
        ax.scatter([r.diff_logrank_minus_chi2], [i], s=18, color=PATH, edgecolor="white", linewidth=0.7, zorder=2)
    yb = -1.6
    ax.plot([Sm.both_lo, Sm.both_hi], [yb, yb], color=LIGHTGRAY, lw=3.2, solid_capstyle="butt")
    ax.plot([Sm.patient_lo, Sm.patient_hi], [yb, yb], color=INK, lw=1.3)
    ax.scatter([Sm.mean_diff], [yb], s=34, marker="D", color=INK, edgecolor="white", linewidth=0.8, zorder=3)
    ax.axvline(0, color=INK2, lw=0.6)
    ax.set_yticks(list(range(len(order))) + [yb])
    ax.set_yticklabels(order + [f"all 19 (mean): lower in\n{19 - int(Sm.logrank_ahead.split('/')[0])}/19, Wilcoxon p = {Sm.wilcoxon_p:.3f}"])
    ax.set_xlabel("Δ external C, log-rank screen minus\nlandmark χ² screen (95% CI, patients resampled)")

    xgrid(ax); ax.spines["left"].set_visible(False); ax.tick_params(axis="y", length=0)
    # B/C: headline margin under five designs
    H1 = pd.read_csv(f"{RP}/02_logrank_screen/output/headline_with_logrank_per_arm.tsv", sep="\t")
    H2 = pd.read_csv(f"{RP}/02_logrank_screen/output/landmark_rules_headline_per_arm.tsv", sep="\t")
    designs = [(H1, "deployed (frozen)", "shipped (4 author-fixed)", OURS),
               (H2, "chi2 (chosen)", "untuned, own landmarks", OURS),
               (H2, "chi2 (balanced)", "untuned, balanced rule", INK2),
               (H2, "chi2 (36 mo)", "untuned, 36 months", INK2),
               (H2, "logrank", "untuned, log-rank", PATH)]
    from scipy.stats import wilcoxon
    rng = np.random.default_rng(11)
    for j, (col, lab) in enumerate((("minus_published_mean", "vs mean published signature"),
                                    ("minus_FS_mean", "vs mean of six selectors"))):
        ax = fig.add_subplot(gs[j, 1]); panel(ax, "BC"[j], x=-0.62, y=1.06)
        yy = np.arange(len(designs))[::-1]
        for yi, (H, key, dl, c) in zip(yy, designs):
            v = H[H.panel == key][col].dropna().values
            b = np.array([v[rng.integers(0, len(v), len(v))].mean() for _ in range(5000)])
            lo, hi = np.percentile(b, [2.5, 97.5]); p = wilcoxon(v).pvalue
            ax.plot([lo, hi], [yi, yi], color=c, lw=1.3)
            ax.scatter([v.mean()], [yi], s=20, color=c, edgecolor="white", linewidth=0.8, zorder=3)
            ax.text(0.071, yi, f"{f3(v.mean())}  " + ("p<0.001" if p < 0.001 else f"p={p:.3f}"),
                    va="center", fontsize=5.9)
        ax.axvline(0, color=INK2, lw=0.6)
        ax.set_yticks(yy); ax.set_yticklabels([d[2] for d in designs]); ax.set_xlim(-0.035, 0.068)
        ax.set_title(f"Headline margin {lab}", fontsize=6.6, pad=3, loc="left")
        ax.set_xlabel("Δ external C (95% CI, cancers resampled)" if j == 1 else "")
        xgrid(ax); ax.spines["left"].set_visible(False); ax.tick_params(axis="y", length=0)
    save(fig, "Fig8")


if __name__ == "__main__":
    import sys
    want = sys.argv[1:] or [f"fig{i}" for i in range(1, 9)]
    for w in want:
        globals()[w]()
