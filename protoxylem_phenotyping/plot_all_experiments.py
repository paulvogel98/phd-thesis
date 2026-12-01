"""One overview figure per experiment (155 mm wide): root length + pxp parameters, style of plot_pxp_analysis.ipynb.

Reads the cleaned CSVs from clean_data.py. Writes pxp_plots_all_experiments/pxp_plot_<experiment>.png (300 dpi,
exactly 155 mm wide) and a stats file (Kruskal-Wallis p per panel, letters, sample sizes) per experiment.
Experiments grown in several batches (column "Batch") get their points coloured by batch; stats pool the batches.
Tick labels drop the "Col-0+" prefix: rows without a genotype are Col-0.
"""
import re
from itertools import combinations
from pathlib import Path
from string import ascii_lowercase

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
from scipy.stats import kruskal, mannwhitneyu
from statsmodels.stats.multitest import multipletests

HERE = Path(__file__).parent
OUT = HERE / "pxp_plots_all_experiments"
root_data = pd.read_csv(HERE / "PV01-1_root-measurements_clean.csv")
pxp_data = pd.read_csv(HERE / "PV01-1_PX_phenotyping_data_clean.csv")

ROOT_PARAM = "Root length [mm]"
PXP_PARAMS = [c for c in pxp_data.columns if c.startswith("Mean ") and "circularity" not in c]
DOSE = re.compile(r"^(?P<dose>[\d.]+)-(?P<unit>µM|nM)-(?P<compound>.+)$")

MM = 1 / 25.4
WIDTH_MM, MAX_HEIGHT_MM = 155, 230
FONT, LABEL_FONT = 6, 7          # ticks/letters/legend, axis labels/title (6 pt minimum for these overview figures)
PALETTE = plt.rcParams["axes.prop_cycle"].by_key()["color"]      # tab10
plt.rcParams.update({"font.size": FONT, "axes.labelsize": LABEL_FONT, "xtick.labelsize": FONT,
                     "ytick.labelsize": FONT, "axes.linewidth": 0.6, "xtick.major.width": 0.6,
                     "ytick.major.width": 0.6, "xtick.major.size": 2, "ytick.major.size": 2,
                     "xtick.major.pad": 1.5, "ytick.major.pad": 1.5, "axes.labelpad": 2})


def axis_label(col):
    """'Mean band orientation [deg]' -> 'Band\\norientation'. Units go in the figure caption; all pxp values are
    per-vessel means, so 'Mean' is dropped too. Long labels wrap to fit the narrow panels."""
    label = re.sub(r"\s*\[.*?\]$", "", col).removeprefix("Mean ")
    label = label[0].upper() + label[1:]
    return label.replace(" ", "\n") if len(label) > 12 else label


def tick_label(treatment):
    """'Col-0+6-uM-CLPH' -> '6-uM-CLPH'; untreated 'Col-0' and mutants stay as they are."""
    return treatment[len("Col-0+"):] if treatment.startswith("Col-0+") else treatment


def compact_letters(ranked, significant_pairs):
    """Compact letter display (insert-absorb): treatments sharing a letter are not significantly different."""
    columns = [set(ranked)]
    for a, b in significant_pairs:
        split = []
        for col in columns:
            split += [col - {a}, col - {b}] if a in col and b in col else [col]
        columns = [c for i, c in enumerate(split)
                   if c and not any(c < d or (c == d and j < i) for j, d in enumerate(split))]
    columns.sort(key=lambda c: min(ranked.index(t) for t in c))
    return {t: "".join(ascii_lowercase[k] for k, c in enumerate(columns) if t in c) for t in ranked}


def significance_letters(df, xcol, order):
    """Kruskal-Wallis, then all pairwise Mann-Whitney U (BH-adjusted) -> letters by descending mean."""
    groups = {t: df.loc[df["Treatment"] == t, xcol].dropna() for t in order}
    groups = {t: g for t, g in groups.items() if len(g)}
    _, p_kw = kruskal(*groups.values())
    pairs = list(combinations(groups, 2))
    raw_p = [mannwhitneyu(groups[a], groups[b], alternative="two-sided").pvalue for a, b in pairs]
    reject = multipletests(raw_p, method="fdr_bh")[0]
    ranked = sorted(groups, key=lambda t: groups[t].mean(), reverse=True)
    return p_kw, compact_letters(ranked, [p for p, r in zip(pairs, reject) if r])


def treatment_order(treatments, control):
    """Control first, then Col-0 (BL alone, then each drug by name and dose, without before with BL), then mutants."""
    def key(t):
        if t == control:
            return (0,)
        genotype, *tokens = t.split("+")
        drugs, bl = [], 0.0
        for token in tokens:
            m = DOSE.match(token)
            if not m:
                continue                                   # DMSO
            dose_nm = float(m["dose"]) * (1000 if m["unit"] == "µM" else 1)
            if m["compound"] == "BL":
                bl = dose_nm
            else:
                drugs.append((m["compound"], dose_nm))
        return (1, genotype != "Col-0", genotype, bool(drugs), drugs, bl)
    return sorted(treatments, key=key)


def sample_sizes(root, pxp, treatments):
    """Replicates are numbered per batch, so a replicate is a (Batch, Replicate) pair."""
    reps = pxp.assign(rep=pxp["Batch"].astype(str) + "_" + pxp["Replicate"].astype(str))
    n = pd.DataFrame({"roots": root.groupby("Treatment").size(),
                      "vessels": pxp.groupby("Treatment").size(),
                      "replicates": reps.groupby("Treatment")["rep"].nunique()})
    n = n.reindex(treatments).fillna(0).astype(int)

    def span(col):
        if not (n[col] > 0).any():
            return "0"
        lo, hi = n[col][n[col] > 0].min(), n[col].max()
        return str(lo) if lo == hi else f"{lo}-{hi}"
    summary = f"n = {span('vessels')} vessels from {span('replicates')} replicates per treatment"
    if len(root):
        summary = f"n = {span('roots')} roots; " + summary
    return n.to_string(), summary


def plot_experiment(experiment):
    pxp = pxp_data[pxp_data["Experiment"] == experiment]
    root = root_data[root_data["Experiment"] == experiment]
    control = pxp.loc[pxp["Group"] == "C", "Treatment"].unique()
    assert len(control) == 1, f"{experiment}: expected one Group C treatment, found {list(control)}"
    control = control[0]
    treatments = treatment_order(set(pxp["Treatment"]) | set(root["Treatment"]), control)
    labels = [tick_label(t) for t in treatments]
    to_label = dict(zip(treatments, labels))
    batches = sorted(set(pxp["Batch"]) | set(root["Batch"]))
    multi_batch = len(batches) > 1

    panels = ([(root, ROOT_PARAM)] if len(root) else []) + [(pxp, c) for c in PXP_PARAMS]
    n = len(treatments)
    frame_in = 0.6 + (0.25 if multi_batch else 0)         # title, x ticks, two-line x labels (+ 2 legend lines)
    height_in = min(max(0.1 * n + frame_in, 1.4), MAX_HEIGHT_MM * MM)
    fig, axes = plt.subplots(1, len(panels), figsize=(WIDTH_MM * MM, height_in), sharey=True, layout="constrained")
    fig.get_layout_engine().set(w_pad=0.01, h_pad=0.01, wspace=0.01)
    # marker sizes follow the row pitch so bars and points stay inside their row
    row_pt = (height_in - frame_in) / n * 72
    bar_size = min(max(row_pt * 0.8, 4), 10)
    point_size = min(max(row_pt * 0.3, 1.5), 2.5)

    title = f"Experiment {experiment}" + ("" if len(root) else "  (no root-length data)")
    fig.suptitle(title, fontsize=LABEL_FONT)
    log = [f"=== {title} ===", f"control (dashed line): {control}"]

    for ax, (data, xcol) in zip(axes, panels):
        data = data.assign(Label=data["Treatment"].map(to_label))
        if (data["Treatment"] == control).any():
            ax.axvline(data.loc[data["Treatment"] == control, xcol].mean(),
                       color="grey", linestyle="--", linewidth=0.6, zorder=0)
        if multi_batch:
            sns.stripplot(data=data, y="Label", x=xcol, order=labels, hue="Batch",
                          palette={b: PALETTE[i] for i, b in enumerate(batches)}, alpha=.5, size=point_size,
                          legend=False, ax=ax)
            bar_color = "black"
        else:
            sns.stripplot(data=data, y="Label", x=xcol, order=labels, alpha=.3, size=point_size, ax=ax)
            bar_color = PALETTE[0]
        sns.pointplot(data=data, y="Label", x=xcol, order=labels, marker="|", linestyle="none", color=bar_color,
                      errorbar=None, markersize=bar_size, markeredgewidth=1.2, ax=ax)

        p_kw, letters = significance_letters(data, xcol, treatments)
        for treatment, letter in letters.items():     # letters just right of the panel, never over the points
            ax.text(1.03, treatments.index(treatment), letter, transform=ax.get_yaxis_transform(),
                    ha="left", va="center", fontsize=FONT)
        ax.set_ylabel("")
        ax.set_xlabel(axis_label(xcol))
        ax.xaxis.set_major_locator(MaxNLocator(nbins=2))
        log.append(f"{xcol}: Kruskal-Wallis p = {p_kw:.3g}")
        log.append("  letters: " + ", ".join(f"{t} {letters[t]}" for t in treatments if t in letters))

    if multi_batch:                                      # one legend line under the panels
        handles, names = [], []
        for i, b in enumerate(batches):
            r_dates = ", ".join(sorted(root.loc[root["Batch"] == b, "Date"].unique())) or "-"
            p_dates = ", ".join(sorted(pxp.loc[pxp["Batch"] == b, "Date"].unique())) or "-"
            handles.append(Line2D([], [], marker="o", linestyle="none", color=PALETTE[i], alpha=.7, markersize=3))
            names.append(f"Batch {b}: roots {r_dates}, PXP {p_dates}")
            log.append(f"batch {b}: roots {r_dates}; PXP {p_dates}")
        fig.legend(handles, names, loc="outside lower center", ncol=2, frameon=False, fontsize=FONT,
                   handletextpad=0.2, columnspacing=2, labelspacing=0.3)

    table, summary = sample_sizes(root, pxp, treatments)
    log += ["", table, summary]

    target = OUT / f"pxp_plot_{experiment}.png"
    tmp = OUT / f"_tmp_{experiment}.png"          # temp + swap: OneDrive can briefly lock the existing file
    fig.savefig(tmp, dpi=300)
    tmp.replace(target)
    plt.close(fig)
    (OUT / f"pxp_plot_{experiment}_stats.txt").write_text("\n".join(log) + "\n", encoding="utf-8")
    print(f"{experiment}: {n} treatments, {len(panels)} panels, {WIDTH_MM} x {height_in / MM:.0f} mm"
          + (f", {len(batches)} batches" if multi_batch else ""))


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True)
    for experiment in sorted(pxp_data["Experiment"].unique()):
        plot_experiment(experiment)
