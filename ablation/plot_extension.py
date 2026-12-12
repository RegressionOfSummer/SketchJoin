#!/usr/bin/env python3
"""Plot the frequent-part extension ablation (one PDF per subfigure).

Usage: python3 plot_extension.py <out_dir> CAIDA=results/caida_minute.csv Zipf=results/zipf08.csv
"""
import csv
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

plt.rcParams.update({
    "font.size": 8, "axes.labelsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
    "legend.fontsize": 7, "pdf.fonttype": 42, "ps.fonttype": 42,
})
COLORS = ["#1f77b4", "#ff7f0e"]
HATCH = ["", "///"]
FIG = (1.75, 1.0)


def load(path):
    with open(path) as f:
        return list(csv.DictReader(f))


def pick(rows, kind, **kw):
    for r in rows:
        if r["tag"].split(":")[1] == kind and all(abs(float(r[k]) - v) < 1e-9 for k, v in kw.items()):
            return r
    raise KeyError((kind, kw))


FACTORS = [("1.5", {"growth": 1.5}), ("2", {"growth": 2}), ("3", {"growth": 3}), ("4", {"growth": 4})]
POLICIES = [
    ("Ours", "growth", {"growth": 2}),
    ("E25", "evict", {"evict": 0.25}),
    ("E50", "evict", {"evict": 0.5}),
    ("E75", "evict", {"evict": 0.75}),
    ("D5", "theta", {"theta": 0.05}),
    ("D25", "theta", {"theta": 0.25}),
    ("D50", "theta", {"theta": 0.5}),
    ("None", "noext", {}),
]


def bars(ax, labels, series, names):
    x = np.arange(len(labels))
    w = 0.8 / len(series)
    for i, (vals, name) in enumerate(zip(series, names)):
        ax.bar(x + (i - (len(series) - 1) / 2) * w, vals, w, label=name, color=COLORS[i],
               hatch=HATCH[i], edgecolor="black", linewidth=0.4)
    ax.set_xticks(x)
    ax.set_xticklabels(labels)


def save(fig, out_dir, name):
    fig.tight_layout(pad=0.2)
    fig.savefig(os.path.join(out_dir, name))
    plt.close(fig)


def main():
    out_dir = sys.argv[1]
    os.makedirs(out_dir, exist_ok=True)
    data = [(a.rsplit("=", 1)[0], load(a.rsplit("=", 1)[1])) for a in sys.argv[2:]]
    names = [n for n, _ in data]

    def series(rows_kind, field, norm=None, scale=1.0):
        out = []
        for _, rows in data:
            base = float(norm(rows)[field]) if norm else 1.0
            out.append([float(pick(rows, k, **kw)[field]) * scale / base for k, kw in rows_kind])
        return out

    fac = [("growth", kw) for _, kw in FACTORS]
    flab = [l for l, _ in FACTORS]
    oracle = lambda rows: pick(rows, "oracle")
    ours = lambda rows: pick(rows, "growth", growth=2)

    # (a) final FP size
    fig, ax = plt.subplots(figsize=FIG)
    bars(ax, flab, series(fac, "fp_final_kb"), names)
    ax.set_xlabel("Factor $r$")
    ax.set_ylabel("FP size (KB)")
    save(fig, out_dir, "ext_factor_mem.pdf")

    # (b) longest pause
    fig, ax = plt.subplots(figsize=FIG)
    bars(ax, flab, series(fac, "pause_max_us"), names)
    ax.set_xlabel("Factor $r$")
    ax.set_ylabel(r"Pause ($\mu$s)")
    ax.set_ylim(0, ax.get_ylim()[1] * 1.45)
    ax.legend(frameon=False, loc="upper right", ncol=2, handlelength=1.2, columnspacing=0.6)
    save(fig, out_dir, "ext_factor_pause.pdf")

    # (c) throughput
    fig, ax = plt.subplots(figsize=FIG)
    bars(ax, flab, series(fac, "mops"), names)
    ax.set_xlabel("Factor $r$")
    ax.set_ylabel("Throughput (Mops)")
    save(fig, out_dir, "ext_factor_tput.pdf")

    # (d) accuracy relative to Oracle
    fig, ax = plt.subplots(figsize=FIG)
    metrics = [("hh_f1", "F1"), ("hh_aae", "AAE"), ("hh_are", "ARE"), ("ip_are", "RE")]
    markers = ["o", "s", "^", "D"]
    x = np.arange(len(flab))
    for (field, lab), m in zip(metrics, markers):
        for j, (name, rows) in enumerate(data):
            base = float(oracle(rows)[field])
            v = [float(pick(rows, "growth", **kw)[field]) / base for _, kw in FACTORS]
            ax.plot(x + (j - 0.5) * 0.12, v, m, color=COLORS[j], markersize=4,
                    markerfacecolor="none" if j else COLORS[j],
                    label=lab if j == 0 else None)
    ax.axhline(1, color="gray", lw=0.6, ls="--")
    ax.set_xticks(x)
    ax.set_xticklabels(flab)
    ax.set_ylim(0.9, 1.1)
    ax.set_xlabel("Factor $r$")
    ax.set_ylabel("Metric / Oracle")
    ax.legend(frameon=False, ncol=2, loc="upper center", handletextpad=0.1, columnspacing=0.8)
    save(fig, out_dir, "ext_factor_acc.pdf")

    pol = [(k, kw) for _, k, kw in POLICIES]
    plab = [l for l, _, _ in POLICIES]
    wide = (1.75, 1.0)

    # (e) eviction rate of true top-500 items
    fig, ax = plt.subplots(figsize=wide)
    bars(ax, plab, series(pol, "evict_rate_topk", scale=100), names)
    ax.set_ylabel("Evicted (%)")
    ax.tick_params(axis="x", rotation=90, labelsize=6.5)
    save(fig, out_dir, "ext_policy_evict.pdf")

    # (f) F1 of top-500 items
    fig, ax = plt.subplots(figsize=wide)
    bars(ax, plab, series(pol, "hh_f1"), names)
    ax.set_ylabel("Top-500 F1")
    ax.set_ylim(0, 1.05)
    ax.tick_params(axis="x", rotation=90, labelsize=6.5)
    save(fig, out_dir, "ext_policy_f1.pdf")

    # (g) AAE of top-500 items relative to SketchJoin
    fig, ax = plt.subplots(figsize=wide)
    bars(ax, plab, series(pol, "hh_aae", norm=ours), names)
    ax.axhline(1, color="gray", lw=0.6, ls="--")
    ax.set_ylabel("AAE / Ours")
    ax.tick_params(axis="x", rotation=90, labelsize=6.5)
    save(fig, out_dir, "ext_policy_aae.pdf")

    # (h) inner product RE relative to SketchJoin
    fig, ax = plt.subplots(figsize=wide)
    bars(ax, plab, series(pol, "ip_are", norm=ours), names)
    ax.axhline(1, color="gray", lw=0.6, ls="--")
    ax.set_yscale("log")
    ax.set_ylabel("RE / Ours")
    ax.tick_params(axis="x", rotation=90, labelsize=6.5)
    save(fig, out_dir, "ext_policy_re.pdf")


if __name__ == "__main__":
    main()
