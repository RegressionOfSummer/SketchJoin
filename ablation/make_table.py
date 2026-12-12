#!/usr/bin/env python3
"""Turn the sweep CSVs into the LaTeX table of the frequent-part extension ablation.

Usage: python3 make_table.py out.tex Name1=results/a.csv [Name2=results/b.csv ...]
"""
import csv
import sys


def load(path):
    with open(path) as f:
        return list(csv.DictReader(f))


def pick(rows, kind, **kw):
    for r in rows:
        if r["tag"].split(":")[1] != kind:
            continue
        if all(abs(float(r[k]) - v) < 1e-9 for k, v in kw.items()):
            return r
    raise KeyError((kind, kw))


VARIANTS = [
    ("Oracle (never extends)", "oracle", {}),
    (r"$r=1.5$ (rehash)", "growth", {"growth": 1.5}),
    (r"$r=2$ (\algname{})", "growth", {"growth": 2}),
    (r"$r=3$", "growth", {"growth": 3}),
    (r"$r=4$", "growth", {"growth": 4}),
    (r"Evict $x=25\%$", "evict", {"evict": 0.25}),
    (r"Evict $x=50\%$", "evict", {"evict": 0.5}),
    (r"Evict $x=75\%$", "evict", {"evict": 0.75}),
    (r"Delay $\theta=5\%$", "theta", {"theta": 0.05}),
    (r"Delay $\theta=25\%$", "theta", {"theta": 0.25}),
    (r"Delay $\theta=50\%$", "theta", {"theta": 0.5}),
    ("No extension", "noext", {}),
]
RULE_AFTER = {0, 4, 7, 10}


def sci(x):
    m, e = f"{x:.2e}".split("e")
    return rf"${m}\!\times\!10^{{{int(e)}}}$"


def row(name, r):
    ext = float(r["expansions"])
    pause = float(r["pause_max_us"])
    cells = [
        name,
        f"{ext:.1f}",
        f"{float(r['fp_final_kb']):.0f}",
        f"{float(r['fp_load']):.2f}",
        "--" if ext == 0 else f"{pause:.0f}",
        f"{float(r['mops']):.1f}",
        f"{100 * float(r['evict_rate_topk']):.1f}",
        f"{float(r['hh_pr']):.3f}",
        f"{float(r['hh_rc']):.3f}",
        f"{float(r['hh_f1']):.3f}",
        f"{float(r['hh_aae']):.1f}",
        f"{float(r['hh_are']):.4f}",
        sci(float(r["ip_are"])),
    ]
    return " & ".join(cells) + r" \\"


def main():
    out = sys.argv[1]
    lines = []
    for arg in sys.argv[2:]:
        name, path = arg.rsplit("=", 1)
        rows = load(path)
        lines.append(rf"\midrule\multicolumn{{13}}{{l}}{{\textit{{{name}}}}} \\")
        lines.append(r"\midrule")
        for i, (label, kind, kw) in enumerate(VARIANTS):
            lines.append(row(label, pick(rows, kind, **kw)))
            if i in RULE_AFTER:
                lines.append(r"\cmidrule(lr){1-13}")
    with open(out, "w") as f:
        f.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
