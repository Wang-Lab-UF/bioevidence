#!/usr/bin/env python3
"""Render the paper-v2 paired-comparison CSV as a readable Markdown table."""

import csv
from pathlib import Path


ROOT = Path(__file__).resolve().parents[3]
SOURCE = ROOT / "results/new_stage2/paper_v2_analysis/paper_all_paired_comparisons.csv"
TARGET = ROOT / "results/new_stage2/paper_v2_analysis/paper_all_paired_comparisons.md"


def fmt(value: str, digits: int = 4) -> str:
    if not value:
        return "—"
    return f"{float(value):.{digits}f}"


def clean(value: str) -> str:
    return (value or "—").replace("|", "\\|").replace("\n", " ")


with SOURCE.open(newline="", encoding="utf-8") as handle:
    rows = list(csv.DictReader(handle))

snapshot = rows[0]["snapshot_time"] if rows else "—"
lines = [
    "# 公共集合配对比较总表",
    "",
    f"> 来源：`paper_all_paired_comparisons.csv`；快照：{snapshot}。",
    "> `Δ = A − B`；正值表示 A 更好，负值表示 B 更好。`显著`表示 bootstrap 95% CI 不跨 0。",
    "> `跨通道=是`表示 ours 与 site/paper bundle 等不同来源之间的比较，应谨慎解释。",
    "",
    "| 实验 | 范围 | A | B | 公共 episode/cell | 公共 assay | A 分数 | B 分数 | Δ(A−B) | 95% CI | 显著 | 跨通道 | 状态 | 备注 |",
    "|---|---|---|---|---:|---:|---:|---:|---:|---|:---:|:---:|---|---|",
]

scope_labels = {
    "matched_shared_coverage": "共同覆盖",
    "complete_three_draw_assays": "三次 draw 完整",
}

for row in rows:
    ci = "—"
    if row["ci_lo"] and row["ci_hi"]:
        ci = f"[{fmt(row['ci_lo'])}, {fmt(row['ci_hi'])}]"
    significant = "是" if row["ci_excludes_zero"] == "True" else "否"
    cross_channel = "是" if row["cross_channel"] == "True" else "否"
    values = [
        row["paper_section"],
        scope_labels.get(row["scope"], row["scope"]),
        row["arm_hi_label"],
        row["arm_lo_label"],
        row["n_common_cells"],
        row["n_common_assays"],
        fmt(row["rho_hi"]),
        fmt(row["rho_lo"]),
        fmt(row["delta"]),
        ci,
        significant,
        cross_channel,
        row["status"],
        row["note"],
    ]
    lines.append("| " + " | ".join(clean(value) for value in values) + " |")

TARGET.write_text("\n".join(lines) + "\n", encoding="utf-8")
print(f"Wrote {len(rows)} comparisons to {TARGET}")
