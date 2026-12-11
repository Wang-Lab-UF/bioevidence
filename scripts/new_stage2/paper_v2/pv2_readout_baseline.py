#!/usr/bin/env python
"""How far can you get by just reading the numbers out of the SE prompt?

The SE condition hands the model, per candidate, a block of evolutionary context
containing `Wild-type frequency`, `Mutant frequency`, `Site entropy` and a block
of structural context containing `Relative solvent accessibility`, `pLDDT` and a
neighbour count. Several of those are, on their own, ordinary fitness
predictors -- the leaderboard's own `Site_Independent` baseline (rho 0.3508) is
built from alignment frequencies alone.

So an arm that scores near 0.35 with evidence has not necessarily *reasoned*
about it; it may just be transcribing one column. This script measures that
ceiling directly: it parses the numbers back out of the very prompt files the
models were given and ranks candidates by each one alone, with no model in the
loop.

Every readout is scored through the same pipeline as every arm -- PG-LLM nested
macro inside each draw, then the mean of the three -- so the numbers land on the
same scale as the arms in exp_3_1.

Sign conventions are stated per readout rather than fitted: higher mutant
frequency should mean more tolerated, higher wild-type frequency and higher
pLDDT and lower solvent accessibility should mean more constrained. A readout
whose measured sign contradicts its stated one is reported, not silently
flipped, because flipping it would be fitting the direction to the labels.

Reads only. Writes one new directory.
"""
from __future__ import annotations

import csv, json, math, os, pathlib, re, sys

ROOT = pathlib.Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "scripts/new_stage2/paper_v2"))
sys.path.insert(0, str(ROOT / "scripts/stage0"))
import pv2_core as C                                   # noqa: E402

PROMPTS = ROOT / "data/processed/new_stage2/ns2_v1/prompts"
OUT = pathlib.Path(os.environ.get(
    "PV2_EXTRA_OUT", ROOT / "results/new_stage2/paper_v2_readout_baseline"))

CAND = re.compile(r"^Candidate (M\d{2})\s*$", re.M)
FIELDS = {
    "mut_freq":  (r"Mutant frequency:\s*([-\d.eE]+)", +1,
                  "突变体在 MSA 中的频率，越高越可能被容忍"),
    "wt_freq":   (r"Wild-type frequency:\s*([-\d.eE]+)", -1,
                  "野生型频率，越高说明该位点越保守、突变越可能有害"),
    "entropy":   (r"Site entropy \(bits\):\s*([-\d.eE]+)", +1,
                  "位点熵，越高越可变"),
    "rsa":       (r"Relative solvent accessibility:\s*([-\d.eE]+)", +1,
                  "相对溶剂可及性，越高越暴露、越可能容忍突变"),
    "plddt":     (r"pLDDT:\s*([-\d.eE]+)", -1,
                  "结构置信度，越高通常越是有序核心"),
    "neighbors": (r"Matching neighbors:\s*(\d+)", -1,
                  "8 A 内非局部邻居数，越多越埋藏"),
}
# the classic site-independent score
DERIVED = {
    "log_mut_over_wt": ("log(Mutant freq / Wild-type freq)", +1,
                        "站点 Site_Independent 基线用的就是这一类量"),
}
EPS = 1e-9


def parse_blocks(text: str) -> dict[str, dict[str, float]]:
    """candidate id -> {field: value}, taking the FIRST occurrence per block."""
    hits = list(CAND.finditer(text))
    out: dict[str, dict[str, float]] = {}
    for i, m in enumerate(hits):
        end = hits[i + 1].start() if i + 1 < len(hits) else len(text)
        body = text[m.start():end]
        d = out.setdefault(m.group(1), {})
        for name, (pat, _s, _d) in FIELDS.items():
            if name in d:
                continue
            g = re.search(pat, body)
            if g:
                try:
                    d[name] = float(g.group(1))
                except ValueError:
                    pass
    return out


def main() -> int:
    from scipy.stats import spearmanr
    OUT.mkdir(parents=True, exist_ok=True)
    meta = C.load_assay_meta()
    cells = C.load_main_episodes()

    rows: dict[str, list] = {k: [] for k in list(FIELDS) + list(DERIVED)}
    n_cells = n_missing = 0
    for cell in cells:
        f = PROMPTS / cell / "SE.txt"
        if not f.exists():
            n_missing += 1
            continue
        assay, draw = cell.rsplit("_n50_b", 1)
        variants, labels = C.main_truth(assay, draw)
        ids = [f"M{i:02d}" for i in range(1, len(variants) + 1)]
        truth = {m: float(labels[v["id"]]) for m, v in zip(ids, variants)}
        blocks = parse_blocks(f.read_text(encoding="utf-8"))
        n_cells += 1
        uni, fn = meta[assay]
        base = {"assay": assay, "draw": int(draw), "uniprot": uni, "function": fn, "cell": cell}
        for name in list(FIELDS) + list(DERIVED):
            if name in DERIVED:
                sel = [m for m in ids if blocks.get(m, {}).get("mut_freq") is not None
                       and blocks.get(m, {}).get("wt_freq") is not None]
                vals = [math.log((blocks[m]["mut_freq"] + EPS) / (blocks[m]["wt_freq"] + EPS))
                        for m in sel]
                sign = DERIVED[name][1]
            else:
                sel = [m for m in ids if blocks.get(m, {}).get(name) is not None]
                vals = [blocks[m][name] for m in sel]
                sign = FIELDS[name][1]
            if len(sel) < 3 or len(set(vals)) < 2:
                continue
            rho = spearmanr([sign * v for v in vals], [truth[m] for m in sel]).statistic
            if rho is not None and math.isfinite(rho):
                rows[name].append({**base, "spearman": float(rho), "n_candidates": len(sel)})

    print(f"解析了 {n_cells}/{len(cells)} 个 episode 的 SE 提示词"
          f"{f'，{n_missing} 个提示词缺失' if n_missing else ''}\n")
    out_rows = []
    for name in list(FIELDS) + list(DERIVED):
        v = rows[name]
        if not v:
            print(f"  {name:18s} 无可用数据")
            continue
        sign, desc = (FIELDS[name][1], FIELDS[name][2]) if name in FIELDS else \
                     (DERIVED[name][1], DERIVED[name][2])
        rho = C.nested_macro(v)
        out_rows.append({
            "readout": name, "label": DERIVED[name][0] if name in DERIVED else name,
            "stated_sign": "+1（值大 = fitness 高）" if sign > 0 else "-1（值大 = fitness 低）",
            "rho": round(rho, 4), "draw_se": round(C.draw_se(v) or 0, 4),
            "n_episodes": len(v), "n_assays": len({x["assay"] for x in v}),
            "note": desc,
        })
        print(f"  {name:18s} rho={rho:+.4f}  n={len(v):>3} episode / "
              f"{len({x['assay'] for x in v}):>3} assay   {desc}")

    # --- 各臂覆盖上的严格对照 ------------------------------------------------
    # 照抄基线 651 题全覆盖（它不会拒答），各臂只有 559-631 题。把基线限制到每个臂
    # 自己的可评分集上重算，才是同一批题的比较；否则差的那几十题本身难易不同，
    # "超出照抄线多少"就混进了覆盖差异。
    import pv2_registry as R, pv2_load as L
    snapdir = pathlib.Path(os.environ.get(
        "PV2_SNAPDIR", ROOT / "results/new_stage2/paper_v2_analysis_snap4"))
    snap = C.Snapshot.from_json(json.load(open(snapdir / "snapshot_manifest.json")))
    best = "log_mut_over_wt"
    by_cell = {r["cell"]: r for r in rows[best]}
    ARMS = [("Claude Haiku 4.5", "haiku_med_SE", "haiku_med_R"),
            ("Claude Opus 4.7", "opus47_med_SE", "opus47_med_R"),
            ("GPT-5.5", "gpt55_med_SE", "gpt55_med_R"),
            ("GPT-5.6 Sol", "gpt56_med_SE", "gpt56_med_R"),
            ("Claude Opus 5", "opus5_max_SE", "opus5_med_R"),
            ("Claude Opus 4.8", "opus48_med_SE", "opus48_med_R")]
    matched = []
    print("\n各臂覆盖上的严格对照（照抄基线 = log(Mutant/Wild-type freq)）")
    for label, se_k, r_k in ARMS:
        se_rows, _ = L.load_main_arm(R.ARMS[se_k], snap, meta, cells)
        r_rows, _ = L.load_main_arm(R.ARMS[r_k], snap, meta, cells)
        se_ok = {x["cell"]: x for x in se_rows if x["spearman"] is not None}
        r_ok = {x["cell"]: x for x in r_rows if x["spearman"] is not None}
        common = sorted(set(se_ok) & set(r_ok) & set(by_cell))
        if len(common) < 10:
            continue
        se = C.nested_macro([se_ok[c] for c in common])
        rr = C.nested_macro([r_ok[c] for c in common])
        ro = C.nested_macro([by_cell[c] for c in common])
        matched.append({"model": label, "n_common_cells": len(common),
                        "n_assays": len({by_cell[c]["assay"] for c in common}),
                        "rho_R": round(rr, 4), "rho_SE": round(se, 4),
                        "rho_readout": round(ro, 4),
                        "SE_minus_R": round(se - rr, 4),
                        "SE_minus_readout": round(se - ro, 4),
                        "readout_minus_R": round(ro - rr, 4)})
        print(f"  {label:18s} n={len(common):>3}  R {rr:.4f}  照抄 {ro:.4f}  SE {se:.4f}   "
              f"SE−R {se-rr:+.4f}   SE−照抄 {se-ro:+.4f}")
    if matched:
        with open(OUT / "readout_vs_arms.csv", "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(matched[0]))
            w.writeheader(); w.writerows(matched)
        print(f"-> {(OUT / 'readout_vs_arms.csv').relative_to(ROOT)}")

    out_rows.sort(key=lambda r: -r["rho"])
    with open(OUT / "readout_baseline.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out_rows[0])); w.writeheader(); w.writerows(out_rows)
    json.dump({
        "what": "rank candidates by one number copied out of the SE prompt, no model involved",
        "aggregation": "PG-LLM nested macro per draw, then draw mean (same as every arm)",
        "reference": {"Site_Independent (site leaderboard)": 0.3508,
                      "GPT-5.6 Sol medium SE": 0.4338},
        "caveats": [
            "符号是事先声明的，不按标签拟合；实测符号与声明相反的 readout 照实报告，不翻转。",
            "这是 own-coverage（651 题全部可解析，无模型拒答），"
            "与各 arm 的 own-coverage 同口径，但 arm 有拒答、覆盖略少。",
            "readout 之间高度相关（都源自同一份 MSA/结构注释），不可当作独立预测器叠加。",
        ]}, open(OUT / "readout_baseline_meta.json", "w"), ensure_ascii=False, indent=1)
    print(f"\n-> {(OUT / 'readout_baseline.csv').relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
