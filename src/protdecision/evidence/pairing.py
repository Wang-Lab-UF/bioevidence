"""A/B/C 配对比较（plan §9.2）。

三条硬规则，都是为了不让"增益"来自选择性汇报：

1. **同一 episode 交集**。只在 A/B/C **都可计分**的 episode 上重算三组指标，
   否则 C 因为新增失败而丢掉几道难题，剩下的平均分自然更好看——那不是信息增益。
2. **缺失报 NA，不补 0**。plan §9.1 与 CLAUDE.md 都禁止把无法计分的题记为 0，
   常数预测没有 Spearman，记 0 等于把坏模型洗成中等模型。
3. **各组全量结果同时保留**，交集只是主分析口径，不能用来隐藏 C 新增的失败。

bootstrap 以**蛋白**为重采样单位（同一蛋白的所有 assay/draw 作为整体），
三个 arm 用**同一套**重采样权重——否则 arm 之间的差会混进重采样噪声。
"""

from __future__ import annotations

import math
import random
from dataclasses import dataclass, field

ARMS = ("A", "B", "C")


@dataclass(frozen=True)
class EpisodeScore:
    """一道题在某一组下的结果。`spearman=None` 表示**不可计分**，不是 0。"""

    episode_id: str
    arm: str
    uniprot_id: str
    function: str
    draw: int
    spearman: float | None
    failure: str | None = None


@dataclass
class PairedResult:
    n_intersection: int
    per_arm_mean: dict[str, float | None]
    diffs: dict[str, float | None]
    ci: dict[str, tuple[float, float] | None] = field(default_factory=dict)
    coverage: dict[str, dict] = field(default_factory=dict)
    notes: list[str] = field(default_factory=list)


def scorable_intersection(scores: list[EpisodeScore]) -> set[str]:
    """A/B/C 都有非 None Spearman 的 episode_id。"""
    by_arm: dict[str, set[str]] = {a: set() for a in ARMS}
    for s in scores:
        if s.arm in by_arm and s.spearman is not None:
            by_arm[s.arm].add(s.episode_id)
    return set.intersection(*(by_arm[a] for a in ARMS)) if all(by_arm.values()) else set()


def nested_macro(rows: list[EpisodeScore]) -> float | None:
    """官方 nested-macro：assay -> uniprot -> function，五类等权（plan §9.1）。

    这里 episode 即 (assay, draw)，同一 uniprot 下先平均，再在 function 内平均，
    最后类别间等权。**不跨 assay 混 fitness**，也不把不同 draw 的候选拼成一个排序。
    """
    vals = [r for r in rows if r.spearman is not None]
    if not vals:
        return None
    by_fn: dict[str, dict[str, list[float]]] = {}
    for r in vals:
        by_fn.setdefault(r.function, {}).setdefault(r.uniprot_id, []).append(r.spearman)
    fn_means = []
    for _fn, by_up in by_fn.items():
        up_means = [sum(v) / len(v) for v in by_up.values()]
        fn_means.append(sum(up_means) / len(up_means))
    return sum(fn_means) / len(fn_means)


def paired_compare(scores: list[EpisodeScore], *, n_boot: int = 2000,
                   seed: int = 20260911) -> PairedResult:
    """在交集上重算三组指标并给出配对差与 bootstrap CI。"""
    keep = scorable_intersection(scores)
    sub = [s for s in scores if s.episode_id in keep]
    per_arm = {a: nested_macro([s for s in sub if s.arm == a]) for a in ARMS}

    diffs: dict[str, float | None] = {}
    for name, hi, lo in (("C-B", "C", "B"), ("B-A", "B", "A"), ("C-A", "C", "A")):
        diffs[name] = (None if per_arm[hi] is None or per_arm[lo] is None
                       else per_arm[hi] - per_arm[lo])

    res = PairedResult(len(keep), per_arm, diffs)
    for a in ARMS:
        arm_rows = [s for s in scores if s.arm == a]
        res.coverage[a] = {
            "n_total": len(arm_rows),
            "n_scorable": sum(1 for s in arm_rows if s.spearman is not None),
            "n_failed": sum(1 for s in arm_rows if s.spearman is None),
            "full_set_nested_macro": nested_macro(arm_rows),
        }

    if not keep:
        res.notes.append("交集为空：无法做配对比较，报 NA 而不是 0")
        res.ci = {k: None for k in diffs}
        return res

    proteins = sorted({s.uniprot_id for s in sub})
    if len(proteins) < 3:
        res.notes.append(f"独立蛋白仅 {len(proteins)} 个，bootstrap CI 不可靠")
    by_protein: dict[str, list[EpisodeScore]] = {}
    for s in sub:
        by_protein.setdefault(s.uniprot_id, []).append(s)

    rng = random.Random(seed)
    boots: dict[str, list[float]] = {k: [] for k in diffs}
    for _ in range(n_boot):
        # 同一套重采样权重作用于三个 arm（plan §9.2）
        picked = [by_protein[rng.choice(proteins)] for _ in proteins]
        flat = [s for grp in picked for s in grp]
        m = {a: nested_macro([s for s in flat if s.arm == a]) for a in ARMS}
        for name, hi, lo in (("C-B", "C", "B"), ("B-A", "B", "A"), ("C-A", "C", "A")):
            if m[hi] is not None and m[lo] is not None:
                boots[name].append(m[hi] - m[lo])
    for name, vals in boots.items():
        if len(vals) < max(50, n_boot // 10):
            res.ci[name] = None
            res.notes.append(f"{name}: 有效 bootstrap 样本不足（{len(vals)}/{n_boot}）")
        else:
            vals.sort()
            lo_i = max(0, int(math.floor(0.025 * len(vals))))
            hi_i = min(len(vals) - 1, int(math.ceil(0.975 * len(vals))) - 1)
            res.ci[name] = (vals[lo_i], vals[hi_i])
    return res
