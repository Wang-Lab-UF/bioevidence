"""证据卡渲染与 A/B/C prompt 组装（plan §5.4、§10.4）。

**A 组必须与官方 renderer 逐字相同**，B/C 只在候选序列列表之后、原始最终排名
指令之前插入一个证据块。为了让「移除新增证据块后必须还原 A」可被机械验证，
`build_arm_prompt()` 返回 `(prompt, block)`，而 `strip_evidence_block()` 用同一个
block 字符串做一次删除——**不在 prompt 里放任何标记文本**，因为标记本身也会被
模型读到，等于给某一组额外信号。

插入点用官方最终指令的起始串定位。该指令是官方 prompt 的最后一段，形如
`Rank all 50 mutants from the one you predict ...`，前面隔一个空行。
"""

from __future__ import annotations

from .structure import StructureEvidence, render_structure_lines
from .variant_diff import VariantDiff

#: 卡片与 prompt 的版本号（plan §5.4）。**改动任何渲染文本都必须同时升版本**，
#: 否则不同版本的输出会被误当成同一条件下的结果。
CARD_FEATURE_VERSION = "new-stage1-evidence-v0.2"

#: 三个对照组（plan §2）。
ARMS = ("A", "B", "C")

#: New Stage 2 条件名 -> New Stage 1 的 arm 语义。
#: R=A（官方原样）、S=C（突变+结构）；E/SE 复用 B/C 的全部内容再追加进化段。
#: **A/B/C 的渲染结果一字未变**，New Stage 1 的 v0.2 产物仍可复现。
NS2_CONDITIONS = {"R": "A", "S": "C", "E": "B", "SE": "C"}

#: 进化段抬头。与结构段并列，同样声明未使用任何实验 fitness 标签。
_EVO_HEADER = ("Evolutionary context (weighted amino-acid frequencies from the "
               "ProteinGym MSA for this protein; no experimental fitness labels used):")

#: v0.2：措辞明确两件事——(a) 这是**野生型**结构环境，不是突变体结构预测；
#: (b) 没有使用任何实验 fitness 标签。旧版 "not measured mutant fitness"
#: 容易被读成「我们测过但没用」，改为直述未使用标签。
_STRUCT_HEADER = ("Wild-type structural context (computed from the wild-type "
                  "structure; no experimental fitness labels used):")

#: 官方最终指令的起始串，用于定位插入点。
_FINAL_INSTRUCTION_PREFIX = "\n\nRank all "


class PromptAssemblyError(RuntimeError):
    """无法在官方 prompt 里定位插入点，或插入后无法还原 A。"""


def render_evolution_lines(block: dict) -> list[str]:
    """一个位点的进化证据。状态不是 `ok` 时只写状态和原因，**不写任何频率**——
    编不出来的数字比没有数字更糟（用户决定 8：不得填 0 伪装成真实频率）。
    """
    st = block.get("status")
    if st != "ok":
        reason = {"outside_msa_range": "position lies outside the aligned region",
                  "wt_mismatch": "MSA wild-type residue disagrees with the assay "
                                 "wild type",
                  "no_standard_residue": "no standard amino acid observed at this "
                                         "column",
                  "insufficient_alignment_depth":
                      "the alignment for this protein retains too few effective "
                      "sequences to estimate residue frequencies"}.get(st, st)
        return [f"  Evolutionary evidence unavailable: {reason}"]
    return [
        f"  MSA depth: {block['msa_depth']} sequences "
        f"(effective {block['effective_depth']})",
        f"  Site coverage: {block['site_coverage']}",
        f"  Wild-type frequency: {block['wt_frequency']}",
        f"  Mutant frequency: {block.get('mutant_frequency')}",
        f"  Site entropy (bits): {block['site_entropy']}",
    ]


def render_card(diff: VariantDiff, arm: str,
                structures: dict[int, StructureEvidence] | None = None,
                evolution: dict[int, dict] | None = None) -> str:
    """渲染单张卡片。`arm="B"` 只出序列字段，`arm="C"` 在**完全相同的 B 内容后**
    追加结构段（plan §5.4）。`structures` 按 WT 1-based 位点索引。
    """
    if arm not in ("B", "C"):
        raise ValueError(f"只有 B/C 有卡片，收到 arm={arm!r}")

    label = "Mutation" if len(diff.mutations) == 1 else "Mutations"
    lines = [
        f"Candidate {diff.candidate_id}",
        f"{label}: {', '.join(m.shorthand for m in diff.mutations)}",
    ]
    for w in diff.windows:
        lines.append(f"Sequence window (WT positions {w.start}-{w.end}):")
        lines.append(f"  WT:      {w.wt}")
        lines.append(f"  Mutant:  {w.mutant}")

    if arm == "C":
        lines.append(_STRUCT_HEADER)
        structures = structures or {}
        for m in diff.mutations:
            ev = structures.get(m.position)
            if len(diff.mutations) > 1:
                lines.append(f"  Position {m.position}:")
            if ev is None:
                lines.append("  Structure evidence unavailable: "
                             "no structural feature computed for this position")
            else:
                lines.extend(render_structure_lines(ev))

    # 进化段：只有显式传入 evolution 时才出现，所以 A/B/C 的既有行为不变。
    if evolution:
        lines.append(_EVO_HEADER)
        for m in diff.mutations:
            if len(diff.mutations) > 1:
                lines.append(f"  Position {m.position}:")
            blk = evolution.get(m.position)
            if blk is None:
                lines.append("  Evolutionary evidence unavailable: "
                             "no MSA column mapped to this position")
            else:
                lines.extend(render_evolution_lines(blk))
    return "\n".join(lines)


def render_evidence_block(diffs: list[VariantDiff], arm: str,
                          structures: dict[str, dict[int, StructureEvidence]] | None = None,
                          evolution: dict[str, dict[int, dict]] | None = None) -> str:
    """把全体卡片按**官方候选顺序**拼成一个块（plan §5.4「全体卡片按官方候选顺序排列」）。

    `structures` 外层按 `candidate_id` 索引，内层按位点索引。
    """
    structures = structures or {}
    evolution = evolution or {}
    header = ("**Per-candidate evidence** (derived from the sequences above"
              + (" and the wild-type structure" if arm == "C" else "")
              + (" and an evolutionary alignment" if evolution else "")
              + "; no experimental fitness labels used):")
    cards = [render_card(d, arm, structures.get(d.candidate_id),
                         evolution.get(d.candidate_id)) for d in diffs]
    return "\n\n".join([header, *cards])


def build_arm_prompt(base_user_prompt: str, arm: str, block: str | None) -> tuple[str, str]:
    """返回 `(user_prompt, inserted_block)`。

    `base_user_prompt` 必须是官方 `prompt.build_user_prompt()` 的原样输出。
    A 组原样返回，`inserted_block` 为空串——保证 A 与官方逐字相同。
    """
    if arm not in ARMS:
        raise ValueError(f"未知 arm: {arm!r}")
    if arm == "A":
        return base_user_prompt, ""
    if not block:
        raise ValueError(f"arm={arm} 需要证据块")

    idx = base_user_prompt.rfind(_FINAL_INSTRUCTION_PREFIX)
    if idx < 0:
        raise PromptAssemblyError(
            f"官方 prompt 里找不到最终指令起始串 {_FINAL_INSTRUCTION_PREFIX!r}；"
            "官方 renderer 可能已变更，必须先核对再插入，不能盲目拼接"
        )
    inserted = "\n\n" + block
    out = base_user_prompt[:idx] + inserted + base_user_prompt[idx:]

    # 立即自检：删掉插入块必须逐字还原 A（plan §10.4）。这是 O(len) 的开销，
    # 但它把「组装出错」挡在写盘之前，而不是等审计阶段才发现。
    if strip_evidence_block(out, inserted) != base_user_prompt:
        raise PromptAssemblyError("插入证据块后无法还原原始 prompt——组装逻辑有误")
    return out, inserted


def strip_evidence_block(prompt: str, inserted_block: str) -> str:
    """从 B/C prompt 中移除证据块，应当逐字还原 A（plan §10.4）。"""
    if not inserted_block:
        return prompt
    return prompt.replace(inserted_block, "", 1)
