"""New Stage 1：生物学证据卡（`docs/new_stage1/new_stage1_plan.md`）。

本包只负责**构造与渲染证据卡**，不调用任何模型、不读实验标签、不写旧 stage 的结果目录。
纯 stdlib + 可选 Biopython，**不依赖 torch**——与 `protdecision.eval` 同样的约束，
使得卡片构造和审计可以在无 GPU 的登录节点或 CPU 作业里跑。

模块划分：
  guards        —— 标签读取防护（plan §4.1、§10.5）
  variant_diff  —— WT/mutant 逐位比较、位点与序列窗口（plan §5.1）
  cards         —— 卡片文本渲染与 A/B/C prompt 组装（plan §5.4、§10.4）
"""

from .guards import (
    LabelAccessError,
    assert_not_label_path,
    load_candidates,
)
from .variant_diff import (
    Mutation,
    SequenceWindow,
    VariantDiff,
    VariantDiffError,
    diff_variant,
)
from .cards import (
    CARD_FEATURE_VERSION,
    render_card,
    render_evidence_block,
    build_arm_prompt,
    strip_evidence_block,
)

__all__ = [
    "LabelAccessError", "assert_not_label_path", "load_candidates",
    "Mutation", "SequenceWindow", "VariantDiff", "VariantDiffError", "diff_variant",
    "CARD_FEATURE_VERSION", "render_card", "render_evidence_block",
    "build_arm_prompt", "strip_evidence_block",
]
