"""WT 与 mutant 的逐位比较、位点与序列窗口（plan §5.1）。

**为什么不直接解析候选文件里的 variant ID。** 候选 ID（如 `L781I`、`A50D:G60S`）
看上去就是 mutation shorthand，但 plan §5.1 要求「与候选文件中的信息交叉验证，
但不能只相信字符串解析」：ID 的编号基准可能是 UniProt 全长而不是本 assay 的 WT，
不同 assay 的 WT 也可能是片段。所以**权威来源始终是逐位比较**，ID 只做交叉校验；
两者冲突时报错，不选其一。

**为什么长度不等一律报错。** 同长度逐位比较无法表示插入/缺失。plan §5.1 明确
「本版不偷偷套用单点替换规则处理 indel」——把 indel 硬塞成替换会产生大量假位点，
而且错误会一路传到结构映射和卡片里。宁可停下并记录。
"""

from __future__ import annotations

import hashlib
import re
from dataclasses import dataclass, field

#: 允许出现在序列里的残基字符。**未列出的字符一律报错**，包括 `-`（gap）、`*`、
#: 小写字母与数字——它们要么意味着 indel，要么意味着上游解析出了问题。
#: B/Z/J 是歧义码，X 是未知残基：允许出现在序列里，但**不允许作为突变的任一端**，
#: 因为「X50D」这种位点无法作为可追溯的生物学证据交给 LLM。
STANDARD_AA = set("ACDEFGHIKLMNPQRSTVWY")
AMBIGUOUS_AA = set("BZJXUO")
ALLOWED_AA = STANDARD_AA | AMBIGUOUS_AA

#: 位点上下游各取多少残基（plan §5.2 表：`±5 aa`）。
WINDOW_RADIUS = 5

#: 交叉校验用的 shorthand 形式，例如 `A50D`；多点以 `:` 或 `;` 或 `,` 分隔。
_SHORTHAND_RE = re.compile(r"^([A-Z])(\d+)([A-Z])$")
_SHORTHAND_SEP_RE = re.compile(r"[:;,]")


class VariantDiffError(ValueError):
    """WT/mutant 无法按同长度替换解释。**不可恢复**，调用方须记录并跳过该候选。"""


@dataclass(frozen=True)
class Mutation:
    """一个替换位点。`position` 是 **WT 的 1-based 位点**。"""

    position: int
    wt_aa: str
    mut_aa: str

    @property
    def shorthand(self) -> str:
        return f"{self.wt_aa}{self.position}{self.mut_aa}"


@dataclass(frozen=True)
class SequenceWindow:
    """某个位点周围的局部序列。`start`/`end` 都是 **1-based 闭区间 WT 位点**。

    `mutant` 取自**完整 mutant 序列的同一区间**，因此该窗口内若还有别的突变，
    也会自然显示出来（plan §5.1「局部 mutant 窗口保留该窗口内全部变化」）。
    `covered` 列出落在本窗口内的全部位点 shorthand，便于审计，不用于渲染判断。
    """

    focus_position: int
    start: int
    end: int
    wt: str
    mutant: str
    covered: tuple[str, ...] = field(default_factory=tuple)


@dataclass(frozen=True)
class VariantDiff:
    variant_id: str
    candidate_id: str
    mutations: tuple[Mutation, ...]
    windows: tuple[SequenceWindow, ...]
    wt_sha256: str
    variant_sequence_sha256: str
    #: 候选 ID 解析出的 shorthand 与逐位比较是否一致。
    #: `None` = ID 不是可识别的 shorthand，未做校验（不是失败）。
    id_crosscheck: bool | None


def _sha256(s: str) -> str:
    return hashlib.sha256(s.encode("utf-8")).hexdigest()


def _validate_alphabet(seq: str, what: str) -> None:
    bad = sorted({c for c in seq if c not in ALLOWED_AA})
    if bad:
        raise VariantDiffError(
            f"{what} 含无法解释的字符 {bad}（允许集合 {''.join(sorted(ALLOWED_AA))}）；"
            "gap/小写/数字通常意味着上游解析错误或 indel，本版不做猜测"
        )


def _parse_shorthand(variant_id: str) -> tuple[Mutation, ...] | None:
    """把候选 ID 解析成 shorthand；无法识别返回 `None`（**不是错误**）。"""
    parts = [p for p in _SHORTHAND_SEP_RE.split(variant_id.strip()) if p]
    if not parts:
        return None
    out = []
    for p in parts:
        m = _SHORTHAND_RE.match(p)
        if not m:
            return None
        out.append(Mutation(int(m.group(2)), m.group(1), m.group(3)))
    return tuple(sorted(out, key=lambda x: x.position))


def diff_variant(wt_seq: str, variant_seq: str, *, variant_id: str,
                 candidate_id: str, window_radius: int = WINDOW_RADIUS) -> VariantDiff:
    """逐位比较 WT 与 mutant，返回位点与窗口。

    位点按 WT 位置升序（plan §5.1）。**不筛选、不合并、不假设可加性**——
    有几个位点就报几个。
    """
    if len(wt_seq) != len(variant_seq):
        raise VariantDiffError(
            f"长度不等: WT={len(wt_seq)} mutant={len(variant_seq)}（候选 {candidate_id}/"
            f"{variant_id}）；同长度替换无法表示 indel，本版不做截断或对齐猜测"
        )
    if not wt_seq:
        raise VariantDiffError("WT 序列为空")
    _validate_alphabet(wt_seq, "WT 序列")
    _validate_alphabet(variant_seq, f"候选 {candidate_id} 的序列")

    muts = tuple(
        Mutation(i + 1, w, m)
        for i, (w, m) in enumerate(zip(wt_seq, variant_seq))
        if w != m
    )
    if not muts:
        raise VariantDiffError(
            f"候选 {candidate_id}/{variant_id} 与 WT 完全相同：没有可写进卡片的突变；"
            "这通常意味着候选文件或 WT 选错了，需人工确认而不是产出空卡片"
        )
    amb = [m.shorthand for m in muts if m.wt_aa not in STANDARD_AA or m.mut_aa not in STANDARD_AA]
    if amb:
        raise VariantDiffError(
            f"候选 {candidate_id} 的位点 {amb} 含歧义/未知残基，无法作为可追溯证据"
        )

    L = len(wt_seq)
    windows = []
    for m in muts:
        start = max(1, m.position - window_radius)
        end = min(L, m.position + window_radius)
        covered = tuple(x.shorthand for x in muts if start <= x.position <= end)
        windows.append(SequenceWindow(
            focus_position=m.position, start=start, end=end,
            wt=wt_seq[start - 1:end], mutant=variant_seq[start - 1:end],
            covered=covered,
        ))

    parsed = _parse_shorthand(variant_id)
    crosscheck: bool | None = None
    if parsed is not None:
        crosscheck = parsed == muts

    return VariantDiff(
        variant_id=variant_id, candidate_id=candidate_id,
        mutations=muts, windows=tuple(windows),
        wt_sha256=_sha256(wt_seq), variant_sequence_sha256=_sha256(variant_seq),
        id_crosscheck=crosscheck,
    )
