"""WT 结构证据的数据结构与呈现规则（plan §5.2、§5.3）。

**本模块目前只定义结构与渲染，不含 DSSP 计算。** 原因是实测
`shutil.which("mkdssp") is None`——protdecision 环境里没有 DSSP 可执行文件，
而 plan §8.1 明确「不自动安装包」。plan §5.2 同样要求「现在未检查安装情况，
不预写为『已就绪』」。因此计算部分留到依赖获批安装后再实现，
现在先让 C 组能**如实渲染缺失原因**，而不是假装有结构数据。

阈值全部是 plan §5.2 预先定下的特征定义，**不是从排序结果里挑出来的最优值**。
"""

from __future__ import annotations

from dataclasses import dataclass, field

#: pLDDT 低于此值时，不把该位点的 SSE/RSA/邻居当作可靠证据交给 LLM（plan §5.3）。
#: 注意是 `>=` 通过，所以 70.0 本身算可靠——边界行为有测试覆盖（plan §10.3）。
PLDDT_RELIABLE = 70.0

#: 空间邻居规则（plan §5.2）：同链、`abs(i-j)>2`、Cα 距离 <= 8 Å、最多列 6 个。
NEIGHBOR_MAX_DISTANCE_A = 8.0
NEIGHBOR_MIN_SEQ_SEPARATION = 2
NEIGHBOR_MAX_SHOWN = 6

#: DSSP 原始代码 -> 固定英文名称。
#:
#: **`-` 不是「未指派」。** Biopython 把 DSSP 的空白 SS 列映射成 `"-"`
#: （`Bio/PDB/DSSP.py:260`），而空白在 DSSP 里的含义是：该残基**已被计算**，
#: 但不属于 H/B/E/G/I/T/S/P 任何一种，即无规则结构（loop/irregular）。
#: 这与「DSSP 根本没覆盖该残基」是两回事——后者在本模块里表现为
#: `secondary_structure is None`，渲染时**单独写明未计算**，不并入本表。
#: plan §5.2「缺失不等于 coil」要求的正是这个区分。
DSSP_NAMES = {
    "H": "alpha helix",
    "B": "isolated beta-bridge",
    "E": "extended strand (beta sheet)",
    "G": "3-10 helix",
    "I": "pi helix",
    "T": "hydrogen bonded turn",
    "S": "bend",
    "P": "kappa helix (polyproline II)",
    "-": "loop/irregular, no regular secondary structure",
    " ": "loop/irregular, no regular secondary structure",
}

#: `structure_status` 的取值（plan §5.2 表）。
STRUCTURE_STATUSES = (
    "available",        # 映射成功且查询位点 pLDDT >= 阈值
    "low_confidence",   # 映射成功但查询位点 pLDDT < 阈值：显示置信度，屏蔽 SSE/RSA/邻居
    "missing",          # 没有可用结构文件
    "mapping_failed",   # 有结构但无法与本 assay 的 WT 建立唯一映射
    "partial_context",  # 片段结构：可列已覆盖的可靠邻居，不展示依赖完整环境的 RSA/SSE
)


@dataclass(frozen=True)
class Neighbor:
    """一个空间邻居。`position` 是 WT 1-based 位点。"""

    position: int
    aa: str
    distance_a: float


@dataclass(frozen=True)
class StructureEvidence:
    """单个位点的 WT 结构证据。

    所有字段都只描述 **WT context**；本结构体**不表示** mutant 结构变化、
    活性改变或真实 fitness（plan §5.3 末段）。
    """

    position: int
    status: str
    reason: str = ""
    plddt: float | None = None
    secondary_structure: str | None = None      # DSSP 原始码
    relative_solvent_accessibility: float | None = None
    neighbors: tuple[Neighbor, ...] = field(default_factory=tuple)
    n_matching_neighbors: int = 0
    truncated_neighbors: bool = False

    def __post_init__(self) -> None:
        if self.status not in STRUCTURE_STATUSES:
            raise ValueError(f"未知 structure_status: {self.status!r}")
        # plan §5.3：「片段结构……本版不展示依赖完整环境的片段 RSA/SSE」。
        # 片段的溶剂可及性会被缺失的邻接结构系统性高估，二级结构也可能因缺氢键
        # 伙伴而误判，所以这两个字段在 partial_context 下必须为空——
        # 在数据结构层挡住，而不是指望每个调用方都记得。
        if self.status == "partial_context" and (
                self.secondary_structure is not None
                or self.relative_solvent_accessibility is not None):
            raise ValueError(
                "partial_context 不得携带 SSE/RSA（plan §5.3）：片段环境下这两个值不可靠")

    @property
    def fields_reliable(self) -> bool:
        """SSE/RSA/邻居是否可作为可靠证据呈现。

        `low_confidence` 时仍显示 pLDDT，但屏蔽其余字段——plan §5.3：
        「不把其 SSE/RSA/空间邻居作为可靠证据交给 LLM」。
        """
        return self.status in ("available", "partial_context")


def render_structure_lines(ev: StructureEvidence) -> list[str]:
    """渲染卡片里的结构段（不含标题行），缩进 2 空格，与 plan §5.4 样例一致。"""
    out: list[str] = []
    if ev.status == "missing":
        return [f"  Structure evidence unavailable: {ev.reason or 'no structure for this protein'}"]
    if ev.status == "mapping_failed":
        return [f"  Structure evidence unavailable: could not map this position "
                f"to the structure ({ev.reason or 'no unique match'})"]

    # pLDDT 缺失时明写 not available，**绝不填默认值或省略**——省略会让读者
    # 以为这个位点没有置信度问题（plan §5.3「置信度不明时记为不可用」）。
    out.append(f"  pLDDT: {ev.plddt:.1f}" if ev.plddt is not None
               else "  pLDDT: not available")
    if not ev.fields_reliable:
        # low_confidence：显示置信度、屏蔽其余，并说明为什么屏蔽。
        out.append(f"  Local confidence below {PLDDT_RELIABLE:.0f}; "
                   "secondary structure, solvent accessibility and neighbors withheld "
                   "as unreliable for this position")
        return out

    # 两个字段各自区分「算出来了」与「没算」，不靠省略表达缺失。
    if ev.secondary_structure is not None:
        code = ev.secondary_structure
        name = DSSP_NAMES.get(code)
        if name is None:                         # DSSP 出了本表之外的码：如实标记
            name = f"unrecognised DSSP code {code!r}"
        out.insert(0, f"  Secondary structure: {code} ({name})")
    else:
        out.insert(0, "  Secondary structure: not computed "
                      "(DSSP did not cover this residue)")
    if ev.relative_solvent_accessibility is not None:
        out.insert(1, f"  Relative solvent accessibility: "
                      f"{ev.relative_solvent_accessibility:.3f}")
    else:
        out.insert(1, "  Relative solvent accessibility: not computed")
    shown = ", ".join(f"{n.aa}{n.position} ({n.distance_a:.2f} A)" for n in ev.neighbors)
    out.append(f"  Observed non-local CA neighbors within "
               f"{NEIGHBOR_MAX_DISTANCE_A:.0f} A: {shown if shown else 'none observed'}")
    context = "partial" if ev.status == "partial_context" else "complete"
    out.append(f"  Matching neighbors: {ev.n_matching_neighbors}; "
               f"shown: {len(ev.neighbors)}; context: {context}")
    return out
