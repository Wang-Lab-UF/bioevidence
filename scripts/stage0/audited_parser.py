"""论文 audited（主口径）解析器的**复刻实现**。

⚠ 官方代码库只发布了 strict 版（`src/prompt.py::parse_ranking`，重复或缺项一律
判失败）。榜单数字用的 audited 版**未随代码发布**，本文件按论文 Methods 的文字复刻：

> "The parser first looks for an exact double-quoted `ranking` array. If that
>  fails, it reads candidate identifiers **in the order of their first
>  occurrence** in the response. A response is considered eligible if it
>  contains **at least 80%** of the expected identifiers. Any omitted
>  identifiers are **appended after the explicit ranking in the prompt order**."

由此得到四条规则：
  1. 先取 `"ranking": [...]` 数组；取不到则退回全文；
  2. 标识符按**首次出现**排序，重复项丢弃（不判失败）；
  3. 命中率 ≥ 80%（N=50 即 ≥40 个）才算 eligible，否则不可计分；
  4. 缺失的标识符按 **prompt 顺序**（M01, M02, …）追加到末尾。

**已知的复刻不确定性**（论文未明说，必须随结果声明）：
  a. 论文没有写 JSON 数组内部出现重复时如何处理。本实现对两条抽取路径统一采用
     "首次出现"去重，因为规则 2 是解析器的通用描述。
  b. 论文没有写越界标识符（如 N=50 时出现 M51）如何处理。本实现沿用官方 strict
     版的做法：忽略越界项，不因其判失败。
  c. 追加顺序取 prompt 顺序 = 候选在 prompt 中的呈现顺序 = M01…M50。

本模块**不读取任何 fitness 标签**。
"""

from __future__ import annotations

import re
from typing import NamedTuple

ID_RE = re.compile(r"M\d{1,3}(?!\d)")
ARRAY_RE = re.compile(r'"ranking"\s*:\s*\[(.*?)\]', re.DOTALL)
MIN_FRACTION = 0.8


class AuditedResult(NamedTuple):
    ranking: list[str] | None       # eligible 时为完整排列，否则 None
    eligible: bool
    path: str                       # "json_array" | "first_occurrence" | "empty"
    n_explicit: int                 # 模型显式给出的唯一标识符数
    fraction: float                 # n_explicit / len(ids)
    n_duplicates_dropped: int
    n_appended: int                 # 按 prompt 顺序补齐的数量
    n_out_of_range: int


def parse_ranking_audited(text: str, ids: list[str],
                          min_fraction: float = MIN_FRACTION) -> AuditedResult:
    """按论文 audited 口径解析。返回排列与诊断信息。"""
    if not text or not text.strip():
        return AuditedResult(None, False, "empty", 0, 0.0, 0, 0, 0)

    idset = set(ids)
    m = ARRAY_RE.search(text)
    blob, path = (m.group(1), "json_array") if m else (text, "first_occurrence")

    seen: set[str] = set()
    order: list[str] = []
    dropped = out_of_range = 0
    for tok in ID_RE.findall(blob):
        norm = f"M{int(tok[1:]):02d}"
        if norm not in idset:
            out_of_range += 1
            continue
        if norm in seen:            # 规则 2：重复项丢弃，保留首次出现
            dropped += 1
            continue
        seen.add(norm)
        order.append(norm)

    n_explicit = len(order)
    fraction = n_explicit / len(ids) if ids else 0.0
    if fraction < min_fraction:     # 规则 3
        return AuditedResult(None, False, path, n_explicit, fraction,
                             dropped, 0, out_of_range)

    missing = [i for i in ids if i not in seen]     # 规则 4：按 prompt 顺序追加
    ranking = order + missing
    assert len(ranking) == len(ids) and len(set(ranking)) == len(ids)
    return AuditedResult(ranking, True, path, n_explicit, fraction,
                         dropped, len(missing), out_of_range)
