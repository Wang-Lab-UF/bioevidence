"""从 WT 的 AF2 PDB 计算结构证据（plan §5.2、§5.3）。

依赖（plan §5.2「固定具体 DSSP、Biopython 版本与依赖锁」）：
  - Biopython 1.88 的 `Bio.PDB`
  - the cluster module `dssp/4.5.3` -> `<module prefix>/dssp/4.5.3/bin/mkdssp`
    **未安装进 conda 环境**；调用方须先 `module load dssp/4.5.3`，
    或把该 bin 目录加入 PATH。缺失时本模块报错而不是退化成"没有结构"。

映射规则（plan §5.3）刻意保守：只接受**完整精确匹配**或**唯一的精确子串匹配**，
一律不猜 offset。结构比 WT 长时用实际匹配起点，不截前 L 个残基；
多条链都能匹配时判为失败，不混链。
"""

from __future__ import annotations

import hashlib
import math
import shutil
from dataclasses import dataclass
from pathlib import Path

from .structure import (
    NEIGHBOR_MAX_DISTANCE_A, NEIGHBOR_MAX_SHOWN, NEIGHBOR_MIN_SEQ_SEPARATION,
    PLDDT_RELIABLE, Neighbor, StructureEvidence,
)

#: 本模块的特征版本，进缓存键（plan §5.3）。渲染或阈值一变就必须升。
FEATURE_VERSION = "wt-struct-v0.1"

_THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V",
}


class StructureToolError(RuntimeError):
    """DSSP 等外部依赖不可用。**不是"结构缺失"**，必须让调用方停下来修环境。"""


@dataclass(frozen=True)
class ChainResidues:
    chain_id: str
    seq: str
    #: 与 `seq` 等长，元素为 `(resnum, icode)`，保留 insertion code（plan §5.3）。
    keys: tuple[tuple[int, str], ...]


@dataclass(frozen=True)
class WTMapping:
    ok: bool
    reason: str = ""
    model_id: int | None = None
    chain_id: str | None = None
    #: WT 1-based 位点 -> 结构残基 `(resnum, icode)`；只含被结构覆盖的位点。
    wt_to_residue: dict[int, tuple[int, str]] | None = None
    #: 结构是否只覆盖 WT 的一部分（plan §5.3 的 `partial_context`）。
    partial: bool = False
    coverage: float = 0.0


def require_dssp() -> str:
    exe = shutil.which("mkdssp") or shutil.which("dssp")
    if not exe:
        raise StructureToolError(
            "找不到 mkdssp/dssp。在基于 module 的集群上先 `module load dssp/4.5.3`；"
            "缺依赖不能当成结构缺失，会把工程问题伪装成实验发现（plan §5.3）")
    return exe


def sha256_file(path: str | Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def cache_key(wt_seq: str, structure_path: str | Path) -> str:
    """plan §5.3：缓存键 = WT 序列 SHA + 结构 SHA + 特征版本。

    同一 UniProt 可以有不同 WT，所以**不能**用 UniProt 当键——那正是
    「给所有 assay 共用『其中一个 WT 匹配成功』的结论」这个错误的来源。
    """
    wt_sha = hashlib.sha256(wt_seq.encode("utf-8")).hexdigest()
    return f"{wt_sha}:{sha256_file(structure_path)}:{FEATURE_VERSION}"


def _select_altloc(residue):
    """同一原子有多个替代构象时固定选最高 occupancy，平局按 altloc 字典序（plan §5.3）。"""
    for atom in residue:
        if atom.is_disordered():
            best = max(atom, key=lambda a: (a.get_occupancy() or 0.0,
                                            -ord((a.get_altloc() or " ")[0])))
            atom.disordered_select(best.get_altloc())


def extract_chains(model) -> list[ChainResidues]:
    """把一个 model 的每条链抽成一维序列 + 残基键。跳过水与非标准残基。"""
    out = []
    for chain in model:
        seq, keys = [], []
        for res in chain:
            het, resnum, icode = res.get_id()
            if het.strip():                      # HETATM / 水：不进序列
                continue
            one = _THREE_TO_ONE.get(res.get_resname().upper())
            if one is None:                      # 非标准残基：不猜测，不补
                continue
            _select_altloc(res)
            seq.append(one)
            keys.append((int(resnum), (icode or " ").strip()))
        if seq:
            out.append(ChainResidues(chain.get_id(), "".join(seq), tuple(keys)))
    return out


def map_wt(wt_seq: str, chains: list[ChainResidues], model_id: int = 0) -> WTMapping:
    """把 WT 序列唯一地映射到某条链（plan §5.3）。"""
    exact = [c for c in chains if c.seq == wt_seq]
    contains = [c for c in chains if c.seq != wt_seq and c.seq.count(wt_seq) == 1]
    fragment = [c for c in chains if c.seq != wt_seq and wt_seq.count(c.seq) == 1
                and len(c.seq) < len(wt_seq)]

    def build(chain: ChainResidues, start: int, wt_start: int, length: int,
              partial: bool) -> WTMapping:
        mapping = {wt_start + i: chain.keys[start + i] for i in range(length)}
        return WTMapping(True, "", model_id, chain.chain_id, mapping,
                         partial, round(length / len(wt_seq), 4))

    if len(exact) == 1:
        return build(exact[0], 0, 1, len(wt_seq), False)
    if len(exact) > 1:
        return WTMapping(False, f"{len(exact)} 条链都与 WT 完整匹配，映射不唯一，不混链")
    if len(contains) == 1:
        c = contains[0]
        # 结构比 WT 长：**用实际匹配起点**，不截前 L 个残基（plan §5.3）。
        return build(c, c.seq.index(wt_seq), 1, len(wt_seq), False)
    if len(contains) > 1:
        return WTMapping(False, f"{len(contains)} 条链含 WT 子串，定位不唯一")
    if len(fragment) == 1:
        c = fragment[0]
        return build(c, 0, wt_seq.index(c.seq) + 1, len(c.seq), True)
    if len(fragment) > 1:
        return WTMapping(False, f"{len(fragment)} 条链是 WT 的片段，定位不唯一")

    # 走到这里说明都没匹配上。**必须区分失败模式**：`count(...) == 1` 的判据会把
    # 「WT 在链里重复出现」和「压根找不到」都落到同一条路径上，但两者的处置完全
    # 不同——前者是 plan §5.3 点名的「重复片段定位不唯一」，操作者据此知道结构里
    # 有串联重复；后者意味着 WT 与结构根本不是同一条序列。笼统报错会掩盖前者。
    dup = [c for c in chains if c.seq.count(wt_seq) > 1]
    if dup:
        n = max(c.seq.count(wt_seq) for c in dup)
        return WTMapping(
            False, f"WT 在链 {[c.chain_id for c in dup]} 中重复出现 {n} 次，"
                   "定位不唯一；不猜 offset")
    dup_frag = [c for c in chains if len(c.seq) < len(wt_seq) and wt_seq.count(c.seq) > 1]
    if dup_frag:
        return WTMapping(
            False, f"链 {[c.chain_id for c in dup_frag]} 的序列在 WT 中重复出现，"
                   "定位不唯一；不猜 offset")
    return WTMapping(False, "没有链与 WT 完整匹配或构成唯一精确片段；不猜 offset")


def verify_plddt_bfactor(model, chain_id: str) -> tuple[bool, str]:
    """确认 B-factor 列确实承载 per-residue pLDDT（plan §5.3）。

    判据不是「数值落在 0-100」——那太弱，晶体 B-factor 也可能落在里面。
    真正的判别特征是 **pLDDT 是逐残基的**：同一残基内所有原子的 B-factor 必须相同，
    而晶体 B-factor 逐原子变化。两条都满足才认。
    """
    n_res = n_const = 0
    lo, hi = math.inf, -math.inf
    for res in model[chain_id]:
        if res.get_id()[0].strip():
            continue
        vals = {round(float(a.get_bfactor()), 3) for a in res}
        if not vals:
            continue
        n_res += 1
        n_const += (len(vals) == 1)
        lo, hi = min(lo, min(vals)), max(hi, max(vals))
    if n_res == 0:
        return False, "链内没有标准残基"
    if n_const != n_res:
        return False, (f"B-factor 在残基内不恒定（{n_const}/{n_res}）："
                       "更像晶体 B-factor 而非 pLDDT")
    if not (0.0 <= lo and hi <= 100.0):
        return False, f"B-factor 范围 {lo:.2f}..{hi:.2f} 超出 pLDDT 的 0-100"
    return True, (f"per-residue 恒定 {n_res}/{n_res}，范围 {lo:.2f}..{hi:.2f}")


def compute_features(wt_seq: str, structure_path: str | Path, positions: list[int],
                     *, dssp_exe: str | None = None) -> tuple[dict[int, StructureEvidence], dict]:
    """对给定 WT 位点计算结构证据，返回 `(evidence_by_position, qc)`。

    `positions` 是 WT 1-based 位点。任何一个位点算不出来都不会抛异常——
    按 plan §5.3「缺结构时保留原候选，C 写缺失原因；不删除题、不减少 N」，
    逐位点写明 status 与原因。**只有工具缺失才抛异常。**
    """
    from Bio.PDB import PDBParser
    from Bio.PDB.DSSP import DSSP

    exe = dssp_exe or require_dssp()
    path = Path(structure_path)
    qc: dict = {"structure": str(path.name), "structure_sha256": sha256_file(path),
                "feature_version": FEATURE_VERSION, "dssp_exe": exe}

    if not path.is_file():
        return ({p: StructureEvidence(p, "missing", "结构文件不存在") for p in positions},
                {**qc, "mapping_ok": False, "reason": "结构文件不存在"})

    structure = PDBParser(QUIET=True).get_structure("wt", str(path))
    model = next(iter(structure))
    chains = extract_chains(model)
    mp = map_wt(wt_seq, chains, model_id=model.get_id())
    qc.update({"n_chains": len(chains), "mapping_ok": mp.ok, "chain_id": mp.chain_id,
               "coverage": mp.coverage, "partial": mp.partial, "reason": mp.reason})
    if not mp.ok:
        return ({p: StructureEvidence(p, "mapping_failed", mp.reason) for p in positions}, qc)

    plddt_ok, plddt_reason = verify_plddt_bfactor(model, mp.chain_id)
    qc.update({"plddt_verified": plddt_ok, "plddt_evidence": plddt_reason})
    if not plddt_ok:
        # plan §5.3：来源或置信度不明时结构证据记为不可用。
        return ({p: StructureEvidence(p, "missing", f"无法确认 pLDDT：{plddt_reason}")
                 for p in positions}, qc)

    chain = model[mp.chain_id]
    plddt: dict[int, float] = {}
    ca: dict[int, tuple[float, float, float]] = {}
    aa: dict[int, str] = {}
    bad_coords: list[int] = []
    for wt_pos, key in (mp.wt_to_residue or {}).items():
        res = chain[(" ", key[0], key[1] or " ")]
        plddt[wt_pos] = float(next(iter(res)).get_bfactor())
        aa[wt_pos] = _THREE_TO_ONE.get(res.get_resname().upper(), "X")
        if "CA" in res:
            c = res["CA"].get_coord()
            if all(math.isfinite(float(x)) for x in c):
                ca[wt_pos] = (float(c[0]), float(c[1]), float(c[2]))
            else:
                bad_coords.append(wt_pos)
    qc["n_nonfinite_ca"] = len(bad_coords)

    # DSSP 只在选定的 model/chain 上按冻结规则执行（plan §5.3）。
    sse: dict[int, str] = {}
    rsa: dict[int, float] = {}
    try:
        d = DSSP(model, str(path), dssp=exe, acc_array="Sander")
        rev = {v: k for k, v in (mp.wt_to_residue or {}).items()}
        for (cid, rid), val in d.property_dict.items():
            if cid != mp.chain_id:
                continue
            wt_pos = rev.get((int(rid[1]), (rid[2] or " ").strip()))
            if wt_pos is None:
                continue
            sse[wt_pos] = val[2]
            if isinstance(val[3], float) and math.isfinite(val[3]):
                rsa[wt_pos] = float(val[3])
        qc["dssp_ok"] = True
    except Exception as exc:                     # noqa: BLE001 - 记录后降级，不中断全题
        qc["dssp_ok"] = False
        qc["dssp_error"] = f"{type(exc).__name__}: {exc}"

    out: dict[int, StructureEvidence] = {}
    for p in positions:
        if p not in (mp.wt_to_residue or {}):
            out[p] = StructureEvidence(
                p, "partial_context" if mp.partial else "mapping_failed",
                f"位点 {p} 不在结构覆盖范围内（coverage={mp.coverage}）")
            continue
        conf = plddt.get(p)
        if conf is None or conf < PLDDT_RELIABLE:
            out[p] = StructureEvidence(p, "low_confidence",
                                       f"pLDDT {conf} < {PLDDT_RELIABLE}", plddt=conf)
            continue
        neigh_all = []
        if p in ca:
            for q, cq in ca.items():
                if abs(q - p) <= NEIGHBOR_MIN_SEQ_SEPARATION:
                    continue
                if plddt.get(q, -1.0) < PLDDT_RELIABLE:   # 邻居也须可靠（plan §5.2）
                    continue
                dx = math.dist(ca[p], cq)
                if dx <= NEIGHBOR_MAX_DISTANCE_A:
                    neigh_all.append(Neighbor(q, aa.get(q, "X"), round(dx, 2)))
        neigh_all.sort(key=lambda n: (n.distance_a, n.position))
        shown = tuple(neigh_all[:NEIGHBOR_MAX_SHOWN])
        if mp.partial:
            out[p] = StructureEvidence(
                p, "partial_context", f"结构只覆盖 WT 的 {mp.coverage:.0%}",
                plddt=conf, neighbors=shown, n_matching_neighbors=len(neigh_all),
                truncated_neighbors=len(neigh_all) > len(shown))
        else:
            out[p] = StructureEvidence(
                p, "available", "", plddt=conf,
                secondary_structure=sse.get(p),
                relative_solvent_accessibility=rsa.get(p),
                neighbors=shown, n_matching_neighbors=len(neigh_all),
                truncated_neighbors=len(neigh_all) > len(shown))
    qc["n_positions"] = len(positions)
    qc["n_available"] = sum(1 for e in out.values() if e.status == "available")
    return out, qc
