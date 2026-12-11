#!/usr/bin/env python
"""Rebuild the SE prompts of the control assays with the SHALLOW alignment.

The VenusREM control answered its question: swapping ProteinGym's alignment for
the one this work rebuilds costs VenusREM 0.26 Spearman, and lands it exactly
where the post-cutoff panel sits. That says what a heavily alignment-dependent
predictor loses. It says nothing about what an LLM reading the same evidence
loses, and that is the comparison the paper actually needs: if the LLM degrades
far less, "evidence-augmented ranking is more robust to evidence quality" stops
being a hopeful reading of a cross-benchmark gap and becomes a measurement.

So this rebuilds the evolution evidence from the shallow alignments and splices
it into the existing SE prompts, leaving everything else byte-identical --
header, wild-type, candidates, the structure block, the final instruction. The
structure block in particular is untouched, so the only thing that moves between
the two prompt sets is the evolutionary numbers.

Two choices keep the splice honest:

  * The candidate and position layout is taken from the ORIGINAL block, not
    regenerated. A position that the deep alignment could describe and the
    shallow one cannot still appears, now carrying the explicit "unavailable"
    line -- which is itself part of what shallower evidence does to the prompt.
  * Everything outside the evolution block is asserted equal to the original.
    A rebuild that also perturbed the structure block would confound the two.

Weighting, N_eff, frequencies and entropy come from ProteinGym's own
MSA_processing, the same code that produced the 217's numbers; theta follows the
217 rule (0.01 for viral proteins, 0.2 otherwise).

Reads only apart from the prompt directory it writes.
"""
from __future__ import annotations

import argparse, json, pathlib, re, sys

ROOT = pathlib.Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts/new_stage2"))
sys.path.insert(0, str(ROOT / "data/proteingym/msa/official_code"))

SRC = ROOT / "data/processed/new_stage2/ns2_v1/prompts"
EVO_HDR = "**Per-candidate evolutionary context**"
FINAL = "\n\nRank all "
CAND = re.compile(r"^Candidate (M\d{2})\s*$", re.M)
POS = re.compile(r"^  Position (\d+):\s*$", re.M)
VIRAL_THETA, DEFAULT_THETA = 0.01, 0.2


class _Diff:
    """Minimal stand-in: the renderer only reads the id and the positions."""
    def __init__(self, cid, positions):
        self.candidate_id = cid
        self.mutations = [type("M", (), {"position": p})() for p in positions]


def layout(evo_section: str):
    """candidate -> [positions], exactly as the deep-alignment prompt laid it out."""
    hits = list(CAND.finditer(evo_section))
    out = []
    for i, m in enumerate(hits):
        end = hits[i + 1].start() if i + 1 < len(hits) else len(evo_section)
        out.append((m.group(1), [int(x) for x in POS.findall(evo_section[m.start():end])]))
    return out


def main() -> int:
    from p5_msa_evidence import site_blocks
    from msa_utils import MSA_processing
    from protdecision.evidence.cards_ns2 import render_evolution_block

    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--a2m", default="data/processed/new_stage2/ns2_v1/msactl_msa/a2m")
    ap.add_argument("--weights", default="data/processed/new_stage2/ns2_v1/msactl_msa/weights")
    ap.add_argument("--evidence", default="data/processed/new_stage2/ns2_v1/msactl_msa/evidence")
    ap.add_argument("--out", default="data/processed/new_stage2/ns2_v1/msactl_prompts")
    ap.add_argument("--manifest",
                    default="metadata/new_stage2/ns2_v1/msactl_venusrem_manifest.json")
    ap.add_argument("--selection",
                    default="metadata/new_stage2/ns2_v1/msa_control_selection.json")
    ap.add_argument("--episodes-out",
                    default="metadata/new_stage2/ns2_v1/msactl_episodes.txt")
    ap.add_argument("--num-cpus", type=int, default=8)
    args = ap.parse_args()

    sel = {p["uniprot"]: p for p in
           json.loads((ROOT / args.selection).read_text())["selected"]}
    kept = json.loads((ROOT / args.manifest).read_text())["kept"]
    a2m, ev_dir = ROOT / args.a2m, ROOT / args.evidence
    ev_dir.mkdir(parents=True, exist_ok=True)
    (ROOT / args.weights).mkdir(parents=True, exist_ok=True)

    print("=== 1. 从浅比对重算进化证据 ===")
    sites_of: dict[str, dict] = {}
    for acc in sorted({k["uniprot"] for k in kept}):
        f = a2m / f"{acc}.a2m"
        theta = VIRAL_THETA if sel[acc]["taxon"].lower().startswith("vir") else DEFAULT_THETA
        cached = ev_dir / f"{acc}.json"
        if cached.exists():
            sites_of[acc] = {int(k): v for k, v in
                             json.loads(cached.read_text())["sites"].items()}
            print(f"  [cache] {acc}")
            continue
        wt = f.read_text().split("\n")[1]
        proc = MSA_processing(
            MSA_location=str(f), theta=theta, use_weights=True,
            weights_location=str(ROOT / args.weights / f"{acc}_theta{theta}.npy"),
            preprocess_MSA=True, threshold_sequence_frac_gaps=0.5,
            threshold_focus_cols_frac_gaps=1.0,
            remove_sequences_with_indeterminate_AA_in_focus_cols=True,
            weights_calc_method="eve", num_cpus=args.num_cpus,
            skip_one_hot_encodings=True)
        sites = site_blocks(proc, wt)
        cached.write_text(json.dumps(
            {"uniprot": acc, "theta": theta, "n_sequences": proc.num_sequences,
             "neff": round(float(proc.Neff), 4), "length": len(wt),
             "sites": {str(k): v for k, v in sites.items()}}, ensure_ascii=False))
        sites_of[acc] = sites
        ok = sum(1 for v in sites.values() if v["status"] == "ok")
        print(f"  ok  {acc:14s} theta={theta}  seqs={proc.num_sequences:7d}  "
              f"Neff={proc.Neff:10.2f}  sites {ok}/{len(sites)}", flush=True)

    print("\n=== 2. 换进 SE 提示词（只动进化块）===")
    out = ROOT / args.out
    n_ok = n_lost = 0
    episodes = []
    for k in kept:
        for draw in (1, 2, 3):
            cell = f"{k['assay']}_n50_b{draw}"
            src = SRC / cell / "SE.txt"
            if not src.exists():
                print(f"  [缺] {cell}")
                continue
            text = src.read_text(encoding="utf-8")
            i = text.index(EVO_HDR)
            j = text.index(FINAL, i)
            head, old_evo, tail = text[:i], text[i:j], text[j:]
            lay = layout(old_evo)
            sites = sites_of[k["uniprot"]]
            evo = {cid: {p: sites.get(p, {"status": "outside_msa_range"})
                         for p in poss} for cid, poss in lay}
            new_evo = render_evolution_block([_Diff(c, p) for c, p in lay], evo)
            new_text = head + new_evo + tail
            # everything outside the evolution block must be untouched
            assert new_text[:i] == head and new_text[len(head) + len(new_evo):] == tail
            d = out / cell
            d.mkdir(parents=True, exist_ok=True)
            (d / "SE.txt").write_text(new_text, encoding="utf-8")
            episodes.append(cell)
            n_ok += 1
            n_lost += (new_evo.count("Evolutionary evidence unavailable")
                       - old_evo.count("Evolutionary evidence unavailable"))
    (ROOT / args.episodes_out).write_text("\n".join(episodes) + "\n")
    print(f"  写出 {n_ok} 个 SE 提示词 -> {args.out}")
    print(f"  浅比对下新增的「无进化证据」位点行：{n_lost}")
    print(f"  episode 清单 -> {args.episodes_out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
