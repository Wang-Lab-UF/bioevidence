#!/usr/bin/env python
"""Run an additional-analysis arm on Claude Opus 5 through the Message Batches API.

Why the Batch API and not the CLI the earlier arms used: these arms are compared
only against each other, so the channel just has to be the *same* for all of
them, and batch costs half. It is also the only way to get real `usage` numbers
-- the CLI records reported `reasoning: 0`, so thinking tokens were never
counted and the cost of these arms could only be guessed.

Channel discipline: every arm here runs at one model, one effort and one channel,
and is differenced only against another arm from this same script. Mixing in a
CLI arm would fold in the ~0.04 channel effect measured in exp_0_channel, which
on `L - R` points the wrong way -- it would look exactly like localisation help.

    submit   build and send one batch per arm (spends money, needs --confirm)
    status   poll request_counts; this is how far along a batch is
    fetch    pull finished results into per-episode records
    run      call the API directly through a worker pool, at full price

`run` exists because the batch path cannot measure inference latency: a batch
reports only its own submit-to-ended wall clock, which is queue scheduling, not
the time a request takes. The cost report owes a per-request latency, so the
calibration and any latency probe go through `run`, and the bulk arms go through
`submit` to keep the 50% discount.

Outcomes are recorded, never repaired: a refusal is a result, an overflow is a
result, and neither is retried for a better answer. Quota and transport errors
are not outcomes and leave no record, so a re-submit can pick them up.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
import time
from pathlib import Path
from typing import Dict, List, Tuple

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "data/pg_llm/repo"))

from protdecision.utils.io import write_json  # noqa: E402
from src.prompt import PROMPT_VERSION, SYSTEM_PROMPT  # noqa: E402

MODEL = "claude-opus-5"
EFFORT = "medium"
# Every model this runner may be pointed at, with the short slug that goes into
# the run label and the results root. Two models must never share a directory:
# their records are indistinguishable once on disk.
MODEL_SLUG = {"claude-opus-5": "opus5", "claude-opus-4-8": "opus48"}
# Opus 5 at max effort spent 17,826 output tokens on a 50-candidate SE episode.
# Medium should sit well below that, but a response cut off at the cap is a parse
# failure under the protocol, so the cap is set where truncation is implausible
# rather than where it is merely unlikely.
MAX_TOKENS = 32000
CHANNEL = "anthropic-batch-api"
CHANNEL_DIRECT = "anthropic-messages-api"
# List price, USD per million tokens; batch is half of each. PRICE_IN/PRICE_OUT
# track the selected model and are rebound by apply_run_identity().
PRICES = {"claude-opus-5": (5.0, 25.0),
          # Opus 4.8 is billed at the Opus tier; confirm against the invoice
          # before quoting a 4.8 cost as measured rather than estimated.
          "claude-opus-4-8": (5.0, 25.0)}
PRICE_IN, PRICE_OUT = PRICES[MODEL]
# Thinking must be requested EXPLICITLY. Opus 5 runs adaptive thinking when the
# `thinking` field is omitted, but Opus 4.8/4.7 run with thinking OFF -- the same
# request code silently produces two different experiments. The API accepts
# effort=max either way and raises nothing, so the only evidence is
# usage.output_tokens_details.thinking_tokens coming back 0. Measured on the
# post-cutoff panel: Opus 5 median 20,736 thinking tokens, Opus 4.8 exactly 0.
THINKING = {"type": "adaptive"}

# arm -> (frozen episode list, prompt directory, prompt file, condition label)
ARMS: Dict[str, Tuple[str, str, str, str]] = {
    "L":     ("loc_pilot_50pct",  "prompts_L",           "L.txt",  "L"),
    "SE":    ("loc_pilot_50pct",  "prompts",             "SE.txt", "SE"),
    "R":     ("loc_pilot_50pct",  "prompts",             "R.txt",  "R"),
    "table": ("repr_pilot_20pct", "prompts_repr_table",  "SE.txt", "SE_table"),
    "card":  ("repr_pilot_20pct", "prompts_repr_card",   "SE.txt", "SE_card"),
    # The post-cutoff panel, rendered as merged per-candidate cards. Its episode
    # list is a plain filename rather than a "<name>_episodes.txt" stem because
    # that list was frozen for P5 long before this runner existed.
    "card_p5": ("p5_episodes_se_both.txt", "p5_repr/prompts_repr_card",
                "SE.txt", "SE_card"),
    # The matched baseline for card_p5. The published post-cutoff SE arm was run
    # through the subscription CLI, and the measured CLI/API channel gap (~0.04)
    # is several times the representation effect being looked for, so the
    # card-vs-SE contrast is only interpretable against an SE arm on this channel.
    "SE_p5":   ("p5_episodes_se_both.txt", "p5_prompts", "SE.txt", "SE"),
    # ns2_v2: the 69-assay RAS/MAPK + GPR161 + DHFR extension, first public
    # after Opus 5's cutoff. One draw (seed 1) by default -- the panels hold
    # three, and extra draws add episodes without adding protein clusters.
    "R_v2":    ("ns2_v2_seed1_episodes.txt", "ns2_v2/prompts", "R.txt",  "R"),
    "SE_v2":   ("ns2_v2_seed1_episodes.txt", "ns2_v2/prompts", "SE.txt", "SE"),
    # Draws 2 and 3, submitted after draw 1 was already in flight. Kept as
    # separate arms rather than resubmitting all three together: the first
    # batch was already billing, and the scorer merges arms by episode anyway.
    "R_v2b":   ("ns2_v2_seed23_episodes.txt", "ns2_v2/prompts", "R.txt",  "R"),
    "SE_v2b":  ("ns2_v2_seed23_episodes.txt", "ns2_v2/prompts", "SE.txt", "SE"),
    # Pilot: the R episodes that hit the 32,000-token cap, rerun with a larger
    # one to find out whether truncation depressed R or merely lost episodes.
    # Separate arm and separate results root -- it is a sensitivity analysis,
    # not a replacement for the main R arm, whose cap matches SE's.
    "R_trunc": ("ns2_v2_Rtrunc_pilot_episodes.txt", "ns2_v2/prompts", "R.txt", "R"),
    # The no-evidence arm on the post-cutoff panel. Without it the SE arms there
    # can only be differenced against *other models'* R, which is the comparison
    # that confounds model with evidence; run at the same model, effort and channel as the
    # SE arm it is meant to pair with.
    "R_p5":    ("p5_episodes_se_both.txt", "p5_prompts", "R.txt",  "R"),
    # The 327 main-benchmark episodes the medium-effort SE arm never covered.
    # That arm was run on the 50% pilot shard (324 cells), which left
    # the only fully effort-matched Opus 5 fusion row resting on 273 episodes
    # against 514-592 for every other model. Completing it to 651 makes the
    # medium/medium row comparable with the rest of the panel. Same model,
    # effort, channel, prompts and cap as the existing half, so the two merge
    # by episode exactly as the v2/v2b arms do.
    "SE_main_rest": ("opus5_med_SE_rest_episodes.txt", "prompts", "SE.txt", "SE"),
}

META = ROOT / "metadata/new_stage2/ns2_v1"
BATCH_DIR = META / "batches"
RESULTS = ROOT / "results/new_stage2/ns2_v1/api_opus5_medium"


def sha(t: str) -> str:
    return hashlib.sha256(t.encode("utf-8")).hexdigest()


def custom_id_for(episode: str) -> str:
    """A <=64-char batch custom_id for an episode name.

    The Batches API caps custom_id at 64 characters and several ns2_v2 episode
    names are longer. Truncating alone could collide, so the tail is a hash of
    the full name; the manifest keeps the mapping and `fetch` reverses it. Names
    that already fit are passed through unchanged, so every arm submitted before
    this existed still fetches by its own episode name.
    """
    if len(episode) <= 64:
        return episode
    return episode[:55] + "_" + sha(episode)[:8]


def run_label(arm: str, suffix: str = "") -> str:
    cap = "" if MAX_TOKENS == 32000 else f"_mt{MAX_TOKENS//1000}k"
    return f"api_{MODEL_SLUG[MODEL]}_{EFFORT}_{arm}_v1{cap}{suffix}"


def apply_run_identity(args) -> None:
    """Point the label, the results root and the prices at this run's model+effort.

    Without this a max-effort run would write into the medium arm's directory and
    silently share its manifest slot, which is the one mistake that cannot be
    undone by re-running: two efforts' records would be interleaved on disk with
    nothing in the path to tell them apart. The same holds for two models, so the
    model slug is in the path as well.
    """
    global EFFORT, MODEL, RESULTS, PRICE_IN, PRICE_OUT
    global MAX_TOKENS
    MODEL = getattr(args, "model", None) or MODEL
    EFFORT = getattr(args, "effort", None) or EFFORT
    MAX_TOKENS = getattr(args, "max_tokens", None) or MAX_TOKENS
    PRICE_IN, PRICE_OUT = PRICES[MODEL]
    RESULTS = ROOT / f"results/new_stage2/ns2_v1/api_{MODEL_SLUG[MODEL]}_{EFFORT}"


def label_for(args) -> str:
    """A limited run gets its own label so it cannot occupy the full run's slot.

    Without this, a 10-episode calibration writes the manifest the full arm would
    later need, and the full submit is either refused or --force'd over the
    calibration's record of what it cost.
    """
    suffix = getattr(args, "suffix", "") or ""
    limit = getattr(args, "limit", 0) or 0
    spread = getattr(args, "spread", 0) or 0
    if not suffix and spread:
        suffix = f"_spread{spread}"
    elif not suffix and limit:
        suffix = f"_calib{limit}"
    return run_label(args.arm, suffix)


def spread_by_size(items: List[Tuple[str, Path, str]], n: int) -> List[Tuple[str, Path, str]]:
    """N episodes evenly spaced across the prompt-size distribution.

    Latency scales with prompt length, so the first N episodes in an
    alphabetical list measure the latency of whatever proteins happen to sort
    first -- here, a 4 kB one. Spacing the sample over the size order keeps the
    short and the long ends both represented.
    """
    ordered = sorted(items, key=lambda it: len(it[2]))
    if n <= 0 or n >= len(ordered):
        return ordered
    step = (len(ordered) - 1) / (n - 1) if n > 1 else 0
    return [ordered[round(i * step)] for i in range(n)]


def load_arm(arm: str, limit: int = 0) -> List[Tuple[str, Path, str]]:
    listname, subdir, filename, _ = ARMS[arm]
    stem = listname if listname.endswith(".txt") else f"{listname}_episodes.txt"
    episodes = (META / stem).read_text().split()
    if limit:
        episodes = episodes[:limit]
    out = []
    for e in episodes:
        # A subdir naming its dataset version (e.g. "ns2_v2/prompts") resolves
        # against the stage root; anything else keeps the original ns2_v1 base,
        # so the existing arms are untouched.
        base = (ROOT / "data/processed/new_stage2" if subdir.startswith("ns2_v")
                else ROOT / "data/processed/new_stage2/ns2_v1")
        p = base / subdir / e / filename
        if not p.exists():
            raise SystemExit(f"missing prompt: {p.relative_to(ROOT)}")
        out.append((e, p, p.read_text(encoding="utf-8")))
    return out


def client():
    try:
        import anthropic
    except ImportError:
        raise SystemExit(
            "ERROR: the anthropic SDK is not importable. Run this with the "
            "protdecision interpreter:\n"
            "  <env>/bin/python")
    return anthropic.Anthropic()


def api_call(fn, *a, **kw):
    """Turn an auth or quota failure into one readable line, not a traceback.

    A 401 here usually means a Claude subscription was mistaken for API access:
    the CLI arms of this project ran on a subscription, which carries no
    Messages API entitlement. Nothing is sent and nothing is recorded, so the
    command is safe to repeat once the credential is fixed.
    """
    import anthropic
    try:
        return fn(*a, **kw)
    except anthropic.AuthenticationError:
        raise SystemExit(
            "ERROR: the API rejected the credential (401 invalid x-api-key).\n"
            "  Nothing was sent and nothing was charged.\n"
            "  - ANTHROPIC_API_KEY must be a Messages API key from "
            "console.anthropic.com (sk-ant-api...), not an Admin key and not a\n"
            "    Claude subscription, which has no Messages API entitlement.\n"
            "  - An OAuth token goes in ANTHROPIC_AUTH_TOKEN instead.")
    except anthropic.PermissionDeniedError as e:
        raise SystemExit(f"ERROR: the credential lacks permission for this call: {e}")
    except anthropic.RateLimitError as e:
        raise SystemExit(f"ERROR: rate limited before anything was queued: {e}")


def cmd_submit(args) -> int:
    from anthropic.types.message_create_params import MessageCreateParamsNonStreaming
    from anthropic.types.messages.batch_create_params import Request

    label = label_for(args)
    manifest = BATCH_DIR / f"{label}.json"
    if manifest.exists() and not args.force:
        raise SystemExit(f"{manifest.relative_to(ROOT)} exists; this arm was already "
                         "submitted. Use `status`/`fetch`, or --force to resubmit.")

    items = load_arm(args.arm, args.limit)
    requests, index = [], {}
    for episode, path, text in items:
        index[episode] = {"prompt_path": str(path.relative_to(ROOT)),
                          "user_sha256": sha(text)}
        requests.append(Request(
            custom_id=custom_id_for(episode),
            params=MessageCreateParamsNonStreaming(
                model=MODEL,
                max_tokens=MAX_TOKENS,
                system=SYSTEM_PROMPT,
                # Sent explicitly: omitting it means "no thinking" on Opus
                # 4.8/4.7 but "adaptive" on Opus 5. budget_tokens is rejected on
                # both; depth is set through effort alone.
                thinking=THINKING,
                output_config={"effort": EFFORT},
                messages=[{"role": "user", "content": text}],
            )))

    print(f"arm {args.arm}  label {label}")
    print(f"  episodes      : {len(requests)}")
    print(f"  prompt chars  : {sum(len(t) for _, _, t in items):,}")
    print(f"  model/effort  : {MODEL} / {EFFORT}   max_tokens {MAX_TOKENS}")
    if not args.confirm:
        print("\nDry run. Nothing was sent. Re-run with --confirm to spend money.")
        return 0

    batch = api_call(client().messages.batches.create, requests=requests)
    BATCH_DIR.mkdir(parents=True, exist_ok=True)
    write_json(manifest, {
        "run_label": label, "arm": args.arm, "batch_id": batch.id,
        "processing_status": batch.processing_status,
        "model": MODEL, "effort": EFFORT, "max_tokens": MAX_TOKENS,
        "channel": CHANNEL, "prompt_version": PROMPT_VERSION,
        "system_sha256": sha(SYSTEM_PROMPT),
        "episode_list": ARMS[args.arm][0], "n_requests": len(requests),
        "submitted_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "episodes": index,
        # custom_id -> episode, for the names the API's 64-char cap forced us to
        # shorten. Without it `fetch` writes records under the truncated name.
        "custom_ids": {custom_id_for(e): e for e in index},
    })
    print(f"\nsubmitted: {batch.id}  ({batch.processing_status})")
    print(f"manifest : {manifest.relative_to(ROOT)}")
    return 0


def cmd_status(args) -> int:
    manifests = sorted(BATCH_DIR.glob("*.json")) if BATCH_DIR.exists() else []
    if args.arm:
        manifests = [m for m in manifests
                     if json.loads(m.read_text()).get("arm") == args.arm]
    if not manifests:
        print("no batch has been submitted yet")
        return 0
    cl = client()
    print(f"{'label':<34}{'status':<13}{'done':>6}{'proc':>7}{'err':>6}{'cancel':>8}{'exp':>6}")
    for manifest in manifests:
        info = json.loads(manifest.read_text())
        b = api_call(cl.messages.batches.retrieve, info["batch_id"])
        c = b.request_counts
        print(f"{info['run_label']:<34}{b.processing_status:<13}{c.succeeded:>6}"
              f"{c.processing:>7}{c.errored:>6}{c.canceled:>8}{c.expired:>6}")
        info["processing_status"] = b.processing_status
        info["request_counts"] = {"succeeded": c.succeeded, "processing": c.processing,
                                  "errored": c.errored, "canceled": c.canceled,
                                  "expired": c.expired}
        write_json(manifest, info)
    return 0


def classify(result) -> Tuple[str, object, object]:
    """Map a batch result to (outcome, message, failure detail), never to a retry."""
    kind = result.result.type
    if kind != "succeeded":
        err = getattr(result.result, "error", None)
        return ("error" if kind == "errored" else kind), None, \
               (getattr(err, "type", None) or kind)
    msg = result.result.message
    if msg.stop_reason == "refusal":
        cat = getattr(getattr(msg, "stop_details", None), "category", None)
        return "safety_block", msg, f"refusal:{cat}"
    if msg.stop_reason == "max_tokens":
        return "overflow", msg, "max_tokens"
    return "completed", msg, None


def cmd_fetch(args) -> int:
    label = label_for(args)
    manifest = BATCH_DIR / f"{label}.json"
    if not manifest.exists():
        raise SystemExit(f"{manifest.relative_to(ROOT)} not found; submit first")
    info = json.loads(manifest.read_text())
    cl = client()
    b = api_call(cl.messages.batches.retrieve, info["batch_id"])
    if b.processing_status != "ended" and not args.partial:
        raise SystemExit(f"batch is {b.processing_status}, not ended. Wait, or pass "
                         "--partial to write whatever has finished.")

    condition = ARMS[args.arm][3]
    out_root = RESULTS / label / MODEL
    counts: Dict[str, int] = {}
    usage_tot = {"input_tokens": 0, "output_tokens": 0}
    for result in cl.messages.batches.results(info["batch_id"]):
        episode = info.get("custom_ids", {}).get(result.custom_id, result.custom_id)
        dst = out_root / episode / f"{condition}.json"
        if dst.exists() and not args.force:
            counts["skipped"] = counts.get("skipped", 0) + 1
            continue
        outcome, msg, failure = classify(result)
        counts[outcome] = counts.get(outcome, 0) + 1
        rec = {
            "episode": episode, "condition": condition, "run_label": label,
            "channel": CHANNEL,
            "channel_note": "Anthropic Message Batches API; the three/five arms of "
                            "this pilot share it and are differenced only against "
                            "each other",
            "model_requested": MODEL, "reasoning_effort_requested": EFFORT,
            "thinking_requested": THINKING,
            "max_tokens": MAX_TOKENS, "prompt_version": PROMPT_VERSION,
            "system_prompt": SYSTEM_PROMPT, "system_sha256": sha(SYSTEM_PROMPT),
            "prompt_sha256_source": info["episodes"][episode]["prompt_path"],
            "user_sha256": info["episodes"][episode]["user_sha256"],
            "outcome": outcome, "completed": outcome == "completed",
            "failure_kind": failure, "batch_id": info["batch_id"],
        }
        if msg is not None:
            rec["result_text"] = "".join(
                blk.text for blk in msg.content if blk.type == "text")
            rec["stop_reason"] = msg.stop_reason
            rec["usage"] = msg.usage.model_dump() if hasattr(msg.usage, "model_dump") \
                else dict(msg.usage)
            for k in usage_tot:
                usage_tot[k] += rec["usage"].get(k, 0) or 0
        dst.parent.mkdir(parents=True, exist_ok=True)
        write_json(dst, rec)

    summary = {"run_label": label, "arm": args.arm, "batch_id": info["batch_id"],
               "model": MODEL, "effort": EFFORT, "channel": CHANNEL,
               "outcomes": counts, "usage_total": usage_tot,
               "fetched_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
               "note": "refusals and overflows are preserved as real results and "
                       "never retried for a better answer"}
    write_json(out_root.parent / "_run_summary.json", summary)
    print(f"{label}: {counts}")
    print(f"usage: {usage_tot}")
    n = counts.get("completed", 0)
    if n:
        print(f"output tokens / completed cell: {usage_tot['output_tokens'] / n:,.0f}")
    print(f"records: {out_root.relative_to(ROOT)}")
    return 0


def _lat_stats(lat: List[float]) -> Dict:
    """A refused request returns in ~2 s and a completed one in ~30 s, so the two
    must never be averaged into one 'latency'."""
    if not lat:
        return {"n": 0}
    return {"n": len(lat), "min": round(lat[0], 1),
            "median": round(lat[len(lat) // 2], 1),
            "p90": round(lat[min(len(lat) - 1, int(0.9 * len(lat)))], 1),
            "max": round(lat[-1], 1),
            "mean": round(sum(lat) / len(lat), 1)}


def _record(episode: str, arm: str, label: str, prompt_path: str, user_sha: str,
            outcome: str, failure, msg, latency_s: float) -> Dict:
    rec = {
        "episode": episode, "condition": ARMS[arm][3], "run_label": label,
        "channel": CHANNEL_DIRECT,
        "channel_note": "Anthropic Messages API, direct call through a worker pool; "
                        "latency_s is this request's own wall clock",
        "model_requested": MODEL, "reasoning_effort_requested": EFFORT,
            "thinking_requested": THINKING,
        "max_tokens": MAX_TOKENS, "prompt_version": PROMPT_VERSION,
        "system_prompt": SYSTEM_PROMPT, "system_sha256": sha(SYSTEM_PROMPT),
        "prompt_sha256_source": prompt_path, "user_sha256": user_sha,
        "outcome": outcome, "completed": outcome == "completed",
        "failure_kind": failure, "latency_s": round(latency_s, 2),
    }
    if msg is not None:
        rec["result_text"] = "".join(b.text for b in msg.content if b.type == "text")
        rec["stop_reason"] = msg.stop_reason
        rec["usage"] = msg.usage.model_dump() if hasattr(msg.usage, "model_dump") \
            else dict(msg.usage)
    return rec


def cmd_run(args) -> int:
    """Direct calls, `--workers` at a time, each timed on its own."""
    import concurrent.futures as cf

    import anthropic

    label = label_for(args) + "_direct"
    items = load_arm(args.arm, 0 if args.spread else args.limit)
    if args.spread:
        items = spread_by_size(items, args.spread)
    out_root = RESULTS / label / MODEL
    todo = [(e, p, t) for e, p, t in items
            if args.force or not (out_root / e / f"{ARMS[args.arm][3]}.json").exists()]

    print(f"arm {args.arm}  label {label}")
    print(f"  episodes      : {len(items)} ({len(todo)} to call, "
          f"{len(items) - len(todo)} already on disk)")
    print(f"  prompt chars  : {sum(len(t) for _, _, t in todo):,}")
    print(f"  model/effort  : {MODEL} / {EFFORT}   max_tokens {MAX_TOKENS}")
    print(f"  workers       : {args.workers}")
    if not args.confirm:
        print("\nDry run. Nothing was sent. Re-run with --confirm to spend money.")
        return 0
    if not todo:
        print("nothing to do")
        return 0

    cl = client()
    counts: Dict[str, int] = {}
    usage_tot = {"input_tokens": 0, "output_tokens": 0}
    latencies: List[float] = []
    lat_done: List[float] = []
    t_wall = time.perf_counter()

    def one(item):
        episode, path, text = item
        t0 = time.perf_counter()
        try:
            # The SDK refuses a non-streaming call at this `max_tokens`, since the
            # request could outlast the 10-minute HTTP timeout. Streaming also
            # makes the measurement the right one: latency here is time to the
            # complete message, which is what a caller actually waits for.
            with cl.messages.stream(
                    model=MODEL, max_tokens=MAX_TOKENS, system=SYSTEM_PROMPT,
                    thinking=THINKING,
                    output_config={"effort": EFFORT},
                    messages=[{"role": "user", "content": text}]) as stream:
                msg = stream.get_final_message()
        except anthropic.APIStatusError as e:
            # Quota, rate limit and transport failures are not outcomes: no record
            # is written, so a re-run picks the episode up again.
            return episode, None, f"{type(e).__name__}:{e.status_code}", 0.0
        dt = time.perf_counter() - t0
        if msg.stop_reason == "refusal":
            cat = getattr(getattr(msg, "stop_details", None), "category", None)
            return episode, msg, f"safety_block:refusal:{cat}", dt
        if msg.stop_reason == "max_tokens":
            return episode, msg, "overflow:max_tokens", dt
        return episode, msg, None, dt

    by_id = {e: (p, t) for e, p, t in todo}
    with cf.ThreadPoolExecutor(max_workers=args.workers) as pool:
        for k, (episode, msg, flag, dt) in enumerate(
                pool.map(one, todo), 1):
            if msg is None:
                counts["transport_error"] = counts.get("transport_error", 0) + 1
                print(f"  [{k}/{len(todo)}] {episode}: not recorded ({flag})", flush=True)
                continue
            outcome = "completed" if flag is None else flag.split(":")[0]
            failure = flag
            counts[outcome] = counts.get(outcome, 0) + 1
            path, text = by_id[episode]
            rec = _record(episode, args.arm, label, str(path.relative_to(ROOT)),
                          sha(text), outcome, failure, msg, dt)
            for key in usage_tot:
                usage_tot[key] += rec["usage"].get(key, 0) or 0
            latencies.append(dt)
            if outcome == "completed":
                lat_done.append(dt)
            dst = out_root / episode / f"{ARMS[args.arm][3]}.json"
            dst.parent.mkdir(parents=True, exist_ok=True)
            write_json(dst, rec)
            print(f"  [{k}/{len(todo)}] {episode}  {outcome}  "
                  f"{dt:.1f}s  out {rec['usage'].get('output_tokens', 0):,}", flush=True)

    wall = time.perf_counter() - t_wall
    lat = sorted(latencies)
    summary = {
        "run_label": label, "arm": args.arm, "model": MODEL, "effort": EFFORT,
        "channel": CHANNEL_DIRECT, "workers": args.workers,
        "n_called": len(todo), "outcomes": counts, "usage_total": usage_tot,
        "wall_time_s": round(wall, 1),
        "latency_completed_s": _lat_stats(sorted(lat_done)),
        "latency_s": {"n": len(lat), "min": round(lat[0], 1) if lat else None,
                      "median": round(lat[len(lat) // 2], 1) if lat else None,
                      "max": round(lat[-1], 1) if lat else None,
                      "mean": round(sum(lat) / len(lat), 1) if lat else None},
        "ran_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "note": "refusals and overflows are preserved as real results and never "
                "retried; quota/transport failures leave no record and are re-runnable",
    }
    write_json(out_root.parent / "_run_summary.json", summary)
    n = counts.get("completed", 0)
    print(f"\n{label}: {counts}")
    ld = summary["latency_completed_s"]
    print(f"wall {wall:.0f}s")
    print(f"latency, completed only (n={ld.get('n', 0)}): median "
          f"{ld.get('median')}s  p90 {ld.get('p90')}s  max {ld.get('max')}s")
    print(f"latency, all outcomes   (n={summary['latency_s']['n']}): median "
          f"{summary['latency_s']['median']}s  -- refusals return in ~2 s and drag "
          "this down")
    if n:
        print(f"output tokens / completed cell: {usage_tot['output_tokens'] / n:,.0f}")
        cost = (usage_tot["input_tokens"] / 1e6 * PRICE_IN
                + usage_tot["output_tokens"] / 1e6 * PRICE_OUT)
        print(f"cost of this run: ${cost:.2f}   (batch would be ${cost / 2:.2f})")
    print(f"records: {out_root.relative_to(ROOT)}")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)

    s = sub.add_parser("submit", help="build and send one batch for an arm")
    s.add_argument("--arm", required=True, choices=sorted(ARMS))
    s.add_argument("--limit", type=int, default=0,
                   help="send only the first N episodes (calibration run)")
    s.add_argument("--confirm", action="store_true",
                   help="actually send; without it this is a dry run")
    s.add_argument("--force", action="store_true", help="resubmit an arm")
    s.add_argument("--suffix", default="",
                   help="label suffix; a --limit run defaults to _calib<N>")
    s.set_defaults(func=cmd_submit)

    s = sub.add_parser("run", help="direct API calls through a worker pool")
    s.add_argument("--arm", required=True, choices=sorted(ARMS))
    s.add_argument("--limit", type=int, default=0,
                   help="call only the first N episodes (calibration run)")
    s.add_argument("--spread", type=int, default=0,
                   help="instead of the first N, take N episodes evenly spaced "
                        "across the prompt-size distribution (latency scales with "
                        "prompt length, so the alphabetical head is unrepresentative)")
    s.add_argument("--workers", type=int, default=16,
                   help="concurrent requests; the account's 5,000 req/min and "
                        "5M input tok/min leave this bounded by per-request "
                        "latency, not by the rate limit")
    s.add_argument("--confirm", action="store_true",
                   help="actually call; without it this is a dry run")
    s.add_argument("--force", action="store_true", help="recall episodes already on disk")
    s.set_defaults(func=cmd_run)

    s = sub.add_parser("status", help="how far along each submitted batch is")
    s.add_argument("--arm", choices=sorted(ARMS))
    s.set_defaults(func=cmd_status)

    s = sub.add_parser("fetch", help="write finished results to per-episode records")
    s.add_argument("--arm", required=True, choices=sorted(ARMS))
    s.add_argument("--limit", type=int, default=0,
                   help="same value the submit used, so the label matches")
    s.add_argument("--partial", action="store_true", help="fetch before the batch ends")
    s.add_argument("--force", action="store_true", help="overwrite existing records")
    s.add_argument("--suffix", default="",
                   help="label suffix; a --limit run defaults to _calib<N>")
    s.set_defaults(func=cmd_fetch)

    for p in (sub.choices.values()):
        p.add_argument("--effort", choices=["low", "medium", "high", "max"],
                       default=EFFORT,
                       help="reasoning effort; also selects the run label and the "
                            "results root, so efforts never share a directory")
        p.add_argument("--max-tokens", type=int, default=MAX_TOKENS, dest="max_tokens",
                       help="output cap; the label records it so two caps never "
                            "share a directory")
        p.add_argument("--model", choices=sorted(MODEL_SLUG), default=MODEL,
                       help="which model to run; also selects the run label and "
                            "the results root, so models never share a directory")

    args = ap.parse_args()
    apply_run_identity(args)
    return args.func(args)


if __name__ == "__main__":
    raise SystemExit(main())
