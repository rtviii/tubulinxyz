"""Summarize eval_assistant.py artifacts: pass/fail, latency, calls and output tokens per model.

    python3 scripts/eval_summary.py notes/eval_runs/<ts>.jsonl [...]
    python3 scripts/eval_summary.py $(ls -t notes/eval_runs/*.jsonl | head -5)
"""
import json, sys, statistics as st
for path in sys.argv[1:]:
    rows = [json.loads(l) for l in open(path) if l.strip()]
    if not rows: print(path, "empty"); continue
    metas = [(r.get("result") or {}).get("meta") or {} for r in rows]
    model = next((m.get("model") for m in metas if m.get("model")), "?")
    tot = [m["total_ms"] / 1000 for m in metas if m.get("total_ms")]
    calls = [len(m.get("llm_calls") or []) for m in metas if m.get("llm_calls")]
    out = [sum(c.get("completion_tokens") or 0 for c in m.get("llm_calls") or []) for m in metas if m.get("llm_calls")]
    fails = [r["case"] for r in rows if r.get("hard_fail")]
    soft = sum(len(r.get("soft_warn") or []) for r in rows)
    kinds = {}
    for r in rows: kinds[r.get("kind")] = kinds.get(r.get("kind"), 0) + 1
    print(f"{path.split('/')[-1]} model={model} cases={len(rows)} pass={len(rows)-len(fails)} fail={fails} soft_warn={soft} kinds={kinds}")
    if tot: print(f"   latency s: median={st.median(tot):.1f} mean={st.mean(tot):.1f} min={min(tot):.1f} max={max(tot):.1f} | calls/query mean={st.mean(calls):.1f} max={max(calls)} | out tokens/query median={st.median(out):.0f}")
