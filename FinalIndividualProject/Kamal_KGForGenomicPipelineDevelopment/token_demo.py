"""Compare tokens: full original plan texts vs. retrieved graph context for the same task.

Token counts are exact for the model's tokenizer: each text is sent to Groq with
max_completion_tokens=1 and we read usage.prompt_tokens (minus the fixed chat-template
overhead). This costs a few thousand input tokens per run. Without GROQ_API_KEY it
falls back to a rough chars/4 ESTIMATE and says so.

Usage: python token_demo.py "time course differential expression for bulk RNA seq" [--graph data/graph.json]
"""
import argparse
from pathlib import Path

from build_graph import load_graph
from query import retrieve


def matching_plans(context, plans_dir="data/plans"):
    """All full plan texts, and the names of the plans the retrieved context drew from.

    This is the "matching plan" selection behind the README token table; query.py --baseline reuses it.
    """
    plans = {p.stem: p.read_text() for p in sorted(Path(plans_dir).glob("*.txt"))}
    matched = [p for p in plans if f"== Plan: {p} " in context]
    return plans, matched


def make_counter(model):
    """Exact tokens for `model` via Groq: prompt_tokens of a 1-token request minus the empty-prompt baseline."""
    try:
        import groq
        from extract import load_env
        load_env()  # picks up GROQ_API_KEY from the project's .env if it is not exported
        client = groq.Groq()  # reads GROQ_API_KEY

        def prompt_tokens(text):
            r = client.chat.completions.create(model=model, messages=[{"role": "user", "content": text}],
                                               max_completion_tokens=1, reasoning_effort="low")
            return r.usage.prompt_tokens
        base = prompt_tokens("")  # chat-template overhead, identical for every text
    except Exception as err:  # no/invalid key or no network
        print(f"[!] Groq token counting unavailable ({type(err).__name__}); using chars/4 ESTIMATE.\n")
        return (lambda text: max(1, len(text) // 4)), "estimated tokens (chars/4)"
    return (lambda text: prompt_tokens(text) - base), f"tokens ({model} tokenizer, via Groq usage)"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("task")
    ap.add_argument("--graph", default="data/graph.json")
    ap.add_argument("--plans-dir", default="data/plans")
    ap.add_argument("--model", default="openai/gpt-oss-120b")
    ap.add_argument("--show-context", action="store_true", help="also print the retrieved context")
    args = ap.parse_args()

    g = load_graph(args.graph)
    context = retrieve(g, args.task)
    plans, matched = matching_plans(context, args.plans_dir)
    count, unit = make_counter(args.model)

    all_plans = count("\n\n".join(plans.values()))
    rel_plans = count("\n\n".join(plans[p] for p in matched)) if matched else 0
    graph_ctx = count(context)

    print(f"Task: {args.task}")
    print(f"Unit: {unit}\n")
    rows = [(f"(a)  all {len(plans)} full plan texts ({', '.join(plans)})", all_plans)]
    if matched:
        rows.append((f"(a') only the matching plan(s) ({', '.join(matched)})", rel_plans))
    rows.append(("(b)  retrieved graph context", graph_ctx))
    w = max(len(r[0]) for r in rows) + 2
    for label, n in rows:
        print(f"{label:<{w}}{n:>8,}")
    print()
    print(f"ratio (a)/(b)  = {all_plans / graph_ctx:.1f}x fewer tokens with the graph")
    if matched:
        print(f"ratio (a')/(b) = {rel_plans / graph_ctx:.1f}x")
    if args.show_context:
        print("\n" + context)


if __name__ == "__main__":
    main()
