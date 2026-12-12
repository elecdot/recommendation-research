"""Read boundary selections on development rows and widen in both directions."""

import argparse

from calibration import screen_grid
from common import OUT, load, save_json
from context import TASKS, context, development
from supplement import G, cost_proxy, make


def extend(ctx, screen, valid, previous, budget):
    branch = make(ctx, previous["spec"], budget)
    choices = [r for r in previous["scores"] if r["pooled"] is not None]
    old = {v["b"] for v in choices}
    levels = [-256, -128, -64, -48, -32, -24, -20, -12, 12, 20, 24, 32, 48, 64, 128, 256]
    extra = sorted(set(levels) - old)
    for_screen = screen_grid(ctx, screen, branch, extra, anchor=previous["anchor"]).mean(0)
    for_valid = screen_grid(ctx, valid, branch, extra, anchor=previous["anchor"]).mean(0)
    n, m = len(screen.sample), len(valid.sample)
    for b, s, v in zip(extra, for_screen, for_valid):
        choices.append({"b": b, "screen": s, "validation": v, "pooled": (s * n + v * m) / (n + m)})
    winner = max(choices, key=lambda r: (r["pooled"], -abs(r["b"]), -r["b"]))
    return {
        "old": previous["winner"],
        "winner": winner,
        "spec": previous["spec"],
        "boundary": abs(winner["b"]) == 256,
        "scores": choices,
    }


def main(name):
    ctx = context(name)
    screen = development(name, "screen")
    valid = development(name, "validation")
    budget = cost_proxy(make(ctx, G, None))
    for family in ("slopes", "restore"):
        for path in sorted((OUT / name / family).glob("*.json")):
            rec = load(path)
            out = OUT / name / "boundary" / family / path.name
            if not rec["boundary"] or out.exists():
                continue
            extended = extend(ctx, screen, valid, rec, budget)
            save_json(out, extended)
            print(name, family, rec["spec"], extended["winner"]["b"], flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("platform", choices=TASKS)
    main(parser.parse_args().platform)
