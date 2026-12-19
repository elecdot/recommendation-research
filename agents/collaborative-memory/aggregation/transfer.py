"""Check a low-order explanation of a decision reversal on later releases."""

import argparse
from pathlib import Path

import numpy as np

from attribution import expansion
from ceiling import menu
from gauge import hist, save, training
from panel import ROOT, fit_maxent, panel, space


def utilities(prob, t):
    """Return the policy's average reward on each of the 256 possible profiles."""
    x = space(8)
    seen, options = menu(8, t)
    result = np.zeros(len(x))
    for q, actions in zip(seen, options, strict=True):
        labels = (x[:, q] @ (1 << np.arange(t-1, -1, -1))).astype(int)
        joint = np.zeros((1 << t, len(actions)))
        np.add.at(joint, labels, prob[:, None] * x[:, actions])
        scorer = np.argmax(joint.round(12), axis=1)
        result += x[np.arange(len(x)), actions[scorer[labels]]]
    return result / len(seen)


def me(x):
    return fit_maxent(x.T @ x / len(x))[0]


def study(source, pilot, sample, tag, t):
    old_pair = utilities(me(source), t)
    old_rich = utilities(hist(source), t)
    f = old_rich - old_pair
    walsh = expansion(8, f, t+1)
    low = walsh[:, 1] + walsh[:, 2]
    early, test = np.array_split(
        sample[np.random.default_rng([81319, tag]).permutation(len(sample))], 2
    )
    p, e, y = hist(pilot), hist(early), hist(test)
    ep, pp = me(early), me(pilot)

    # Forecasts use only this early panel and the source. A linear
    # or quadratic Walsh component can equivalently use just the Gram.
    late_pair = utilities(ep, t)
    late_rich = utilities(e, t)
    true = y @ f
    baseline = y @ old_pair

    def std_err(effect):
        return np.sqrt((y @ ((effect - y @ effect)**2))/(len(test)-1))

    return dict(tag=tag, t=t, early=len(early), held_out=len(test),
                old=p @ f, update_1=p @ f + (e-p) @ walsh[:, 1],
                update_2=p @ f + (e-p) @ low,
                early_me=ep @ f, early_me_plus_offset=(ep+p-pp) @ f,
                early_empirical=e @ f, actual=true, actual_se=std_err(f),
                baseline=baseline, refit_pair=y @ (late_pair-old_pair),
                refit_pair_se=std_err(late_pair-old_pair),
                refit_raw=y @ (late_rich-old_pair),
                raw_minus_pair=y @ (late_rich-late_pair),
                raw_minus_pair_se=std_err(late_rich-late_pair),
                oracle=y @ (utilities(y,t)-old_pair))


def run(stage, outdir):
    tr, dev = training()
    source, pilot = tr[:, 1:-1], dev[:, 1:-1]
    if stage == "old":
        panels = {part: panel(part)[:, 1:-1] for part in (2, 3)}
    else:
        panels = {part: (np.load(ROOT / f"later-{part}.npy")>0).astype(float)
                  for part in (3,4)}
    rows = [study(source, pilot, x, tag, t) for tag, x in panels.items()
            for t in (2,3,4,5)]
    save(outdir / f"transfer-{stage}.csv", rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("stage", choices=["old", "later"])
    p.add_argument("--out", type=Path, default=Path("panel_results"))
    opts = p.parse_args()
    run(opts.stage, opts.out)
