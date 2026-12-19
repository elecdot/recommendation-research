"""Sensitivity and stale popularity checks after the later Jester opening."""
from pathlib import Path

import numpy as np

from ceiling import menu
from gauge import hist, save, training
from panel import ROOT, space
from transfer import me, study, utilities


def popular(rates, t):
    _, options = menu(8, t)
    winners = options[np.arange(len(options)), rates[options].argmax(axis=1)]
    return space(8)[:, winners].mean(axis=1)


def controls(source, sample, tag, t, split):
    early, test = np.array_split(sample[np.random.default_rng(
        [81319, tag, split]).permutation(len(sample))], 2)
    odds = hist(test)
    pair = utilities(me(early),t)
    ref = utilities(me(source),t)
    pop = popular(early.mean(axis=0),t)
    old = popular(source.mean(axis=0),t)
    raw = utilities(hist(source), t)
    fresh_empirical = utilities(hist(early), t)
    return np.array([odds @ gain for gain in (
        ref, raw-ref, pair-ref, pop-ref, old-ref, pair-pop, fresh_empirical-pair)])


def verify():
    source, pilot = training()
    source, pilot = source[:, 1:-1], pilot[:, 1:-1]
    rows = []
    for part in [3,4]:
        sample = (np.load(ROOT/f"later-{part}.npy")>0).astype(float)
        for t in [2,3,4,5]:
            m = np.array([controls(source, sample, part, t, r) for r in range(64)])
            fixed = study(source,pilot,sample,part,t)
            np.testing.assert_allclose(m[0, [0,1,2,6]], [fixed[k] for k in
                ("baseline","actual","refit_pair","raw_minus_pair")], atol=1e-12)
            for idx, name in enumerate(("old_pair","old_raw_gain","refit_pair_gain",
                                       "new_popularity_gain","old_popularity_gain",
                                       "refit_pair_minus_pop","refit_raw_minus_pair")):
                rows.append(dict(dataset=part,t=t,metric=name,original=m[0,idx],
                                 split_average=m[:,idx].mean(),
                                 split_sd=m[:,idx].std(ddof=1),positive=int((m[:,idx]>0).sum())))
    signs = (np.load(ROOT / "later-4-signs.npy") > 0).astype(float)
    save(Path("panel_results/transfer-sensitive.csv"), rows)
    save(Path("panel_results/transfer-offscale.csv"),
         [study(source, pilot, signs, 4, t) for t in [2,3,4,5]])


if __name__ == "__main__":
    verify()
