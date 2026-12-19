"""Check independent output against the main study, either synthetic or released."""
import argparse
import json
from pathlib import Path

import numpy as np

import independent
import study


def fixture():
    rng = np.random.default_rng(88237)
    rng.normal(size=120)
    rng.normal(size=6)
    groups = rng.normal(size=(4, 10))
    x = study.signs((-(groups[rng.integers(0, 4, size=5000)]
                       + rng.normal(size=(5000, 10)))).argsort(axis=1))
    a, b, c, d = [x[r] for r in study.SPLIT.values()]
    p, selection = study.selection(a, b)
    p, gate = study.acquire(p, np.vstack((a, b)), c)
    gate["digests"] = study.lock(p)
    ev = study.evaluate(p, gate, d)
    return selection, gate, ev


def compare(selected, gate, tested, alt):
    names = {"winner": "single", "linear": "zero", "refit_me6": "new_me6",
             "refit_full": "new_full"}
    for k, v in alt["decision_sha256"].items():
        assert gate["digests"][names.get(k, k)] == v, k
    measures = tested["comparison_to_old_me6"]
    for k in study.LISTS:
        x, y = selected["lists"][k], alt["lists"][k]
        assert x["mask_digest"] == y["mask_sha256"], k
        assert abs(x["forecast_1k"]["projected"] - y["S_fitted_per_1000"]) < 1e-10
        assert abs(gate["gains_1k"][k]["mean"] - y["G_gain_per_1000"]) < 1e-10
        assert abs(measures[k]["mean"] - y["E_gain_per_1000"]) < 1e-10
    assert abs(tested["hindsight_1k"] - alt["lists"]["hindsight"]["E_gain_per_1000"]) < 1e-10
    for k, v in alt["E_total_hits"].items():
        assert measures[names.get(k, k)]["hits"] == v
    for a, b in study.COMPARISONS:
        base = tested["primary"][a + "_minus_" + b]
        other = alt["comparison_per_1000"][a + "-" + b.replace("new_", "refit_")]
        for mine, theirs in (("benefits", "helpful_requests"), ("harms", "harmful_requests"),
                             ("better_off", "raw_people_up"), ("worse_off", "raw_people_down"),
                             ("changed_cells", "changed_cells")):
            assert base[mine] == other[theirs]
        for mine, theirs in (("net_1k", "mean"), ("se", "se"), ("interval", "interval")):
            np.testing.assert_allclose(base[mine], other[theirs], atol=1e-11, rtol=1e-11)
    for mine, theirs in (("gates", "paid"), ("free", "free")):
        x, y = gate[mine], alt["gate"][theirs]
        for key in ("point", "cautious"):
            assert x[key] == y[key]
        np.testing.assert_allclose(x["statistic"], y["e_value"], atol=1e-11, rtol=1e-11)
    assert gate["changed_targets"] == alt["gate"]["changed_targets"]
    print("Matched 12 policies, five ranked lists, both prices, six primary contrasts and hindsight.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--released", action="store_true")
    parser.add_argument("--dir", type=Path, default=Path(__file__).parent)
    args = parser.parse_args()
    model = independent.SixItemModel()
    if args.released:
        other = independent.replay(
            independent.archive_reader(study.ROOT / "sushi3-2016.zip"), model)
        records = [json.loads((args.dir / (k + ".json")).read_text())
                   for k in ("select", "gate", "test")]
        compare(*records, other)
    else:
        compare(*fixture(), independent.synthetic(model))
