"""Separate the effect of conditioning on the anchor history from the effect of selecting a layout."""

import argparse
import json

import numpy as np
from data import HERE
from external import TEST as OTTO
from inference import DIS, write
from news import TEST as NEWS
from trial import Trial, evaluate, parse


def run(dataset):
    choices = json.loads((HERE / f"context-{dataset}.json").read_text())
    dates = OTTO if dataset == "otto" else NEWS
    names = {name for _, name in choices.values()}
    primary = {date: Trial(dataset, date, "test") for date in dates}
    for date, trial in primary.items():
        missing = sorted(names.difference(trial.names))
        if missing:
            evaluate(
                dataset, date, [parse(name) for name in missing], "source-matched", True
            )

    pairs = [
        (role + "_matched", (f"context-test-{strength}", name), ("source", name))
        for role, (strength, name) in choices.items()
    ]
    ka, signed = choices["utility"]
    kb, probability = choices["probability"]
    pairs.append(
        (
            "separately_selected",
            (f"context-test-{ka}", signed),
            (f"context-test-{kb}", probability),
        )
    )

    rows = []
    for label, (tag_a, policy_a), (tag_b, policy_b) in pairs:
        users, blocks = [], []
        for date in dates:
            a = Trial(dataset, date, tag_a)
            if tag_b == "source":
                b = (
                    primary[date]
                    if policy_b in primary[date].names
                    else Trial(dataset, date, "source-matched")
                )
            else:
                b = Trial(dataset, date, tag_b)
            assert np.array_equal(a.q, b.q)
            a_index, b_index = a.index[policy_a], b.index[policy_b]
            a_rank, b_rank = a.ranks[a_index], b.ranks[b_index]
            a_bytes = a.bytes[a_index, a.groups].astype(float)
            b_bytes = b.bytes[b_index, b.groups].astype(float)
            hit_difference = ((a_rank > 0).astype(np.int8) - (b_rank > 0)) * a.mask
            ndcg_difference = (DIS[a_rank] - DIS[b_rank]) * a.mask
            users.append(a.q[:, 1])
            blocks.append(
                a.weight
                * np.column_stack(
                    [
                        a.mask.sum(axis=1),
                        np.ones(len(a.q)),
                        hit_difference.sum(axis=1),
                        ndcg_difference.sum(axis=1),
                        b_bytes - a_bytes,
                    ]
                )
            )
        _, groups = np.unique(np.concatenate(users), return_inverse=True)
        events, refreshes, hits, ndcg, savings = [
            np.bincount(groups, weights=column) for column in np.concatenate(blocks).T
        ]
        row = {
            "dataset": dataset,
            "comparison": label,
            "policy_a": policy_a,
            "policy_b": policy_b,
        }
        for key, effect, denominator in [
            ("hit_difference", hits, events),
            ("ndcg_difference", ndcg, events),
            ("bytes_saved", savings, refreshes),
        ]:
            estimate = effect.sum() / denominator.sum()
            n = np.count_nonzero(denominator)
            se = (
                np.sqrt(n / (n - 1))
                * np.linalg.norm(effect - denominator * estimate)
                / denominator.sum()
            )
            row.update(
                {
                    key: estimate,
                    key + "_lo95": estimate - 1.96 * se,
                    key + "_hi95": estimate + 1.96 * se,
                }
            )
        rows.append(row)
    write(HERE / "results" / f"{dataset}-context-pairs.csv", rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dataset", choices=["otto", "adressa"])
    run(parser.parse_args().dataset)
