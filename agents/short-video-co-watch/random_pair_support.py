"""Count observed joint audiences for two randomly assigned videos per viewer."""

import argparse
import csv
import json
from collections import defaultdict
from pathlib import Path


def measure_support(data_dir: Path) -> dict:
    # For each window choose the earliest assigned item without consulting its response.
    anchors = {}
    candidates = {}
    with (data_dir / "log_random_4_22_to_5_08_pure.csv").open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream):
            if row["date"] == "20220422":
                first = anchors
            elif "20220423" <= row["date"] <= "20220424":
                first = candidates
            else:
                continue
            user = int(row["user_id"])
            event = (int(row["time_ms"]), int(row["video_id"]))
            if user not in first or event < first[user]:
                first[user] = event

    audience = defaultdict(set)
    with (data_dir / "log_standard_4_08_to_4_21_pure.csv").open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream):
            audience[int(row["video_id"])].add(int(row["user_id"]))

    distinct_pairs = set()
    other_viewers = []
    for user in anchors.keys() & candidates.keys():
        anchor, candidate = anchors[user][1], candidates[user][1]
        if anchor == candidate:
            continue
        distinct_pairs.add((anchor, candidate))
        common = audience[anchor] & audience[candidate]
        common.discard(user)
        other_viewers.append(len(common))

    return {
        "viewers_with_anchor": len(anchors),
        "viewers_with_candidate": len(candidates),
        "viewers_with_distinct_anchor_and_candidate": len(other_viewers),
        "distinct_ordered_pairs": len(distinct_pairs),
        "viewer_pairs_by_minimum_other_viewers_shown_both": {
            threshold: sum(n >= threshold for n in other_viewers) for threshold in (1, 5, 20)
        },
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data_dir", type=Path, help="extracted KuaiRand-Pure/data directory")
    print(json.dumps(measure_support(parser.parse_args().data_dir), indent=2))
