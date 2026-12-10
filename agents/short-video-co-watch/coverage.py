"""Count historical co-watch paths for early KuaiRand-Pure random impressions."""

import argparse
import csv
import json
from collections import defaultdict
from pathlib import Path


def coverage(data_dir: Path) -> dict[str, int]:
    shown_by_user = defaultdict(set)
    watched_by_user = defaultdict(set)
    audience_by_video = defaultdict(set)
    standard = data_dir / "log_standard_4_08_to_4_21_pure.csv"
    with standard.open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream):
            user, video = int(row["user_id"]), int(row["video_id"])
            shown_by_user[user].add(video)
            if row["long_view"] == "1":
                watched_by_user[user].add(video)
                audience_by_video[video].add(user)

    counts = {
        "random_impressions": 0,
        "absent_from_viewers_standard_history": 0,
        "viewer_has_a_historical_long_view": 0,
        "candidate_has_a_historical_long_view": 0,
        "has_a_co_watch_path": 0,
    }
    random_log = data_dir / "log_random_4_22_to_5_08_pure.csv"
    with random_log.open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream):
            if not "20220422" <= row["date"] <= "20220424":
                continue
            counts["random_impressions"] += 1
            user, video = int(row["user_id"]), int(row["video_id"])
            if video in shown_by_user[user]:
                continue
            counts["absent_from_viewers_standard_history"] += 1
            if not watched_by_user[user]:
                continue
            counts["viewer_has_a_historical_long_view"] += 1
            viewers = audience_by_video[video]
            if not viewers:
                continue
            counts["candidate_has_a_historical_long_view"] += 1
            # The candidate was absent from this viewer's history, so a shared
            # audience member is necessarily a different viewer.
            if any(not viewers.isdisjoint(audience_by_video[seed]) for seed in watched_by_user[user]):
                counts["has_a_co_watch_path"] += 1
    return counts


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data_dir", type=Path, help="extracted KuaiRand-Pure/data directory")
    print(json.dumps(coverage(parser.parse_args().data_dir), indent=2))
