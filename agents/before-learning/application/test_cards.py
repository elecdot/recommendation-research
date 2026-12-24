"""Reader checks with synthetic rows only, including deliberately invalid hidden cells."""

import unittest
from collections import Counter
from itertools import product
from unittest.mock import patch

import cards


def columbia(*entries):
    header = b"iid,id,gender,idg,condtn,wave,round,position,positin1,order,partner,pid,match,dec_o,field,dec"
    return [header] + [
        f'{u},,,,,{wave},,,,,,{v},{match},{copy},"A,B",{choice}'.encode()
        for wave, u, v, match, copy, choice in entries
    ]


class ReaderTests(unittest.TestCase):
    def test_locked_before_any_read(self):
        with patch.object(cards, "_read", side_effect=AssertionError):
            for source in ("mixmosa", "columbia", "northwestern"):
                with self.assertRaises(PermissionError):
                    cards.load_reserved(source)
                with self.assertRaises(PermissionError):
                    cards.load_reserved(source, protocol_frozen="True")
            for waves in ((12,), (1, 1), (), (22,)):
                with self.assertRaises(ValueError):
                    cards.cluster_labels("columbia", waves=waves)

    def test_columbia(self):
        data = columbia(
            (3, 1, 2, 0, 0, 1),
            (3, 2, 1, 0, 1, 0),
            (3, 1, 3, 0, 1, 1),
            (3, 3, 1, 0, 1, 1),
            (3, 3, 2, 0, 0, ""),
            (3, 2, 3, 0, 0, 0),
            (3, 1, "", 0, 0, "hidden"),
            (4, 4, 5, 0, 0, "hidden"),
        )
        counts = {}
        with patch.object(cards, "_read", return_value=data):
            (event,) = cards.load_reserved(
                "columbia", protocol_frozen=True, waves=[3], audit=counts
            )
        self.assertEqual(event, {0: {1: (1, 0)}, 1: {0: (0, 1)}, 2: {}})
        self.assertEqual(
            counts,
            {
                "unlinked_rows": 1,
                "structural_dyads": 3,
                "missing_decision": 1,
                "failed_copy_check": 1,
                "accepted_dyads": 1,
                "empty_participant_events": 1,
            },
        )
        self.assertEqual(cards.cluster_labels("columbia", waves=(3, 4, 5)), [0, 0, 1])

    def test_northwestern(self):
        data = [
            b'"gID","actorID","partnerID","order","gender","date.again","attractive","sexy"',
            b"1,1,2,,,1,,",
            b"1,2,1,,,1,,",
            b"1,1,3,,,NA,,",
            b"1,3,1,,,0,,",
        ]
        counts = {}
        with patch.object(cards, "_read", return_value=data):
            (event,) = cards.load_reserved(
                "northwestern", protocol_frozen=True, audit=counts
            )
        self.assertEqual(event, {0: {1: (1, 1)}, 1: {0: (1, 1)}, 2: {}})
        self.assertEqual(counts["missing_decision"], 1)
        for bad in (data[:-1], data + [data[1]], data[:-1] + [b"1,3,1,,,2,,"]):
            with (
                patch.object(cards, "_read", return_value=bad),
                self.assertRaises(ValueError),
            ):
                cards.load_reserved("northwestern", protocol_frozen=True, audit={})

    def test_mixmosa(self):
        inputs = {
            "swiping": [
                b"id,swiper_user_id,swipee_user_id,event_id,liked",
                b"1,1,2,3,false",
                b"2,2,1,3,true",
                b"3,3,4,4,hidden",
            ],
            "mixmosa": [
                b"event_id,male_user_id,female_user_id,does_male_like_female,does_female_like_male,mutual_interest",
                b"3,1,2,false,true,0",
                b"4,3,4,hidden,hidden,hidden",
            ],
        }
        with patch.object(cards, "_read", side_effect=inputs.__getitem__):
            (event,) = cards._load("mixmosa", [[b"3"]], Counter())
        self.assertEqual(event, {0: {1: (0, 1)}, 1: {0: (1, 0)}})
        self.assertEqual(
            cards._components(
                [
                    (b"1", b"a", b"b"),
                    (b"2", b"c", b"d"),
                    (b"3", b"c", b"a"),
                    (b"4", b"e", b"f"),
                ]
            ),
            [[b"1", b"2", b"3"], [b"4"]],
        )


class OutcomeTests(unittest.TestCase):
    def test_any_mutual(self):
        # Each fixed first item is equally likely. Compare integer path counts.
        for deck in product(tuple(product((0, 1), repeat=2)), repeat=3):
            counts = Counter()
            histories = Counter()
            for arm in (1, -1):
                for i, (x, z) in enumerate(deck):
                    x2, z2 = deck[(i + arm * (2 * x - 1)) % 3]
                    histories[x, x2] += arm
                    counts["any"] += arm * max(x * z, x2 * z2)
                    counts["second"] += arm * x2 * z2
            self.assertFalse(any(histories.values()))
            self.assertEqual(counts["any"], counts["second"])
            types = {x + x * z for x, z in deck}
            self.assertEqual(abs(counts["any"]), 2 if len(types) == 3 else 0)


if __name__ == "__main__":
    unittest.main()
