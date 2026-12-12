"""Locked directions for the separate random-mask and propagation questions."""

from supplement import CITY, CORRECTED, G

# Native arrays (same accumulation order) for the original eight.
MAIN = (
    ("Full vs background", "ref_full", "ref_background"),
    ("Full vs city and octave", "ref_full", "ref_" + CITY),
    ("Full vs corrected clusters", "ref_full", "ref_" + CORRECTED),
    ("Broadcast vs background", "ref_" + G, "ref_background"),
    ("Full vs broadcast", "ref_full", "ref_" + G),
    ("Retention beyond 75%", "broadcast_gain", "three_quarters_full_gain"),
    ("Restore M at broadcast", "restore_" + G + "_winner", "ref_" + G),
    ("Broadcast vs corrected at common b", "ref_" + G, "locked_correction"),
)
TRANSFER = (
    ("Full vs Qplus at a common b", "ref_full", "common_group:exact:reuse"),
    ("Full vs Nplus16 at a common b", "ref_full", "common_nplus_extra"),
    ("Full vs Nplus16 after calibration", "ref_full", "ref_nplus_extra"),
    ("Qplus vs Q at a common b", "common_group:exact:reuse", "common_group:exact"),
)

# Practical arms use the deployed files. Additive interventions use identical
# native arithmetic for their base and augmented score, including when delta=0.
BASIC = (
    ("Pure vs P", "ease_pure_best", "P"),
    ("Pure vs all pivots", "ease_pure_best", "ease_pure_all"),
    ("Pure vs static", "ease_pure_best", "static_pure"),
    ("Pure vs direct", "ease_pure_best", "graph_walk"),
    ("Pure vs tuned EASE", "ease_pure_best", "own_tuned"),
    ("Pure vs pure walk", "ease_pure_best", "walk_pure_best"),
    ("Restore M after degree expansion", "relay_degree_winner", "relay_degree_base"),
    ("Degree expansion vs full", "degree_best", "full"),
)
CENTER = (
    ("Centered vs pure at 128", "ease_centered_128", "ease_pure_128"),
    ("Centered vs one pass with prior", "ease_centered_128", "ease_single"),
    ("Centered vs all pivots", "ease_centered_128", "ease_centered_all"),
    ("Centered vs static", "ease_centered_128", "static_centered"),
    ("Centered vs centered walk", "ease_centered_128", "walk_centered_best"),
    ("Centered vs direct", "ease_centered_128", "graph_walk"),
    ("Centered vs tuned EASE", "ease_centered_128", "own_tuned"),
    ("Centered vs group smoothing", "ease_centered_128", "positive_group"),
    ("Centered vs soft", "ease_centered_128", "soft_128"),
    ("Restore M after centered expansion", "relay_centered_winner", "relay_centered_base"),
)
WALK = (
    ("Walk vs direct", "walk_centered_best", "graph_walk"),
    ("Walk vs one pass with prior", "walk_centered_best", "walk_single"),
    ("Walk vs pure", "walk_centered_best", "walk_pure_best"),
    ("Walk vs all pivots", "walk_centered_best", "walk_centered_all"),
    ("Walk vs static", "walk_centered_best", "walk_static_centered"),
    ("Walk vs tuned EASE", "walk_centered_best", "own_tuned"),
    ("Walk vs int8", "walk_centered_best", "walk_centered_best-int8"),
)
MATRIX = BASIC + CENTER + WALK
IMPLEMENTATIONS = tuple(
    ("Graph table vs incidence " + s, s, "incidence_" + s)
    for s in ("graph_walk", "walk_centered_all", "walk_centered_best", "walk_static_centered")
)
I = "incidence_walk_centered_best"
PRACTICAL = (
    ("Incidence walk vs incidence direct", I, "incidence_graph_walk"),
    ("Incidence walk vs tuned EASE", I, "own_tuned"),
    ("Incidence walk vs incidence all", I, "incidence_walk_centered_all"),
    ("Incidence walk vs incidence static", I, "incidence_walk_static_centered"),
    ("Incidence walk vs dense tuned EASE", I, "unpruned_tuned"),
    ("Incidence walk vs tuned positive feedback", I, "chosen_P_centered_best"),
    (
        "Incidence static vs incidence direct",
        "incidence_walk_static_centered",
        "incidence_graph_walk",
    ),
    ("Incidence static vs tuned EASE", "incidence_walk_static_centered", "own_tuned"),
)
JOINT = MATRIX + IMPLEMENTATIONS + PRACTICAL
assert len(MAIN) == len(BASIC) == 8 and len(MATRIX) == 25 and len(JOINT) == 37


def manual(events):
    return {
        "broadcast_gain": events["ref_" + G] - events["ref_background"],
        "three_quarters_full_gain": 0.75 * (events["ref_full"] - events["ref_background"]),
    }
