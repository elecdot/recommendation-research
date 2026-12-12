"""Build a self-contained, offline comparison of measured CPU implementations."""

import csv
import json
from pathlib import Path

BASE = Path(__file__).resolve().parent
STUDY = BASE.parents[1] / "experiments/ease-market-granularity"
OUT = STUDY / "results"

G = "alt:visits-64:nonzero_mean"
DISPLAY = {
    "background": "固定背景 B",
    "full": "完整负分支 F",
    G: "分组广播 G",
    "F": "完整负分支 F",
    "G": "分组广播 G",
    "support:mean": "只保留负边位置",
    "group:backoff": "市场与热度档回退",
    "group:exact": "精确市场热度均值",
    "group:visits-64:reuse": "共访簇正边校正 C",
    "gate-free": "独立调节正边校正",
    "prune:rows:0.25": "按行保留 1/4 负边",
    "prune:rows:0.125": "按行保留 1/8 负边",
    "prune:abs:0.25": "全局保留 1/4 负边",
    "prune:abs:0.125": "全局保留 1/8 负边",
    "matched:rows": "等 G 字节的按行剪枝",
    "own_tuned": "独立调参 EASE",
    "P": "单轮正表 P",
    "svd": "纯 SVD 投影",
    "positive_group": "正表共访簇平滑",
    "degree_best": "带度数项的正表二跳",
    "graph_walk": "单跳共现图 W",
    "direct": "单跳共现图 W",
    "graph_compact_walk": "逐行裁剪共现图",
    "graph_nnridge": "重拟合非负岭回归",
    "ease_pure_best": "正表二跳，无背景",
    "ease_centered_128": "正表二跳，128 个入口",
    "ease_centered_best": "正表二跳，开发集选深度",
    "ease_centered_all": "正表完整传播",
    "static_centered": "正表静态传播",
    "walk_pure_best": "共现图二跳，无背景",
    "walk_single": "单跳共现图加候选校正",
    "walk_centered_all": "共现图完整传播",
    "walk_centered_best": "共现图动态传播",
    "walk_static_centered": "共现图静态传播",
    "area": "市场条件期望 V",
    "regional": "区域热度",
    "distance": "球面距离与热度",
    "mix_area": "单跳加市场期望",
    "mix_distance": "单跳加距离与热度 Z",
    "mix_regional": "单跳加区域热度",
    "ease_hard_centered": "正表动态传播",
    "walk_hard_centered": "共现图动态传播",
    "walk_all_centered": "共现图完整传播",
}
CASES = [
    (
        "fsq-suffix",
        "Foursquare · 传播验证",
        16789,
        "独立后缀，用于传播和部署问题。各表的推断范围见报告第 12–13 页。",
    ),
    (
        "fsq-test",
        "Foursquare · 随机遮盖",
        12000,
        "负表粒度的主要确认队列。完整分支 F 和广播 G 的斜率均为 1。",
    ),
    (
        "fsq-chronology",
        "Foursquare · 时间顺序",
        12000,
        "按每位用户的首次到访时间拆分，训练与词表仍共享观察期。",
    ),
    (
        "bright-test",
        "Brightkite · 短档案",
        3226,
        "训练用户访问 2–6 处地点。保持同一协议的独立迁移检查。",
    ),
    (
        "transfer",
        "Gowalla · 排除旧用户",
        3742,
        "从同一公开档案排除旧用户，地点有重合。空间模型可以使用地点坐标。",
    ),
    (
        "yelp-development",
        "Yelp · 旧开发队列",
        1418,
        "已反复查看的开发用户。F 采用后续斜率 1.5，不等同于历史的 1.75。",
    ),
]


def read(p):
    with p.open() as f:
        return list(csv.DictReader(f))


def item_label(k):
    key = k.removesuffix("-int8").removeprefix("incidence_")
    if k.startswith("incidence_"):
        fam = "incidence"
    elif key in ("area", "regional", "distance", "mix_area", "mix_distance", "mix_regional"):
        fam = "space"
    elif key.startswith(("walk_", "graph_", "direct")):
        fam = "walk"
    elif key in ("P", "degree_best", "positive_group", "static_centered", "svd") or key.startswith(
        "ease_"
    ):
        fam = "positive"
    else:
        fam = "signed"
    return DISPLAY[key] + (" · 二部图" if fam == "incidence" else "") + (
        " · int8" if k.endswith("-int8") else ""
    ), fam


def spatial(task, root):
    """Additional operating points measured after opening the first rankings."""
    if task not in ("transfer", "bright-test", "fsq-test", "fsq-chronology"):
        return []
    platform = task.split("-")[0]
    rows = []
    tail = OUT / "posthoc"
    if task != "transfer":
        values = read(root / "spatial-followup.csv")
        costs = {r["label"]: r for r in read(tail / f"{platform}-spatial-cpu.csv")}
        labels = {"distance": "距离与热度", "distance_mixture": "距离与单跳联合 Z"}
        if task == "bright-test":
            labels["transferred_distance"] = "沿用 Gowalla 距离参数"
        for key, name in labels.items():
            p = costs[key]
            chosen = {int(r["k"]): r for r in values if r["model"] == key}
            rows.append((key, name, chosen, p, p["median"], p["p95"]))
    all_scores = read(root / "spatial-depth.csv")
    prices = {r["arm"]: r for r in read(tail / f"{platform}-spatial-serving-cpu.csv")}
    for k, name in (
        ("M", "Z 加负幅度"),
        ("binary", "Z 加负边计数"),
        ("W4", "Z 加四入口二跳"),
    ):
        cost = prices[k]
        values = {int(r["k"]): r for r in all_scores if r["arm"] == k}
        rows.append(("Z+" + k, name, values, cost, cost["median_us"], cost["p95_us"]))
    models = []
    for key, label, values, p, median, p95 in rows:
        cols = [float(values[k][m]) for m in ("ndcg", "recall") for k in (20, 100, 500)]
        assert all(0 <= x <= 1 for x in cols)
        models.append(
            {
                "key": key,
                "name": label + " · 事后",
                "group": "space",
                "posthoc": True,
                "mb": int(p["payload"]) / 1e6,
                "temp": int(p["scratch"]) / 1e3,
                "p50": float(median),
                "p95": float(p95),
                "score": cols,
            }
        )
    return models


def export():
    cases = []
    for task, label, n, note in CASES:
        if task == "transfer":
            root = STUDY / "transfer/results"
            models = read(root / "deployed.csv")
            timing = {r["model"]: r for r in read(root / "cpu.csv")}
            prices = {r["label"]: r for r in read(root / "prices.csv")}
            attrs = ("arm", "workspace")
        else:
            root = OUT / "assessment" / task
            models = read(root / "scores.csv")
            timing = {r["label"]: r for r in read(OUT / "timing" / (task.split("-")[0] + ".csv"))}
            prices = timing
            attrs = ("model", "scratch_bytes")
        mapped = {(r[attrs[0]], int(r["k"])): r for r in models}
        values = []
        for key, r in timing.items():
            if (key, 100) not in mapped:
                continue
            name, group = item_label(key)
            cols = [
                float(mapped[key, k][metric])
                for metric in ("ndcg", "recall")
                for k in (20, 100, 500)
            ]
            assert all(0 <= x <= 1 for x in cols)
            values.append(
                {
                    "key": key,
                    "name": name,
                    "group": group,
                    "mb": int(r["payload"]) / 1e6,
                    "temp": int(prices[key][attrs[1]]) / 1e3,
                    "p50": float(r["median_us"]),
                    "p95": float(r["p95_us"]),
                    "score": cols,
                }
            )
        values.extend(spatial(task, root))
        assert len(values) == len({row["key"] for row in values})
        cases.append({"key": task, "title": label, "people": n, "note": note, "models": values})
    return cases


def main():
    data = export()
    template = (BASE / "explorer.template.html").read_text()
    assert template.count("DATA_PLACEHOLDER") == 1
    source = template.replace(
        "DATA_PLACEHOLDER",
        json.dumps(data, ensure_ascii=False, separators=(",", ":"), allow_nan=False),
    )
    (BASE / "explorer.html").write_text(source)
    print([(r["key"], len(r["models"])) for r in data])


if __name__ == "__main__":
    main()
