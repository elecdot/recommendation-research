# 独立签到数据的来源与核查

2026-12-12 从两个研究团队的公开发布页直接下载，未使用镜像、个人账号或社交关系文件。追溯到仓库基线 `a4b2fb7`，`agents/`、`experiments/`、`docs/`、`handoff/` 和 `artifacts/README.md` 的历史中查无 Foursquare、Brightkite 记录。两套签到来自不同平台，均未复用 Yelp、Gowalla 的评测文件。无法排除同一自然人或实体地点跨平台出现。此处只核查原档，不划分留出样本或计算推荐指标。

## 采集与使用边界

- **Foursquare** 取 [Dingqi Yang 发布页第 3 节](https://sites.google.com/site/yangdingqi/home/foursquare-dataset) 的 [TIST2015 原档](https://drive.google.com/file/d/0BwrgZ-IdrTotZ0U0ZER2ejI3VVk/view?usp=sharing&resourcekey=0-rlHp_JcRyFAxN7v5OAGldw)。按[作者说明](https://drive.google.com/file/d/0BwrgZ-IdrTotamw5endPNTZCanc/view?usp=sharing&resourcekey=0-vkl6BvZzCAEyMvaGSKU3ZQ)引用 Yang、Zhang、Qu 的 [Participatory Cultural Mapping](https://exascale.info/assets/pdf/yang2016tist.pdf) 和 Yang、Zhang、Chen、Qu 的 [NationTelescope](https://doi.org/10.1016/j.jnca.2015.05.010)。前者 §4、§7.1 说明采集的是公开分享到 Twitter 的签到，过滤异常移动、类别无法解析的地点和低活跃用户，再按签到量筛选 415 城。原始发布已按整段时期选样，时间切分仍受此限制。同站第 5 节覆盖期重叠，[Semantic Trails 2013](https://arxiv.org/pdf/1812.04367#page=5) 直接派生于此，都不能计作独立复验。
- **Brightkite** 取 [Stanford SNAP 发布页](https://snap.stanford.edu/data/loc-Brightkite.html) 的签到文件。Cho、Myers、Leskovec 的 [Friendship and Mobility §2](https://cs.stanford.edu/people/jure/pubs/mobile-kdd11.pdf#page=2) 分别采集 Brightkite 和 Gowalla 的公开签到。网页上 58,228 是社交网络节点数，不能直接当作有签到的用户数。按 [SNAP 引用说明](https://snap.stanford.edu/citing.html) 同时注明 Leskovec、Krevl 的 *SNAP Datasets*（2014）。

两处均由研究团队提供无需登录的下载入口和使用数据发表研究的引用说明，未见单列的原始数据再分发许可。仅在本地作研究分析，分享汇总量、哈希和复现命令，不转载轨迹或关联身份。签到受出行、公开分享和重复访问选择影响，缺失签到不能解释为已曝光后拒绝。

## 复现下载与解压

从仓库根目录运行。Foursquare ZIP 为 775,746,915 字节，Brightkite GZIP 为 59,986,698 字节。响应头的 `Last-Modified` 分别为 2019-11-13 和 2011-07-26（UTC），文件版本以 SHA-256 为准。流式解压到标准输出，只保留原档。

```bash
set -euo pipefail
mkdir -p artifacts/ease-market-granularity/sources
cd artifacts/ease-market-granularity/sources
curl --fail --location --show-error --silent --retry 3 --max-time 900 --output dataset_TIST2015.zip \
  'https://drive.usercontent.google.com/download?id=0BwrgZ-IdrTotZ0U0ZER2ejI3VVk&resourcekey=0-rlHp_JcRyFAxN7v5OAGldw&export=download&confirm=t'
curl --fail --location --show-error --silent --retry 3 --max-time 900 --output loc-brightkite_totalCheckins.txt.gz \
  'https://snap.stanford.edu/data/loc-brightkite_totalCheckins.txt.gz'
sha256sum --check <<'SHA256'
a2b2a0495aa9db369bc0cd596dddd412f36640b08bae5b3166402133cab4767b  dataset_TIST2015.zip
7e35e86b74b5bc80043b7506984b054f16d2553a18e10a5f3ae121cdb0bd8361  loc-brightkite_totalCheckins.txt.gz
SHA256
for name in Checkins POIs Cities; do
  unzip -p dataset_TIST2015.zip "dataset_TIST2015_${name}.txt" | sha256sum
done
gzip -dc loc-brightkite_totalCheckins.txt.gz | sha256sum
```

| 解压后的文件 | SHA-256 |
| --- | --- |
| `dataset_TIST2015_Checkins.txt` | `65c2c9e630c2ee1f004baab86c98a2f559077c1a450481c8a7aa607398b1c81b` |
| `dataset_TIST2015_POIs.txt` | `c0919a85a4e945bc3884f95880511ecc2acf51fb4a31f3d26c7c47d233855d03` |
| `dataset_TIST2015_Cities.txt` | `d47e3f72c102434af4dd91efb537ba04ad8ff8aedaebadadfc784ce7e693b6ad` |
| `loc-brightkite_totalCheckins.txt` | `b51086d6a5a0099820c5eb096124298931cf6e92f6df2297c2aa21394f59bf7a` |

## 本地原档核查

无表头，按制表符分列。签到按记录计数，末行无换行也计入。用户、地点和二元组按完整 ID 去重。整行重复指所有字段完全相同，从第二次出现起计数。下表覆盖整个采集期，训练期的热度与市场计数应在训练数据上另算。

| 范围 | 签到行 | 用户 | 地点 | 用户与地点组合 | UTC 日期 |
| --- | ---: | ---: | ---: | ---: | --- |
| Foursquare 规范 UTC | 33,263,631 | 266,909 | 3,680,126 | 15,074,341 | 2012-04-03 至 2013-09-16 |
| Brightkite 有效坐标且字段完整 | 4,491,035 | 50,686 | 772,783 | 1,072,748 | 2008-03-21 至 2010-10-18 |

**Foursquare** 的 `Checkins` 依次为匿名用户、地点 ID、UTC、与 UTC 的偏移分钟。`POIs` 为地点 ID、纬度、经度、类别名、国家代码。压缩包内说明误写 7 列，逐行实测与作者单发的说明均为 5 列。3,680,126 个地点 ID 唯一，坐标均在有效范围内且不为 `(0,0)`，类别名有 429 种。

发布页与包内说明报 33,278,683 次，[作者论文表 I](https://exascale.info/assets/pdf/yang2016tist.pdf#page=14) 报 33,263,233 次。实测 33,263,633 行，四列均非空，地点均能匹配。仅两行 UTC 异常，均为 20 字节 ASCII，形如 `Wed Mar ## ##:######` 或 `Mon` 紧接 17 位数字（`#` 表示一位数字）。四列边界仍完整，时区偏移仍为独立整数，时间字段首尾未拼接本行完整用户或地点 ID。两者均非纯数字时间戳，不能把末四位当年份，也无依据补齐时间。去掉两行后少 1 个用户地点组合，用户、地点数不变，总行数与 [Monti 等表 2](https://arxiv.org/pdf/1812.04367#page=5) 一致。

其余记录按 `%a %b %d %H:%M:%S +0000 %Y` 校验英文星期、日期和时刻均通过，独立的偏移列有 32 种整数值（−720 到 +780 分钟）。有效行中 10,329 条为整行重复。保持原文件次序，相邻行有 138,076 次 UTC 倒序，按用户分别检查相邻记录仍有 33,256 次倒序，不能按行号截断。按不同用户计，至少 5 人签到的地点有 493,619 个，至少 10 人的有 226,615 个。

`Cities` 为城市名、中心纬度、中心经度、国家代码、国家名、城市类型。城市表实测 415 行、77 个国家代码，覆盖地点表全部国码。`San Jose` 在美国和哥斯达黎加各有一行，国家代码与城市名组合唯一。原档没有地点到城市的键，按城市中心或网格定义的市场是研究近似，边境和连片都市区可能错分。

**Brightkite** 依次为用户、UTC、纬度、经度、地点 ID。原档 4,747,287 行，其中 6 行只有用户 ID，256,137 行坐标为 `(0,0)`，109 行经纬度越界（纬度绝对值大于 90° 或经度绝对值大于 180°）。三者排除后与网页的 4,491,143 次仍相差 108 次，88 条有效记录早于网页所列 2008 年 4 月。有效行中 39,956 条为整行重复。地点 ID 长 27–61 字节，1 个 ID 对应两组有效坐标，另有多个 ID 共用坐标。地点身份不能用截短的 ID 或坐标替代。按不同用户计，至少 5 人签到的地点仅 15,651 个，至少 10 人的有 5,048 个。
