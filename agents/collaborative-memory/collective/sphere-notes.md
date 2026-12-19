# 球面编码论文的核查记录

2026-12-19 · [英文论文](sphere.pdf) · [源文件](sphere.tex)综合了[初稿](brackets.md)、[第一轮复核](bracket-review.md)和[第二轮复核](geometry-check.md)。三份文件的 SHA-256 前十二位依次为 `386e05224737`、`227fcd1bed14` 和 `a96c53c4f02a`。

## 版本和归属

- [ITCS 2022 会议版第 59:5–6 页](https://drops.dagstuhl.de/storage/00lipics/lipics-vol215-itcs2022/LIPIcs.ITCS.2022.59/LIPIcs.ITCS.2022.59.pdf#page=5)明确讨论固定容差、维数增长，并给出指数常数小于 7.03。正文第 5 节按其定理 3、推论 5 和 6 的口径核对包含、端点数和归一化。对 [v1 第 18 页](https://arxiv.org/pdf/2111.10048v1#page=18)的中间估计，反例仅需检验门槛及重度均为二分之一的 Mnet。
- [arXiv 版本史](https://arxiv.org/abs/2111.10048)仅列 v1。[Ghosh 的发表表](https://sites.google.com/site/homepagearijitghosh/papersbyyear)第 24 项记载期刊接收。按标题、作者、Cambridge 期刊站、修订和勘误检索，未取得可核对的期刊正文。公开报告前应再查。对 [Haghifam 等 v1 第 29–30 页](https://arxiv.org/pdf/2611.03599v1#page=29)的影响限于一般点集的工具及其四分之三缩减条件，未判定特定协议的最终界。
- 早期笔记通过 O’Neill 的定理 1.1 转引经典重排。[该预印本 v2 已于 2024 年撤稿](https://arxiv.org/abs/1810.06813)，作者说明错误涉及推出其加强定理 1.2 的步骤。本稿只用 Baernstein–Taylor 的经典结论。已核对 [Burchard–Hajaiej 定理 2](https://arxiv.org/pdf/math/0506336#page=4)及 [Hack–Pivovarov 命题 3.1 的证明](https://arxiv.org/pdf/1910.11654#page=9)，并在附录直接证明所需版本。未能用检索工具读取 1976 年原版全文。
- [CapCover 定理 IV.10](https://arxiv.org/pdf/2611.20132v1#page=7)已给出连续单侧公式。[Zhang–Chaudhuri 长版第 7、22 页](https://arxiv.org/pdf/1407.2657v2#page=7)定义逐假设错误约束下优化拒答的局部问题。[Böröczky–Wintsche 的出版摘要](https://link.springer.com/chapter/10.1007/978-3-642-55566-4_10)和 [Naszódi 定理 2.2](https://arxiv.org/pdf/1404.1691v4#page=3)已给出球冠覆盖密度阶。以上各点在正文就地归功。稿件没有首创声明。

## 数学与复验

正文第 1 节说明，共享正交旋转使随机平均与逐法线模型等价。第 3 节保留平均冠半径的完整下界，也给出跳过全局支撑引理的短证。把消息区域的质量倒数 $q$ 换成 $\max\{q,1/F(\pi/4)\}$ 后，利用小冠面积比不超过 $(4\tau/\pi)^{p/2}\le1/64$，结合改进后的上界，编码长度的上下界仍相差至多五位。初稿保守写作六位。[最后一轮审阅](sphere-referee.md)给出了收紧办法，现稿采用 $11.152/(1/e-1/64)<32$，并区分两个重度参数的定义。审阅中另有四位的设想，没有作为主张。

基准仓库 `e76a3f4`，上述手稿及下列脚本按文件散列识别。根项目 `uv.lock` 的 SHA-256 前十二位为 `fbc425c3b208`，Python 3.12.16、NumPy 2.5.5、SciPy 1.18.1。脚本只使用合成参数，无外部样本、训练或切分。从仓库根目录运行

```sh
ulimit -v 2097152
export UV_CACHE_DIR=/tmp/lightgcn-uv-cache OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
taskset -c 3 uv run --locked --offline python -W error agents/collaborative-memory/collective/geometry_check.py
taskset -c 3 uv run --locked --offline python -W error agents/collaborative-memory/collective/verify-bracket-review.py
taskset -c 3 uv run --locked --offline python -W error agents/collaborative-memory/collective/capacity.py > /tmp/cm-capacity.csv
cmp agents/collaborative-memory/collective/capacity.csv /tmp/cm-capacity.csv
cd agents/collaborative-memory/collective
taskset -c 3 latexmk -pdf -halt-on-error -outdir=/tmp/cm-collective sphere.tex
```

两脚本均通过。[geometry_check.py](geometry_check.py) `4cfe9aaeaa27` 核对 3,024 次支撑面比较，最大正超出量 $1.908\times10^{-17}$，60 套编码中 $MF(\tau)$ 最大约 5.729073。[verify-bracket-review.py](verify-bracket-review.py) `2497d32f9615` 核对 294 组积分、2,016 次投影尾界及 108 套分层编码，最大公共损失系数均值约 0.9996074。浮点结果用于排查推导错误。一般性和取整保证由解析证明给出。

[数值示例](capacity.csv)按 [capacity.py](capacity.py) 的 24 组输入计算。均匀球面、维数 128 和允许共享随机性时，容许 1% 错答且从不拒答的估计区间为 638–643 位。将相同的 1% 全部用于拒答并禁止错答，区间变成 1,251–1,255 位。数字由数值积分求得，未做严格区间算术。解析保证是论文中的全参数五位差距。
