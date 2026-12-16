# Nautilus · HomePod mini

[![STL continuity](https://github.com/rz467fzs7d/nautilus-homepod-mini/actions/workflows/verify.yml/badge.svg)](https://github.com/rz467fzs7d/nautilus-homepod-mini/actions/workflows/verify.yml)

An openwork mount for a HomePod mini below an IKEA SYMFONISK bookshelf speaker. Two printable parts, a removable rear cover and a cable exit behind the post. Independent design, not affiliated with Apple or IKEA.

![S45.1 mount, side and three-quarter views](docs/mount.png)

[STL 下载 / Releases](https://github.com/rz467fzs7d/nautilus-homepod-mini/releases) · [构建源码](model.py) · [曲线检查](continuity.py)

## 弧度连续性 / Continuity gate

卡口和圆托向后内收 10 mm 后，S45 的后盖接缝很小，但卡口根部出现局部急弯。S45.1 对肩部外表面加密、修顺，保留 43 mm 完整圆托和圆托下方走线通道。以下数据来自导出后重新加载的 STL，非设计控制点。

| 最差剖面指标 | S45 原版 | S45.1 修顺版 | 通过上限 |
|---|---:|---:|---:|
| 接缝高度差 mm | 0.0252 | 0.0251 | 0.15 |
| 接缝切线夹角 ° | 1.034 | 1.029 | 2 |
| 相邻 1 mm 弦转角 ° | **12.918** | 2.187 | 3 |
| 1 mm 间隔曲率变化 mm⁻¹ | **0.1281** | 0.0225 | 0.025 |

![S45.1 passing sections](docs/S45.1.png)

<details><summary>对照：S45 原版未通过，展开查看红色剖面</summary>

![S45 failing sections](docs/S45.png)

</details>

检查时将后盖移回装配位置。以圆托中心为基准，在左右各 14、16、18、22、26 mm 处取纵剖面，沿 Y=30…95 mm 每 0.25 mm 取最上层交点。虚线是后盖分界。接缝两侧 0.6…4.6 mm 分别拟合二次曲线，向分界线外推高度与切线。转角使用未经平滑的相邻 1 mm 弦；曲率使用 11 点二次局部拟合后的方向变化估计。任一剖面超限即以非零状态退出，PNG 和 JSON 给出结果。红色表示失败，蓝绿色表示通过。

这是顶部及肩部的离散回归检查，不是全曲面 G2 证明。阈值是本项目的设计标准，不是制造公差。更改尺寸或摆盘坐标时也要核对检测区和装配变换。

## Build / 本地构建

Python 3.12，毫米，仓库根目录执行：

```sh
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m unittest -v
python model.py
```

1. 输入为自制 [S37 基础网格](assets/base.stl)，已包含螺旋、挂装结构和夹爪。构建从这个网格开始，不含更早的造型历史或第三方音响模型。
2. `model.py` 重建 S39 肩部、导向销和后盖，S40 窗口内壁，再生成 S45 圆托、线槽及整体内缩。仅需原版时运行 `python model.py --baseline`。
3. `fair.py` 细分肩部外网格并按纵向剖面修顺，生成 `build/S45.1.stl`。两个零件已排在同一 STL 中，未缩放。
4. `continuity.py` 重新读入网格，检查体积、部件数、180 mm 包围盒和上述剖面。结果在 `build/S45.1.png` 与 `build/S45.1.json`。可独立运行 `python continuity.py build/S45.1.stl`。运行 `python continuity.py build/S45.stl` 应失败，是保留的反例。

## 打印与许可

S45.1 是数字样件，未实打印验证。导入后按自己的机器重新切片，核查卡爪和走线口支撑、立柱配合与承重；不要将几何通过当作安装强度保证。仓库不提供打印机配置或 G-code。

Code: [MIT](LICENSE). Model geometry, meshes and renders: [CC BY-NC 4.0](assets/LICENSE.md). 模型允许署名、非商业分享和改作，修改时请注明。
