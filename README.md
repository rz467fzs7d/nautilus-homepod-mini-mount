# Nautilus HomePod mini Mount

[![STL continuity](https://github.com/rz467fzs7d/nautilus-homepod-mini-mount/actions/workflows/verify.yml/badge.svg)](https://github.com/rz467fzs7d/nautilus-homepod-mini-mount/actions/workflows/verify.yml)

A one-piece HomePod mini cradle for custom mounts and bases. The IKEA SYMFONISK stand is one optional application. Independent design, not affiliated with Apple or IKEA.

## 通用一体版 · Unmounted

![Unmounted v46.2: side, front and back](docs/unmounted-v46.2.png)

[下载通用 STL](https://github.com/rz467fzs7d/nautilus-homepod-mini-mount/releases/latest/download/Nautilus-unmounted.stl) · [剖面检查](docs/Nautilus-unmounted.png)

默认版为一个封闭网格，无底座、挂钩、立柱孔、定位销或可拆后盖。保留波浪卡口、下托和完整的 43 mm 圆托，线材从圆托下方直通背面。它是二次设计的母体，不是能直接放稳的桌面底座。适配其他支架或独立底座时，建议从此版本开始。

## 宜家立柱版 · SYMFONISK

![SYMFONISK v46.2: side, front and back](docs/symfonisk-v46.2.png)

[下载 SYMFONISK STL](https://github.com/rz467fzs7d/nautilus-homepod-mini-mount/releases/latest/download/Nautilus-symfonisk.stl) · [剖面检查](docs/Nautilus-symfonisk.png)

适配本项目使用的 IKEA SYMFONISK 书架音响立柱。保留隐藏式挂钩、立柱孔、可拆后盖和绕柱走线。两个零件在同一个 STL 内。请先核对自己的立柱规格。

## 构建与适配 · Build

Python 3.12，单位 mm。仓库根目录执行：

```sh
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m unittest -v
python model.py                         # 默认：无安装结构
python model.py --variant symfonisk     # 仅立柱版
python model.py --variant all           # 两版一起构建
python -m unittest -v check_variants    # 双版本结构回归
# 可选：从两个构建产物重新渲染 README 三视图
python -m pip install vtk
python render.py v46.2
```

- [model.py](model.py) 的通用输入是带下托、未经立柱切割的 [unmounted.stl](assets/unmounted.stl)。宜家分支从已加工的 [S37 网格](assets/base.stl) 起步。两者共用肩部、窗口、圆托、10 mm 内缩和外形修顺，避免将拆分缝或挂钩引入通用版。输入网格已包含螺旋造型，不是从零生成螺旋的参数化源码。
- [fair.py](fair.py) 加密和修顺外肩。[continuity.py](continuity.py) 从最终 STL 重新采样，输出同名 PNG 和 JSON。产物在 `build/Nautilus-{unmounted,symfonisk}.*`。可用 `python continuity.py build/Nautilus-unmounted.stl` 独立检查。
- 新适配件：以生成的通用 STL 为输入，+Y 面向听者，+Z 向上，圆托轴线 X=68.333、Z=124.382。保留 X=68.333、Z=94 处沿 Y 的 17 × 9 mm 插头净空。接口尺寸和承重需自行实测。检查脚本假定原坐标和排版，并非任意支架的通用检测器。
- 仅重建历史对照件：`python model.py --baseline`，再运行 `python continuity.py build/S45.stl` 应失败。

## 弧度连续性 · Continuity gate

v46.2 修顺开窗上肩的横向凹陷和顶部反弯。下图左为 v46.1，右为 v46.2，均由实际通用版 STL 正投影渲染。

![v46.1 left and v46.2 right](docs/rim-compare-v46.2.png)

| 最差值 | 通用 | SYMFONISK | 上限 |
|---|---:|---:|---:|
| 高度差 mm | 0.0285 | 0.0322 | 0.15 |
| 切线夹角 ° | 0.996 | 1.355 | 2 |
| 纵剖面相邻 1 mm 弦转角 ° | 2.530 | 2.782 | 3 |
| 纵剖面 1 mm 间隔曲率变化 mm⁻¹ | 0.02343 | 0.02453 | 0.025 |
| 正侧视外轮廓转角 ° | 0.803 | 1.310 | 3 |
| 横向最大有符号转角 ° | -0.468 | -0.586 | 0 |
| 上沿相邻两段升高量的最大增量 mm | 0.0097 | 0.0200 | 0.025 |

横向检查覆盖左右距中心 22…35 mm、Y=80…94 mm，每 0.5 mm 采样，向外相邻两段 2 mm 弦的转角为正即判为内凹。上沿在 Y=76…108 mm 按 2 mm 分段检查升高量，限制先变平再拱起的幅度。v46.1 通用版横向最大反转 17.89°，上沿增量 0.0407 mm，未通过新增检查。

![Unmounted continuity check](docs/Nautilus-unmounted.png)

以圆托中心为基准，在左右各 14 至 26 mm 处每 1 mm 取纵剖面，沿 Y=30…100 mm 每 0.25 mm 取最上层交点。立柱版先装回后盖，通用版在相同参考面上测量。另以三角面边与各采样平面的最高交点检查正侧视外轮廓（Y=80…157 mm，不含末端圆头），以及 ±3°、±5° 开窗区投影（Y=80…114 mm），任一视角转角超过 3° 即失败。旧版在 Y=98 mm 处的正侧视转角为 23.48°。第四张图中的竖虚线标出旧版凹口位置。

前三张图的竖虚线是参考面。接缝两侧 0.6…4.6 mm 分别拟合二次曲线，向分界线外推高度与切线。转角使用未经平滑的相邻 1 mm 弦；曲率使用 11 点二次局部拟合后的方向变化估计。任一剖面超限即以非零状态退出，PNG 和 JSON 给出结果。红色表示失败，蓝绿色表示通过。

这是顶部及肩部的离散回归检查，不是全曲面 G2 证明。阈值是本项目的设计标准，不是制造公差。更改尺寸或摆盘坐标时也要核对检测区和装配变换。


## 打印与许可

两个版本都是数字样件，未实打印验证。导入后按自己的机器重新切片，核查卡爪和走线口支撑、立柱配合与承重；不要将几何通过当作安装强度保证。仓库不提供打印机配置或 G-code。

Code: [MIT](LICENSE). Model geometry, meshes and renders: [CC BY-NC 4.0](assets/LICENSE.md). 模型允许署名、非商业分享和改作，修改时请注明。
