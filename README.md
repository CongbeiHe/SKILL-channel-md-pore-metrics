# channel-md-pore-metrics

从膜通道 / 载体蛋白的分子动力学轨迹出发，逐（孔 × 帧）计算**五个通道指标**，并自动产出统计检验、出版级图件、Excel 工作簿与中文评估报告的可复用 Skill。

- **类型**：用户级 WorkBuddy Skill（`agent_created: true`）
- **位置**：`~/.workbuddy/skills/channel-md-pore-metrics/`
- **验证体系**：TMEM163 40 ns，Ni²⁺ 体系 vs 0.3 M NaCl 对照（各 404 帧 × 2 孔）
- **最后更新**：2026-12-13

> `SKILL.md` 是给 Agent 读的触发与流程说明；本文件是给人读的概览与快速上手。**每个指标的方法学以 `references/methodology.md` 为唯一权威**，修改任何计算前先读它。

---

## 1. 它能做什么 / 不能做什么

**能**：把一对（或多套）`.xtc` + `.gro` + MOLE 通道输出，转成下面五个可比较的指标；自动做时间自相关校正的显著性检验、交叉验证、出图和写报告；换一套体系只需改 `config.json`。

**不能**：不计算 PMF / 伞形采样自由能、电导、离子选择性、跨膜通量事件，也不做同源建模或结构预测。所有结论上限是**几何 + 孔壁化学层面的通透允许性与条件相关性**，不得表述为"已证明转运某离子"。

---

## 2. 五个指标速览

统一统计单位是**孔-帧**（每条共识路径 × 每帧一条记录）。设 `R(s)` 为沿共识路径在局部法平面上的最大空球半径，`z` 相对膜中心，`core = |z| ≤ 12 Å`，`vest = 12 < |z| ≤ 24 Å`，`bn_lin` 为瓶颈层（`z_bottleneck ± 2 Å`）衬里残基集合。

| # | 指标 | 定义 / 公式 | 统计口径 |
|---|---|---|---|
| M1 | 疏水门比例 | `gate = 1[hy_bn > 0.5 AND pol_bn < 10]`；比例 = 门态孔-帧 / 全部孔-帧 | Fisher 精确（2×2）+ 分块 bootstrap |
| M2 | 瓶颈 Hydropathy | `hy_bn = mean_{r∈bn_lin} SC['Hydropathy'][resname(r)]`，`SC` 为 MOLE Layer 最小二乘反演标度 | Mann-Whitney U + 分块 bootstrap |
| M3 | 前庭最大半径 | `max_{s∈vest} R(s)` | 瞬时 PDB 口径：配对精确符号置换；否则全轨迹分块 bootstrap |
| M4 | 瓶颈半径 | `min_{s∈core} R(s)` | 同 M3 |
| M5 | 酸性/His 衬里比例 | `#{r∈bn_lin : r ∈ ASP/GLU/HIS/HSD/HSE/HSP} / |bn_lin|` | Mann-Whitney U + 分块 bootstrap |

共用的核心算法：

```
clearance(q) = min_{i ∈ NN12(q)} ( |q − r_i| − vdW_i )      # cKDTree 12 近邻
R(s)         = max_{q ∈ 局部法平面(s)} clearance(q)          # clearance > 5.5 Å 判为逃逸体相，置 0
lining       = { residue(r) : ∃ 重原子 i∈r, |x_i − best(s)| < R(s) + 3.5 Å }
```

五项指标方法学的**定义 → 公式 → 输入 → 参数与默认值 → 输出列 → 统计口径 → 含义与坑**逐项写在 `references/methodology.md` §2；共用底座在 §1，参数总表在 §9。

---

## 3. 快速开始

环境要求：`MDAnalysis`、`numpy`、`scipy`、`pandas`、`matplotlib`、`openpyxl`。本机可直接用：

```bash
PY=/Users/hecongbei/Desktop/通道蛋白/astronaut_proteomic/.venv/bin/python   # MDAnalysis 2.11.0
SK=~/.workbuddy/skills/channel-md-pore-metrics
$PY -c "import MDAnalysis, scipy, matplotlib, openpyxl"                    # 先确认依赖
```

系统 python 未装这些包，不要用。所有路径一律写绝对路径。

### Step 1 — 配置并预检

```bash
cp "$SK/assets/config.example.json" /abs/path/my_config.json   # 按 references/config.md 修改
"$PY" "$SK/scripts/validate_inputs.py" /abs/path/my_config.json
```

预检会验证 gro↔xtc 原子顺序（首帧 RMSD、CA 间距）、MOLE XML 存在性、标度反演 R²、共识孔中心与路径，并报告 xtc 时间戳是否重复。**FAIL 时不要继续**。

### Step 2 — 全轨迹五指标

```bash
"$PY" "$SK/scripts/run_pore_metrics.py" /abs/path/my_config.json --prefix traj --axis
# 快速回归：追加 --max-frames 3
```

### Step 3（可选）— 仅用瞬时 PDB 采几何

仅在需要"几何孔径只取 0/10/20/30/40 ns 瞬时构象"时运行：

```bash
"$PY" "$SK/scripts/instant_pdb_metrics.py" /abs/path/my_config.json --prefix pdb
```

化学/门控三项仍来自全轨迹。帧定位按真实 `ts.time` 搜索，**绝不用 `frame = t/dt`**（xtc 时间戳可能重复）。

### Step 4 — 统计、图、Excel、报告

```bash
"$PY" "$SK/scripts/report_pore_metrics.py" /abs/path/my_config.json --prefix traj --instant-prefix pdb
```

脚本自动检测瞬时几何 CSV：有则几何走 5 快照 + 精确配对置换，化学仍走 808 孔-帧 + 20 块 bootstrap；没有则全部回退到全轨迹口径。

### 一句话复现 TMEM163

`assets/config.example.json` 本身就是可用的 TMEM163 40 ns 配置，复制后只改 `output_dir` 即可跑通全流程；预期数值见 §7。

---

## 4. 输入契约

| 输入 | 作用 | 缺失后果 |
|---|---|---|
| `.gro`（每体系一份，匹配首帧） | 原子名、残基名、resid、蛋白原子数、CA 参考构象 | 无法建立共同参考系 |
| `.xtc`（每体系一份） | 逐帧坐标 | 无轨迹可算 |
| `topol.top` / `.tpr` / `index.ndx`（建议） | 确认离子身份、数量、浓度、原子顺序 | 离子距离类辅助量不可算 |
| MOLE `xml\tunnels.xml`（每体系一份） | 孔中心、共识路径、物性标度反演训练数据 | 无法生成路径与 Hydropathy/Polarity 标度 |
| `mole_channels_*` 目录集合 | 全部 Layer 用于最小二乘反演（≥50 Layer） | 标度 R² 不可靠 |

**只有 `.xtc` 不够**：xtc 只存坐标，没有原子名/残基名，无法区分 ASP 与 LEU，也算不了 Hydropathy 与酸性/His 衬里。

新体系必须重新测定 `n_protein_atoms`、`membrane_center_A`、`n_pores`、`systems[].ion_start` 等，详见 `references/config.md`。`probe.*` 与 `scales.*` 可调但不建议随意改；**跨条件比较时两体系必须共用同一套参数与同一组共识路径**。

---

## 5. 目录结构与输出

```
channel-md-pore-metrics/
├── SKILL.md                     Agent 触发条件与四阶段流程
├── README.md                    本文件
├── assets/config.example.json   TMEM163 40 ns 可用配置
├── references/
│   ├── methodology.md           五指标方法学（权威）+ 参数总表 + 陷阱 + 回归基准
│   └── config.md                新体系配置契约
└── scripts/
    ├── pore_core.py             参数化核心库；metric_row() 集中五个指标定义
    ├── validate_inputs.py       Stage 1 预检
    ├── run_pore_metrics.py      Stage 2 全轨迹五指标（--axis 出固定 Z 轴对照）
    ├── instant_pdb_metrics.py   Stage 3 瞬时 PDB 几何
    └── report_pore_metrics.py   Stage 4 统计 / 图 / Excel / 中文报告
```

产物写到 `config.output_dir`：

| 文件 | 内容 |
|---|---|
| `<prefix>_channel_metrics.csv` | 逐孔-帧五指标 + 辅助量 + 瓶颈残基列表 |
| `<prefix>_profiles.npz` / `_meta.json` | 半径剖面与本次运行的完整参数留痕 |
| `<prefix>_channel_metrics_axis.csv` | 固定 Z 轴方法敏感性对照（`--axis`） |
| `<prefix>_channel_metrics_EN.png/.pdf` | 五项指标时间轨迹 + 平均半径剖面（六面板） |
| `pore_metrics_distributions_EN.png/.pdf` | 五项指标分布 + 检验（五面板，无前缀） |
| `<prefix>_通道指标评估.xlsx` | 9 sheet：方法、逐帧、汇总、检验、分块均值、剖面、标度、体系组成等 |
| `<prefix>_通道指标评估报告.md` | 中文评估报告 |
| `instant_pdb/*.pdb` + `pdb_instant_*.csv/.npz/.json` | 瞬时构象及其几何（Stage 3） |

图件规范：Arial、图内一律英文标签、300 dpi、PNG+PDF 成对、`pdf.fonttype=42`；配色 `#B96263`（条件 A）/ `#0B5C79`（条件 B）。

---

## 6. 六个关键设计决策

1. **单一参考系**：所有帧用 CA Kabsch 对齐到同一 `.gro`，孔中心与路径只定义一次。
2. **跨条件共用的共识弯曲路径**：每个孔取最垂直、最宽的 MOLE 隧道按弧长重采样 100 点后跨体系平均，避免"每条件挑不同隧道"的路径选择偏倚。
3. **MOLE 一致的相对标度**：从全部匹配 `Layer(Residues, Properties)` 反演每残基 Hydropathy/Polarity（`lstsq`），须报 R²。TMEM163 案例 9442 Layer，R² = 0.965 / 0.947。
4. **衬里半径 `R + 3.5 Å`、瓶颈层 `±2 Å`** 驱动全部化学指标，是最敏感的参数，跨研究须固定并写入 `01_方法与参数`。
5. **统计跟随采样设计**：全轨迹 → 20 块分块 bootstrap（5000 次）；5 个瞬时 PDB → 配对精确符号置换（2¹⁰=1024 枚举）；2×2 门计数 → Fisher。
6. **瞬时 PDB 几何是独立的采样口径**，不是化学指标的重新推导。

**报告一律使用校正后的 p 值**：孔-帧是伪重复，朴素 Mann-Whitney p 会被严重压低（TMEM163 案例中 `7.4e-61 → 0.0002`）。

---

## 7. 回归基准（TMEM163 40 ns）

用示例配置跑完整流程，应与下列已发表数值一致（允许探针实现细节带来 ±0.02 Å 级差异）：

| 指标 | Ni | NaCl | 校正 p |
|---|---|---|---|
| 疏水门比例 | 54.2% (438/808) | 65.0% (525/808) | Fisher 1.3e-5 / 分块 0.008 |
| 瓶颈 Hydropathy | 0.648 | 0.768 | 分块 0.001 |
| 前庭最大半径 [5 PDB] | 3.914 Å | 4.137 Å | 精确置换 0.465 |
| 瓶颈半径 [5 PDB] | 1.217 Å | 1.289 Å | 精确置换 0.600 |
| 酸性/His 衬里比例 | 13.3% | 8.7% | 分块 0.0002 |

其他核对点：共识孔中心 `(48.40, 36.47)` / `(26.02, 47.19)`；Hydropathy R² = 0.965；MOLE 40 ns 瓶颈 Ni 0.77–1.33 Å、Profile 最大 4.67 Å；Ni²⁺ ≈ 0.092 M、Na⁺ ≈ 0.186 M、Cl⁻ ≈ 0.202 M。

Skill 封装时的回归测试：前 3 帧 × 2 体系 × 2 孔的五指标与既有 `traj40ns_channel_metrics.csv` **逐值完全一致（max|diff| = 0）**，瓶颈残基字符串一致。

**核心结论口径**：几何无体系差异，差异在孔壁化学与门控 —— "同一窄孔，在 Ni 条件下更频繁地处于可配位构象"（化学门控），不是"Ni²⁺ 把孔撑开成水相通道"。Ni²⁺ 裸半径 0.69 Å、水合外缘 ≈3.46 Å、水合自由能 −1979.87 kJ/mol，瓶颈 1.2–1.4 Å 意味着必须部分脱水并由 Asp/Glu/His 配位接力补偿。

---

## 8. 九个已知陷阱

1. **时间戳重复**：xtc 可能同时出现 dt=0 与 100 ps；按索引取 0/100/200/300/400 实为 0/10/19.9/29.8/39.7 ns，正确帧是 0/100/201/302/403。
2. **独立建模的假对照**：两套 CHARMM-GUI 体系各自平衡时 0 ns 就差 1.896 Å，差异随时间扩大；体系差异不能直接归因于离子，需同初始构象仅替换离子 + 多副本平衡才能谈因果。
3. **路径依赖**：固定 Z 轴探针的疏水门方向与弯曲路径相反（Ni 66.2% vs NaCl 48.0%），因为它落在螺旋间/界面空隙。**以弯曲路径为主结论**，判定依据是瓶颈残基是否包含已知功能位点（ASP128、SER131、ASN225、PHE224；D124/D128 为文献已知金属结合基序）。
4. **标度相对性**：Hydropathy 是反演的相对系数，换数据集须重拟合并报 R²。
5. **`cap_A` 与逃逸**：太大把体相空隙当超大前庭，太小把真实宽前庭置 0；默认 5.5 Å。
6. **衬里半径敏感**：`R + 3.5 Å` 决定进入 Hydropathy / 酸性-His 均值的残基集合。
7. **伪重复**：见 §6，朴素 p 不可用。
8. **离子占用 ≠ 通量**：`离子到孔轴最小距离_A` 只是辅助量（TMEM163 均值 8.78 Å）。
9. **中文缺字 / 字体**：图内只用英文标签，中文仅出现在 Markdown 与 Excel 报告。

完整说明见 `references/methodology.md` §5–§7。

---

## 9. 方法来源与致谢

- 通道解析与物性标度：MOLE 2.5（`xml\tunnels.xml` 的 `Tunnel/Profile/Node` 与 `Tunnel/Layers/Layer`）
- 轨迹读取与选择：MDAnalysis 2.11.0；空间查询与统计：SciPy `cKDTree` / `stats`
- Ni²⁺ 水合参数与配位化学：JCTC 2018, 14:255–273；Irving–Williams 序列
- TMEM163 金属结合与 D124/D128 必需性：PMID 21668449、PMID 27917477
- 基准数据与方法源自本工作区 `traj_channel_analysis2.py`、`traj_channel_geometry_pdb.py`、`traj_channel_report.py` 及既有 MOLE 报告

---

## 10. 使用与维护

- 分发包：`~/.workbuddy/skills/channel-md-pore-metrics.zip`，可用 `package_skill.py` 重新生成；改动目录内容后请重新打包并跑 `quick_validate.py`。
- 换体系时不要改 `scripts/pore_core.py` 的默认值，改 `config.json`（`meta.json` 会自动留痕）；确需改算法，同步更新 `references/methodology.md` 与 `SKILL.md` 的设计决策。
- 结果解读遵循 `SKILL.md` §"Step 5" 的边界：不宣称转运、电导、选择性或自由能能垒；独立建模体系只做条件相关性表述。
