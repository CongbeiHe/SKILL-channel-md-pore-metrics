# 为新体系适配 config.json

复制 `assets/config.example.json`，逐项改成新体系的值。所有相对路径按配置文件
所在目录解析；建议一律写绝对路径。

## 必须重新测定的量

| 字段 | 怎么确定 |
|---|---|
| `reference.n_protein_atoms` | `step6.6_equilibration.gro` 中蛋白段原子数（CHARMM-GUI 顺序：蛋白 → 脂质 → 离子 → 水）。用 `grep/awk` 按 resname 数到第一个脂质前；也等于 `topol.top` 里蛋白所属 `[ molecules ]` 对应 `.itp` 的原子总数。TMEM163 = 6308（PROA+PROB，400 残基）。 |
| `reference.membrane_center_A` | POPC/P 原子 z 坐标双叶峰位的中点；或用 `gmx density` / 磷酸密度中位。TMEM163 = 54.0 Å。 |
| `reference.gro` | 一般取第一个体系的 `step6.6_equilibration.gro`（或任一匹配首帧的 gro），只作 CA 参考构象。 |
| `systems[].gro` / `.xtc` | 必须与该体系 xtc 原子顺序完全一致；`validate_inputs.py` 会用首帧 RMSD 与 CA 间距验证。 |
| `systems[].mole_dir` | 该体系 MOLE 输出目录，内含 `xml\tunnels.xml`（注意文件名里的反斜杠是 MOLE 的字面文件名）。 |
| `mole.root` / `glob` | 覆盖所有 `mole_channels_*` 目录，用于物性标度反演（≥50 个 Layer）。 |
| `scales.n_pores` | 功能单位的孔数；同源二聚体通常 2。若蛋白是单体单孔，设 1。 |
| `reference.n_chains` | 蛋白链数，仅用于给 `瓶颈残基` 列表加 A/B 链标识以便与既有报告核对；默认 1（不加标识）。 |
| `systems[].ion_start` / `n_ion` | `ion_start` = 目标离子在全局原子顺序中的 0-based 起始索引；由 `n_protein_atoms + n_lipids×atoms_per_lipid + 前面其他离子数` 推得。TMEM163 Ni 体系：6308 + 138×134 + 34(SOD) = 24834，n_ion=34。仅用于"离子到孔轴最小距离"辅助量；不确定就省略，不影响五个指标。 |

## 需要先跑 MOLE

五个指标依赖 MOLE 输出，不是纯 xtc 分析：

1. 对每个体系的代表性快照（去掉水/离子/脂质，或保留蛋白）跑 MOLE 2.5，产出
   `xml\tunnels.xml`，其中需含 `Tunnel/Profile/Node`（X/Y/Z/Radius）与
   `Tunnel/Layers/Layer`（Bottleneck、MinRadius、Properties、Residues）。
2. `mole.dir` 的命名无需固定，但 `mole.glob` 要能匹配到所有用于标度反演的目录。
3. 若 MOLE 用 `Channels2.pptx` 类体系（电压、混合二价离子），注意那是加速条件，
   不能给自由能结论。

## 可调但不建议随意改的方法参数

`probe.*` 与 `scales.*` 的默认值见 `references/methodology.md` §9。改任何一项都会
改变绝对数值，务必在报告的 `01_方法与参数` sheet 里留痕（`meta.json` 会自动记录）。
跨条件比较时**两个体系必须共用同一套参数与同一组共识路径**。

## 采样口径选择

- 需要"几何仅取若干瞬时构象" → 保留 `instant_pdb` 段并运行
  `instant_pdb_metrics.py`；`times_ns` 可任意给，脚本按真实 xtc 时间戳定位帧。
- 不需要 → 删掉 `instant_pdb` 段，只跑 `run_pore_metrics.py`，几何自动回到全轨迹口径。

## 输出目录

`output_dir` 建议每套体系单独一个目录；脚本不会覆盖输入数据，但会覆盖同名的
`<prefix>_*` 输出。用 `--prefix` 区分不同参数设定的重跑。
