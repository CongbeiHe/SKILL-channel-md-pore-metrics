---
name: channel-md-pore-metrics
description: Analyse membrane-channel MD trajectories and compute five pore metrics (hydrophobic gate fraction, bottleneck Hydropathy, vestibule max radius, bottleneck radius, acidic/His lining fraction) from xtc/gro plus MOLE tunnel XML, then produce statistics, publication figures, an Excel workbook and a Chinese report. This skill should be used when a user supplies channel/transporter MD trajectories and asks for pore geometry, hydrophobic gating, bottleneck or vestibule radius, lining-residue chemistry, ion-permeation permissibility, or wants to reproduce/extend the TMEM163 40 ns five-metric analysis. Covers Kabsch alignment, MOLE-consensus curved paths, a cKDTree maximum-empty-sphere probe, least-squares inversion of MOLE physicochemical scales, block bootstrap / exact paired permutation statistics, and optional instant-PDB-only geometry. Not for PMF/umbrella sampling, electrophysiology, or free-energy/conductance claims.
agent_created: true
---

# Channel MD Pore Metrics

## Overview

Turn a pair (or more) of membrane-protein MD trajectories into five per-(pore, frame)
metrics that together describe **geometric and pore-wall chemical permissibility** for
ion passage. The workflow was validated on the TMEM163 40 ns Ni²⁺ vs 0.3 M NaCl
system; every constant lives in `config.json` so the same pipeline applies to other
channels. All five metric definitions, formulas, parameters and known traps are in
`references/methodology.md` — **read that file before modifying any computation** and
quote it when explaining results.

## When to Use

Trigger on requests such as:
- "从完整轨迹评估疏水门比例、瓶颈 Hydropathy、前庭最大半径、瓶颈半径、酸性/His 衬里比例"
- "分析这个通道蛋白的 MD 轨迹，算孔径/门控/衬里残基"，"复用 TMEM163 那套五指标方法"
- any `.xtc`/`.gro` + MOLE `tunnels.xml` combination with pore geometry, gate or lining questions

Do not use for PMF / umbrella sampling / conductance, for homology modelling or
structure prediction, or for static single-structure pore tools alone (this pipeline
needs a trajectory and MOLE output).

## Inputs and Environment

Required: matching `.gro` topology per system, `.xtc` trajectory per system, MOLE
`xml\tunnels.xml` per system (and MOLE `mole_channels_*` directories for scale
inversion). See `references/config.md` for how to determine `n_protein_atoms`,
`membrane_center_A`, `ion_start`, `n_pores`, and how to copy
`assets/config.example.json` for a new system.

Python: an environment with `MDAnalysis`, `numpy`, `scipy`, `pandas`, `matplotlib`,
`openpyxl`. On this machine use
`/Users/hecongbei/Desktop/通道蛋白/astronaut_proteomic/.venv/bin/python`
(MDAnalysis 2.11.0); the system python lacks these packages. Check with
`python -c "import MDAnalysis, scipy, matplotlib, openpyxl"` first.

## Workflow

Let `SK=~/.workbuddy/skills/channel-md-pore-metrics`, `PY=<the venv python>`,
`CFG=<absolute path to the copied config.json>`. Always use absolute paths.

### Step 1 — build the config and pre-flight check

```bash
cp "$SK/assets/config.example.json" /abs/path/my_config.json   # then edit it
"$PY" "$SK/scripts/validate_inputs.py" "$CFG"
```

Do not proceed on FAIL. The check verifies gro↔xtc atom order (frame-0 RMSD,
CA spacing), MOLE XML presence, scale-inversion R², pore centres and consensus
paths, and reports irregular/duplicated xtc timestamps.

### Step 2 — compute the five metrics over the full trajectory

```bash
"$PY" "$SK/scripts/run_pore_metrics.py" "$CFG" --prefix traj --axis
```

`--axis` additionally writes a fixed-Z-axis sensitivity control (see Step 5).
`--max-frames N` is useful for a quick regression run. Outputs:
`<prefix>_channel_metrics.csv`, `<prefix>_profiles.npz`, `<prefix>_meta.json`,
and optionally `<prefix>_channel_metrics_axis.csv`.

### Step 3 — optional instant-PDB geometry sampling

Run only when the user asks for snapshot-only geometry (e.g. "几何孔径仅取 0/10/20/30/40 ns 瞬时 PDB"):

```bash
"$PY" "$SK/scripts/instant_pdb_metrics.py" "$CFG" --prefix pdb
```

This writes `<output_dir>/instant_pdb/*.pdb`, `pdb_instant_geometry.csv`,
`pdb_instant_manifest.csv`, `pdb_instant_profiles.npz`, `pdb_instant_meta.json`.
Frame lookup uses real `ts.time` stamps, never `frame = time/dt`.
Chemistry/gating metrics continue to come from the full trajectory.

### Step 4 — statistics, figures, workbook, report

```bash
"$PY" "$SK/scripts/report_pore_metrics.py" "$CFG" --prefix traj --instant-prefix pdb
```

Auto-detects the instant-geometry CSV: geometry rows use the 5-snapshot sample with
exact paired sign-flip permutation, chemistry rows keep the 808 pore-frames with
20-block bootstrap. Produces two PNG+PDF figure pairs, a 9-sheet Excel workbook,
and a Chinese Markdown report. Arial, English in-figure labels, 300 dpi,
`#B96263` (condition A) / `#0B5C79` (condition B).

### Step 5 — interpret with the correct boundaries

Read `references/methodology.md` §5–§7 before writing conclusions:
- Report block-bootstrap / exact-permutation p, never the naive Mann-Whitney p
  (pore-frames are pseudoreplicates).
- Treat the curved MOLE-consensus path as primary; a fixed-Z probe giving the
  opposite direction means it fell into an inter-helix/interface void. Check which
  path's bottleneck lining contains known functional residues.
- Separate "geometry unchanged" from "pore-wall chemistry changed"; the latter is
  chemical gating, not "the ion widened the pore".
- If systems were built and equilibrated independently, differences are conditional
  correlations, not causal ion effects.
- Never claim transport, conductance, selectivity or free-energy barriers.

## Deliverables Checklist

- `*_channel_metrics.csv` (per pore-frame), `*_profiles.npz`, `*_meta.json`
- `*_channel_metrics_EN.png/.pdf` (five time traces + mean radius profile)
- `pore_metrics_distributions_EN.png/.pdf` (five distributions + tests)
- `*_通道指标评估.xlsx` (methods, per-frame data, summary, tests, block means,
  profiles, scales, system composition)
- `*_通道指标评估报告.md` (Chinese)
- `instant_pdb/*.pdb` + instant-geometry CSV/JSON when Step 3 is used

## Core Design Decisions (non-obvious, keep these)

1. **One shared reference frame**: CA Kabsch alignment onto one `.gro`, so pore
   centres and paths are defined once for all systems.
2. **Two consensus curved paths shared by all conditions**: averaging the most
   vertical / widest MOLE tunnel per pore across conditions removes path-selection
   bias; never pick a different tunnel per condition.
3. **MOLE-consistent scales by least squares**: invert per-residue Hydropathy/Polarity
   from all matched `Layer(Residues, Properties)` pairs (9442 in the reference case);
   report R² (0.965 / 0.947). These are relative scales, not absolute energies.
4. **Lining radius `R + 3.5 Å`** and **bottleneck slab `±2 Å`** drive all chemistry
   metrics; fix them across compared systems and record them in the workbook.
5. **Statistics follow the sampling design**: full trajectory → block bootstrap;
   5 instant PDBs → exact paired sign-flip permutation; 2×2 gate counts → Fisher.
6. **Geometry-only option is a separate sampling口径**, not a re-derivation of the
   chemistry metrics.

## References

- `references/methodology.md` — authoritative per-metric methodology, formulas,
  parameter table, statistics, interpretation boundaries, known traps, TMEM163
  regression numbers.
- `references/config.md` — adapting `config.json` to a new system (input contract).
- `scripts/pore_core.py` — parameterised library; `metric_row()` holds all five
  metric definitions.
- `scripts/validate_inputs.py`, `run_pore_metrics.py`,
  `instant_pdb_metrics.py`, `report_pore_metrics.py` — CLI stages.
- `assets/config.example.json` — worked TMEM163 40 ns configuration.
