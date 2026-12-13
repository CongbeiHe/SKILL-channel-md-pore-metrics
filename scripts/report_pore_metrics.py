# -*- coding: utf-8 -*-
"""Statistics, figures, Excel workbook and Chinese report for the five pore metrics.

Usage: report_pore_metrics.py config.json [--prefix traj] [--instant-prefix pdb]

Geometry rows are taken from the instant-PDB CSV when it exists (5-snapshot
sampling), otherwise from the full-trajectory CSV. Chemistry/gating rows always
come from the full-trajectory CSV. Both sample sizes are printed explicitly.
"""
import os
import sys
import json
import argparse
import warnings
import numpy as np
import pandas as pd
from scipy import stats

warnings.filterwarnings('ignore', category=RuntimeWarning)
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment
from openpyxl.utils import get_column_letter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pore_core import (load_config, block_bootstrap, fisher_gate, mannwhitney,
                       paired_permutation, METRIC_COLS, GEO_COLS)

C1, C2, GREY = '#B96263', '#0B5C79', '#E5E5E5'
plt.rcParams.update({'font.family': 'Arial', 'font.size': 9, 'axes.linewidth': 0.8,
                     'axes.edgecolor': '#333333', 'xtick.color': '#333333',
                     'ytick.color': '#333333', 'text.color': '#222222',
                     'axes.labelcolor': '#222222', 'pdf.fonttype': 42, 'ps.fonttype': 42})

EN = {'疏水门': 'Hydrophobic gate (fraction)',
      '瓶颈Hydropathy': 'Bottleneck Hydropathy',
      '前庭最大半径_A': 'Vestibule max radius (A)',
      '瓶颈半径_A': 'Bottleneck radius (A)',
      '酸性_His衬里比例': 'Acidic/His lining fraction'}
CN = {'疏水门': '疏水门比例', '瓶颈Hydropathy': '瓶颈 Hydropathy',
      '前庭最大半径_A': '前庭最大半径 (Å)', '瓶颈半径_A': '瓶颈半径 (Å)',
      '酸性_His衬里比例': '酸性/His 衬里比例'}


def load(cfg, prefix, iprefix):
    out = cfg['output_dir']
    df = pd.read_csv(os.path.join(out, prefix + '_channel_metrics.csv'))
    meta = json.load(open(os.path.join(out, prefix + '_meta.json')))
    pr = np.load(os.path.join(out, prefix + '_profiles.npz'))
    pg = os.path.join(out, iprefix + '_instant_geometry.csv')
    pm = os.path.join(out, iprefix + '_instant_meta.json')
    pdb = pd.read_csv(pg) if os.path.exists(pg) else None
    pmeta = json.load(open(pm)) if os.path.exists(pm) else None
    ppr = np.load(os.path.join(out, iprefix + '_instant_profiles.npz')) if os.path.exists(
        os.path.join(out, iprefix + '_instant_profiles.npz')) else None
    return df, meta, pr, pdb, pmeta, ppr


def summary(df, pdb, pmeta, labels, cfg):
    nblock = int(cfg.get('stats', {}).get('n_blocks', 20))
    nboot = int(cfg.get('stats', {}).get('n_boot', 5000))
    rows = []
    for key in METRIC_COLS:
        src = pdb if (pdb is not None and key in GEO_COLS) else df
        mw = mannwhitney(src, key, labels)
        isgeo = key in GEO_COLS
        bb = None if isgeo else block_bootstrap(df, key, labels, nblock, nboot)
        pp = pmeta['tests'].get(key) if (isgeo and pmeta) else None
        r = dict(指标=CN[key], 英文指标=EN[key],
                 样本口径=('%d instant PDB x %d pores' % (len(pdb['时间_ns'].unique()), pdb['孔'].nunique())
                         if (isgeo and pdb is not None) else '%d frames x %d pores' % (df['帧'].nunique(), df['孔'].nunique())),
                 Ni_均值=mw['mean_a'], Ni_标准差=mw['sd_a'], Ni_中位数=mw['median_a'],
                 NaCl_均值=mw['mean_b'], NaCl_标准差=mw['sd_b'], NaCl_中位数=mw['median_b'],
                 差值_Ni减NaCl=mw['mean_a'] - mw['mean_b'],
                 MannWhitney_U=mw['U'], MannWhitney_p=mw['p'], 秩二列相关=mw['rank_biserial'],
                 分块bootstrap_p=bb['p'] if bb else np.nan,
                 分块bootstrap_CI下=bb['ci_lo'] if bb else np.nan,
                 分块bootstrap_CI上=bb['ci_hi'] if bb else np.nan,
                 配对精确置换_p=pp['p_exact'] if pp else np.nan,
                 Wilcoxon_p=pp['wilcoxon_p'] if pp else np.nan,
                 方向='Ni > NaCl' if mw['mean_a'] > mw['mean_b'] else 'Ni < NaCl')
        rows.append(r)
    return pd.DataFrame(rows)


def block_means(df, labels):
    rows = []
    for c in labels:
        sub = df[df['体系'] == c]
        for bi, (b, g) in enumerate(sub.groupby(pd.cut(sub['时间_ns'], 20))):
            r = {'体系': c, '块': bi + 1, '时间_ns': g['时间_ns'].mean()}
            for k in METRIC_COLS:
                r[CN[k]] = g[k].mean()
            rows.append(r)
    return pd.DataFrame(rows)


def fig_main(df, pdb, pr, ppr, stat, prefix, out):
    z = (ppr['z'] if ppr is not None else pr['z'])
    fig, axes = plt.subplots(2, 3, figsize=(12.6, 7.0))
    axes = axes.ravel()
    for ax, key in zip(axes[:5], METRIC_COLS):
        r = stat[stat['指标'] == CN[key]].iloc[0]
        isgeo = key in GEO_COLS and pdb is not None
        if isgeo:
            for c, col in [('Ni', C1), ('NaCl', C2)]:
                s = pdb[pdb['体系'] == c]
                m = s.groupby('时间_ns')[key].mean()
                ax.plot(m.index, m.values, color=col, lw=1.5, marker='o', ms=4, label=c + ' (PDB)')
                ax.scatter(s['时间_ns'], s[key], color=col, s=13, alpha=0.45, edgecolors='none', zorder=3)
            ax.set_title(EN[key] + '  %.2f vs %.2f  [instant PDB]' % (r['Ni_均值'], r['NaCl_均值']),
                         fontsize=9.0, loc='left')
            ax.text(0.98, 0.05, 'MW p=%.2g\nexact p=%.3f' % (r['MannWhitney_p'], r['配对精确置换_p']),
                    transform=ax.transAxes, ha='right', va='bottom', fontsize=7.4, color='#555555')
        else:
            for c, col in [('Ni', C1), ('NaCl', C2)]:
                s = df[df['体系'] == c]
                blk = s.groupby(pd.cut(s['时间_ns'], 40), observed=True).agg(t=('时间_ns', 'mean'), v=(key, 'mean'))
                ax.plot(blk['t'], blk['v'], color=col, lw=1.5, label=c)
                ax.fill_between(blk['t'], 0, blk['v'], color=col, alpha=0.06)
            lab = ('%.1f%% vs %.1f%%' % (r['Ni_均值'] * 100, r['NaCl_均值'] * 100)
                   if key == '疏水门' or '比例' in CN[key] else '%.2f vs %.2f' % (r['Ni_均值'], r['NaCl_均值']))
            ax.set_title(EN[key] + '   ' + lab, fontsize=9.0, loc='left')
            ax.text(0.98, 0.05, 'MW p=%.2g\nblock p=%.3f' % (r['MannWhitney_p'], r['分块bootstrap_p']),
                    transform=ax.transAxes, ha='right', va='bottom', fontsize=7.4, color='#555555')
        ax.set_xlabel('Time (ns)')
        ax.grid(axis='y', color=GREY, lw=0.6)
        ax.set_axisbelow(True)
        if key == '疏水门' or '比例' in CN[key]:
            ax.set_ylim(0, None)
    axes[0].legend(frameon=False, fontsize=8.5, loc='upper right')
    ax = axes[5]
    src = ppr if ppr is not None else pr
    keys = [k for k in src.files if k != 'z']
    for c, col in [('Ni', C1), ('NaCl', C2)]:
        kk = [k for k in keys if k.startswith(c + '_')]
        if not kk:
            continue
        m = np.nanmean([src[k] for k in kk], axis=0)
        sd = np.nanstd([src[k] for k in kk], axis=0) if len(kk) > 1 else np.zeros_like(m)
        ax.plot(z, m, color=col, lw=1.5, label=c + ' (mean of %d profiles)' % len(kk))
        ax.fill_between(z, m - sd, m + sd, color=col, alpha=0.15)
    ax.axvspan(-12, 12, color='#BBBBBB', alpha=0.18)
    ax.axhline(0.69, color='#8B4A4A', ls=':', lw=1.0)
    ax.axhline(3.46, color='#8B4A4A', ls='--', lw=1.0)
    ax.text(0.98, 0.95, 'Ni2+ bare 0.69 A\nhydrated 3.46 A', transform=ax.transAxes,
            ha='right', va='top', fontsize=7.3, color='#8B4A4A')
    ax.set_xlabel('z relative to membrane centre (A)')
    ax.set_ylabel('Max-sphere radius (A)')
    ax.set_title('Mean pore radius profile', fontsize=9.0, loc='left')
    ax.legend(frameon=False, fontsize=8, loc='upper left')
    ax.set_xlim(-26, 26)
    ax.set_ylim(0, 5.5)
    ax.grid(axis='y', color=GREY, lw=0.6)
    ax.set_axisbelow(True)
    fig.suptitle('Channel pore metrics from MD trajectory (five metrics)', fontsize=10.6, x=0.012, ha='left')
    fig.tight_layout(rect=[0, 0, 1, 0.965])
    for ext in ['png', 'pdf']:
        fig.savefig(os.path.join(out, prefix + '_channel_metrics_EN.' + ext), dpi=300, bbox_inches='tight')
    plt.close(fig)


def fig_dist(df, pdb, stat, fisher, out):
    fig, axes = plt.subplots(1, 5, figsize=(13.2, 3.4))
    for ax, key in zip(axes, METRIC_COLS):
        r = stat[stat['指标'] == CN[key]].iloc[0]
        src = pdb if (pdb is not None and key in GEO_COLS) else df
        if key == '疏水门':
            v = [r['Ni_均值'], r['NaCl_均值']]
            b = ax.bar([1, 2], v, width=0.55, color=[C1, C2])
            ax.set_ylim(0, max(v) * 1.35)
            for bb, vv in zip(b, v):
                ax.text(bb.get_x() + bb.get_width() / 2, vv + 0.02, '%.1f%%' % (vv * 100), ha='center', fontsize=8.4)
            ax.text(0.5, 0.04, 'Fisher p=%.2g' % fisher['p'], transform=ax.transAxes,
                    ha='center', va='bottom', fontsize=7.4, color='#444444')
        else:
            data = [src[src['体系'] == c][key].dropna().values for c in ['Ni', 'NaCl']]
            bp = ax.boxplot(data, positions=[1, 2], widths=0.62, showfliers=False, patch_artist=True,
                            boxprops=dict(lw=0.6), medianprops=dict(color='#222222', lw=1.0))
            for patch, col in zip(bp['boxes'], [C1, C2]):
                patch.set_facecolor(col)
                patch.set_alpha(0.35)
            rng = np.random.default_rng(3)
            for i, (d, col) in enumerate(zip(data, [C1, C2])):
                ax.scatter(rng.normal(i + 1, 0.055, len(d)), d, s=1.6, color=col, alpha=0.12, edgecolors='none')
            ax.set_ylim(0, max(np.percentile(data[0], 99), np.percentile(data[1], 99)) * 1.25)
            pv = r['配对精确置换_p'] if key in GEO_COLS and pdb is not None else r['分块bootstrap_p']
            ax.text(0.5, 0.04, 'p=%.2g\np(adj)=%.3f' % (r['MannWhitney_p'], pv), transform=ax.transAxes,
                    ha='center', va='bottom', fontsize=7.4, color='#444444')
        ax.set_xticks([1, 2])
        ax.set_xticklabels(['Ni', 'NaCl'])
        ax.set_title(EN[key] + ('  [5 PDB]' if (key in GEO_COLS and pdb is not None) else ''), fontsize=8.8)
        ax.grid(axis='y', color=GREY, lw=0.6)
        ax.set_axisbelow(True)
    fig.suptitle('Pore-frame distributions and Ni vs NaCl tests', fontsize=10.4, x=0.012, ha='left')
    fig.tight_layout(rect=[0, 0, 1, 0.88])
    for ext in ['png', 'pdf']:
        fig.savefig(os.path.join(out, 'pore_metrics_distributions_EN.' + ext), dpi=300, bbox_inches='tight')
    plt.close(fig)


def workbook(cfg, df, stat, fisher, blocks, pr, meta, pdb, pmeta, out, prefix):
    wb = Workbook()
    wb.remove(wb.active)

    def sheet(name, d, widths=None):
        ws = wb.create_sheet(name)
        ws.append(list(d.columns))
        for row in d.itertuples(index=False, name=None):
            ws.append(['' if (isinstance(x, float) and np.isnan(x)) else x for x in row])
        for c in ws[1]:
            c.font = Font(name='Arial', bold=True, color='FFFFFF')
            c.fill = PatternFill('solid', fgColor='0B5C79')
            c.alignment = Alignment(vertical='center')
        for i, col in enumerate(d.columns, 1):
            ws.column_dimensions[get_column_letter(i)].width = (widths or {}).get(col, max(10, min(30, len(str(col)) + 6)))
        ws.freeze_panes = 'A2'
        return ws

    p = meta['probe']
    method = pd.DataFrame([
        ['共同参考系', '每帧蛋白 CA 用 Kabsch 对齐到 reference.gro 的 CA，消除膜内平移/旋转漂移'],
        ['膜法向/中心', '膜法向 Z；membrane_center_A = %s' % meta['membrane_center_A']],
        ['孔中心', 'MOLE 跨膜隧道中心线在膜中部的 xy 做 k-means()，两体系取均值'],
        ['共识路径', '每个体系每孔取最垂直且瓶颈最宽的 MOLE 隧道，弧长重采样后平均；两体系共用'],
        ['最大空球探针', 'cKDTree 取 %d 近邻，clearance=min(|r-r_i|-vdW_i)；局部法平面 ±%.1f A、%.1f A 网格' %
         (p['k_neighbors'], p['half_A'], p['grid_A'])],
        ['逃逸判据', 'clearance > %.1f A 视为逃逸到体相并置 0' % p['cap_A']],
        ['疏水门', '瓶颈 Hydropathy > %.2f 且 Polarity < %.1f' % (p['hydropathy_gt'], p['polarity_lt'])],
        ['瓶颈 Hydropathy', '瓶颈层衬里残基的 MOLE 反演标度均值'],
        ['瓶颈半径', '跨膜核心 |z|<=%.1f A 段 R 的最小值' % p['core_A']],
        ['前庭最大半径', '%.1f<|z|<=%.1f A 段 R 的最大值' % (p['core_A'], p['vest_outer_A'])],
        ['酸性/His 衬里比例', '瓶颈层衬里残基中 ASP/GLU/HIS 占比；衬里 = 距中心线 < R+%.1f A 的重原子所属残基' % p['lining_extra_A']],
        ['物性标度', '从 %d 个 MOLE Layer(Residues,Properties) 最小二乘反演；Hydropathy R2=%.3f' %
         (meta['scales']['_n_layers'], meta['scales']['Hydropathy_R2'])],
        ['统计', '孔-帧观测；Mann-Whitney U、Fisher 精确、%d 块分块 bootstrap(%d 次)' %
         (cfg.get('stats', {}).get('n_blocks', 20), cfg.get('stats', {}).get('n_boot', 5000))],
        ['几何口径', '若存在 instant_geometry.csv，几何两指标改取瞬时 PDB 口径（配对精确符号置换）'],
        ['限制', '不含 PMF/自由能/电导/真实跨膜事件；结论为几何与孔壁化学层面的通透允许性'],
    ], columns=['项目', '定义'])
    sheet('01_方法与参数', method, {'项目': 24, '定义': 100})
    sheet('02_汇总统计与检验', stat.round(5), {'指标': 22, '英文指标': 32, '样本口径': 30})
    sheet('03_逐帧孔级指标', df, {'瓶颈残基': 60})
    sheet('04_Fisher与置换', pd.DataFrame([
        ['疏水门比例', '%d/%d vs %d/%d' % (fisher['a'], fisher['a'] + fisher['b'], fisher['c'], fisher['c'] + fisher['d']),
         'OR=%.3f' % fisher['odds'], fisher['p']],
    ] + [[CN[k], pmeta['tests'][k]['mean_diff'] if pmeta and k in pmeta['tests'] else '',
          'exact sign-flip p', pmeta['tests'][k]['p_exact'] if pmeta and k in pmeta['tests'] else '']
         for k in GEO_COLS], columns=['指标', '描述/差值', '检验', 'p值']))
    sheet('05_分块均值', blocks.round(4))
    z = pr['z']
    prof = pd.DataFrame({'z_A': z})
    for k in pr.files:
        if k != 'z':
            prof[k] = pr[k]
    sheet('06_平均半径剖面', prof.round(4))
    sc = meta['scales']
    scale = pd.DataFrame({k: sc[k] for k in ['Hydropathy', 'Polarity', 'Charge', 'Ionizable']})
    scale.insert(0, '残基名', sc['_resnames'])
    sheet('07_物性标度', scale.round(4))
    if pdb is not None:
        sheet('08_瞬时PDB几何', pdb, {'瓶颈残基': 60})
    sysinfo = pd.DataFrame([{k: s.get(k, '') for k in ('label', 'gro', 'xtc', 'n_ion', 'ion_start')}
                            for s in cfg['systems']])
    sheet('09_体系组成', sysinfo, {'gro': 60, 'xtc': 60})
    wb.save(os.path.join(out, prefix + '_通道指标评估.xlsx'))


def report(cfg, df, stat, fisher, meta, pdb, pmeta, out, prefix):
    g = lambda cn, col: stat[stat['指标'] == cn].iloc[0][col]
    lines = ['# 通道蛋白 MD 轨迹五项孔道指标评估', '',
             '## 数据与方法', '',
             '- 体系：%s' % ', '.join(s['label'] for s in cfg['systems']),
             '- 轨迹：%s' % '; '.join(os.path.basename(s['xtc']) for s in cfg['systems']),
             '- 共同参考系：CA Kabsch 对齐；共识弯曲路径由 MOLE 隧道平均得到，两体系共用。',
             '- 探针：最大空球（cKDTree，%d 近邻），物性标度从 %d 个 MOLE Layer 反演（Hydropathy R²=%.3f）。' %
             (meta['probe']['k_neighbors'], meta['scales']['_n_layers'], meta['scales']['Hydropathy_R2']),
             '- 五个指标逐项定义见 `references/methodology.md`；口径与参数见 Excel `01_方法与参数`。', '',
             '## 结果', '',
             '| 指标 | Ni (mean ± SD) | NaCl (mean ± SD) | 差值 | MW p | 校正 p |',
             '|---|---|---|---|---|---|']
    for k in METRIC_COLS:
        cn = CN[k]
        isp = ('比例' in cn or cn == '疏水门比例')
        f = lambda v: ('%.1f%%' % (v * 100)) if isp else ('%.3f' % v)
        fs = lambda v: ('%.1f pp' % (v * 100)) if isp else ('%.3f' % v)
        r = stat[stat['指标'] == cn].iloc[0]
        adj = r['配对精确置换_p'] if (k in GEO_COLS and pdb is not None) else r['分块bootstrap_p']
        lines.append('| %s | %s ± %s | %s ± %s | %s | %.2g | %.3f |' %
                     (cn, f(r['Ni_均值']), fs(r['Ni_标准差']), f(r['NaCl_均值']), fs(r['NaCl_标准差']),
                      fs(r['差值_Ni减NaCl']), r['MannWhitney_p'], adj))
    lines += ['', '- 疏水门 Fisher OR=%.3f，p=%.2g。' % (fisher['odds'], fisher['p']),
              '- 几何两指标口径：%s。' % ('瞬时 PDB（配对精确符号置换）' if pdb is not None else '全轨迹孔-帧'),
              '', '## 解读边界', '',
              '1. 本评估是几何与孔壁化学层面的**通透允许性**，不是通量、电导或自由能证据。',
              '2. 孔-帧观测存在时间自相关，化学/门控以分块 bootstrap 校正后的 p 为准；几何若取 5 个瞬时构象，分块 bootstrap 无统计效力，改用配对精确置换。',
              '3. 结论依赖路径定义：固定 Z 轴探针可作方法敏感性对照，方向可能相反（落在螺旋间空隙）。',
              '4. 若两体系是独立建模/独立平衡，差异为条件相关性而非 Ni²⁺ 结合的因果效应；需同初始构象仅替换离子并做多副本平衡才能作因果判断。',
              '', '## 交付文件', '',
              '- `%s_channel_metrics_EN.png/.pdf`、`pore_metrics_distributions_EN.png/.pdf`' % prefix,
              '- `%s_通道指标评估.xlsx`（方法、逐帧、汇总、检验、剖面、标度、体系组成）' % prefix,
              '- 逐帧 CSV、剖面 npz、meta json、瞬时 PDB（如启用）', '']
    open(os.path.join(out, prefix + '_通道指标评估报告.md'), 'w', encoding='utf-8').write('\n'.join(lines))


def run(cfg, prefix='traj', iprefix='pdb'):
    df, meta, pr, pdb, pmeta, ppr = load(cfg, prefix, iprefix)
    labels = list(meta['conditions'])
    stat = summary(df, pdb, pmeta, labels, cfg)
    fisher = fisher_gate(df, labels)
    blocks = block_means(df, labels)
    out = cfg['output_dir']
    print(stat[['指标', 'Ni_均值', 'NaCl_均值', 'MannWhitney_p', '分块bootstrap_p', '配对精确置换_p']].round(4).to_string())
    fig_main(df, pdb, pr, ppr, stat, prefix, out)
    fig_dist(df, pdb, stat, fisher, out)
    workbook(cfg, df, stat, fisher, blocks, pr, meta, pdb, pmeta, out, prefix)
    report(cfg, df, stat, fisher, meta, pdb, pmeta, out, prefix)
    print('DONE ->', out)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('config')
    ap.add_argument('--prefix', default='traj')
    ap.add_argument('--instant-prefix', default='pdb')
    a = ap.parse_args()
    run(load_config(a.config), a.prefix, a.instant_prefix)
