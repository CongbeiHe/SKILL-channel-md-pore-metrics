# -*- coding: utf-8 -*-
"""Geometry-only variant: extract instant protein PDBs at requested times from the
xtc files, then compute the two geometric metrics from those PDBs only.

Use this when the user asks for "instant PDB / snapshot-only geometry" or when the
sampling design must avoid time-averaging of transient constrictions. Chemistry/
gating metrics stay on the full-trajectory CSV (see run_pore_metrics.py).

Usage: instant_pdb_metrics.py config.json [--prefix NAME]
"""
import os
import sys
import json
import argparse
import numpy as np
import pandas as pd
import MDAnalysis as mda
from scipy import stats

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pore_core import (load_config, fit_scales, setup, pore_centres, consensus_paths,
                       system_universe, find_frames_by_time, parse_gro_atomnames,
                       chain_template, write_pdb, curved_probe, metric_row,
                       accumulate_profile, paired_permutation, probe_params,
                       kabsch, GEO_COLS)


def extract(cfg, frames, times):
    """Write <label>_<t>ns.pdb for every system and requested time; return manifest."""
    pdbdir = os.path.join(cfg['output_dir'], cfg['instant_pdb'].get('dir', 'instant_pdb'))
    os.makedirs(pdbdir, exist_ok=True)
    n = int(cfg['reference']['n_protein_atoms'])
    template = cfg['instant_pdb'].get('chain_template_pdb')
    rec = []
    for s in cfg['systems']:
        cond = s['label']
        names = parse_gro_atomnames(s['gro'], n)
        chains = chain_template(template, names, n)
        u = system_universe(cfg, s)
        tt = np.array([u.trajectory[i].time for i in range(len(u.trajectory))])
        for t, fi in zip(times, frames):
            u.trajectory[fi]
            ts = u.trajectory.ts
            xyz = u.atoms.positions[:n].copy()
            fn = '%s_%gns.pdb' % (cond, t)
            write_pdb(os.path.join(pdbdir, fn), names, chains, xyz,
                      ts.dimensions[:3].copy(), ts.time)
            rec.append(dict(体系=cond, 时间_ns=t, 帧=fi, 时间_ps=float(ts.time),
                            PDB文件=fn, 原子数=n,
                            盒_x_A=float(ts.dimensions[0]), 盒_y_A=float(ts.dimensions[1]),
                            盒_z_A=float(ts.dimensions[2]),
                            实际时间轴_ps=float(tt[fi])))
            print('  wrote %-20s t=%7.1f ps  frame %4d' % (fn, ts.time, fi))
    return pd.DataFrame(rec), pdbdir


def geometry(cfg, pdbdir, times, frames, SC, ref_ca, REFC, RAD,
             RES_OF_RES, ID_OF_RES, RESIDX, P):
    p = probe_params(cfg)
    n = int(cfg['reference']['n_protein_atoms'])
    zc = float(cfg['reference']['membrane_center_A'])
    zbins = np.arange(-p['vest_outer_A'], p['vest_outer_A'] + 1e-6, p['zbin_A'])
    zcen = (zbins[:-1] + zbins[1:]) / 2
    rows, profiles = [], {}
    for s in cfg['systems']:
        cond = s['label']
        for t in times:
            path = os.path.join(pdbdir, '%s_%gns.pdb' % (cond, t))
            u = mda.Universe(path)
            assert u.atoms.n_atoms == n, (path, u.atoms.n_atoms)
            ca = u.atoms.select_atoms('name CA').positions.copy()
            Rm = kabsch(ca, ref_ca, REFC)
            pa = (u.atoms.positions - ca.mean(0)) @ Rm + REFC
            for j, cpath in P.items():
                pts, R, best, tree = curved_probe(pa, RAD, cpath, cfg)
                r = metric_row(cfg, SC, pts, R, best, tree, RES_OF_RES,
                               ID_OF_RES, RESIDX, cond, frames[times.index(t)], j, t)
                r['PDB文件'] = os.path.basename(path)
                rows.append(r)
                prof = np.full(len(zcen), np.nan)
                zz = pts[:, 2] - zc
                ibin = np.clip(np.digitize(zz, zbins) - 1, 0, len(zcen) - 1)
                for k in range(len(zcen)):
                    m = ibin == k
                    if m.any():
                        prof[k] = R[m].mean()
                profiles['%s_%gns_p%d' % (cond, t, j)] = prof
    return pd.DataFrame(rows), profiles, zcen


def tests(df, labels):
    out = {}
    for key in ['瓶颈半径_A', '前庭最大半径_A', '核心中位半径_A', '核心贯通_1p40']:
        pp = paired_permutation(df, key, labels)
        mw = stats.mannwhitneyu(df[df['体系'] == labels[0]][key].values,
                                df[df['体系'] == labels[1]][key].values,
                                alternative='two-sided')
        pp.update(MW_p=float(mw.pvalue),
                  Ni_mean=float(df[df['体系'] == labels[0]][key].mean()),
                  NaCl_mean=float(df[df['体系'] == labels[1]][key].mean()))
        out[key] = pp
        print('  %-18s %.3f vs %.3f  MW p=%.3f  exact-sign p=%.4f  Wilcoxon p=%.4f' %
              (key, pp['Ni_mean'], pp['NaCl_mean'], pp['MW_p'],
               pp['p_exact'], pp['wilcoxon_p']))
    return out


def mole_reference(cfg):
    """MOLE transmembrane tunnel radii at the snapshot time, for external comparison."""
    import xml.etree.ElementTree as ET
    from pore_core import _tunnel_nodes, scale_params
    sc = scale_params(cfg)
    out = {}
    for s in cfg['systems']:
        p = os.path.join(s['mole_dir'], cfg['mole'].get('tunnels_xml', 'xml\\tunnels.xml'))
        root = ET.parse(p).getroot()
        bn, mx = [], []
        for t, xyz in _tunnel_nodes(root, sc['min_z_span_A']):
            rr = np.array([float(x.get('Radius')) for x in t.find('Profile').findall('Node')])
            mx.append(rr.max())
            le = t.find('Layers')
            if le is not None:
                bl = [float(l.get('MinRadius')) for l in le.findall('Layer') if l.get('Bottleneck') == '1']
                if bl:
                    bn.append(min(bl))
        out[s['label']] = dict(n=len(bn), bn_min=min(bn) if bn else np.nan,
                              bn_max=max(bn) if bn else np.nan,
                              bn_med=float(np.median(bn)) if bn else np.nan,
                              prof_max=max(mx) if mx else np.nan)
    return out


def run(cfg, prefix='pdb'):
    ip = cfg['instant_pdb']
    times = list(ip['times_ns'])
    frames, axis = find_frames_by_time(cfg, times)
    print('times', times, '-> frames', frames, '(real xtc time stamps)')
    SC = fit_scales(cfg)
    ug, ref_ca, REFC, RAD, RES_OF_RES, ID_OF_RES, RESIDX = setup(cfg)
    CXY = pore_centres(cfg, REFC)
    P, info = consensus_paths(cfg, ref_ca, REFC, CXY)
    manifest, pdbdir = extract(cfg, frames, times)
    df, profiles, zcen = geometry(cfg, pdbdir, times, frames, SC, ref_ca, REFC, RAD,
                                  RES_OF_RES, ID_OF_RES, RESIDX, P)
    labels = [s['label'] for s in cfg['systems']]
    print('\n=== paired tests (5-snapshot geometry) ===')
    tt = tests(df, labels)
    mole = mole_reference(cfg)
    print('MOLE reference', mole)
    out = cfg['output_dir']
    df.to_csv(os.path.join(out, prefix + '_instant_geometry.csv'), index=False, encoding='utf-8-sig')
    manifest.to_csv(os.path.join(out, prefix + '_instant_manifest.csv'), index=False, encoding='utf-8-sig')
    np.savez(os.path.join(out, prefix + '_instant_profiles.npz'), z=zcen, **profiles)
    with open(os.path.join(out, prefix + '_instant_meta.json'), 'w') as f:
        json.dump(dict(times=times, frames=frames, time_axis_ps=axis.tolist(),
                       method='instant PDB + MOLE-consensus curved path max-sphere probe',
                       scales_R2={'Hydropathy': SC['Hydropathy_R2'], 'Polarity': SC['Polarity_R2']},
                       path_info=[[str(x) for x in r] for r in info],
                       tests=tt, mole=mole, conditions=labels), f, indent=1, ensure_ascii=False)
    print('\nrows %d' % len(df))
    print(df.groupby('体系')[GEO_COLS].agg(['mean', 'std', 'min', 'max']).round(3).to_string())
    return df


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('config')
    ap.add_argument('--prefix', default='pdb')
    a = ap.parse_args()
    run(load_config(a.config), a.prefix)
