# -*- coding: utf-8 -*-
"""Compute the five per-(pore, frame) metrics over a full MD trajectory.

Usage:
  run_pore_metrics.py config.json [--max-frames N] [--axis] [--prefix NAME]

Outputs (in config.output_dir):
  <prefix>_channel_metrics.csv   per-(pore,frame) metrics, chemistry + geometry
  <prefix>_profiles.npz          mean R(z) profile per condition x pore
  <prefix>_meta.json             scales, pore centres, path info, parameters
  <prefix>_channel_metrics_axis.csv  optional straight-Z sensitivity control
"""
import os
import sys
import json
import time
import argparse
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pore_core import (load_config, fit_scales, setup, pore_centres, consensus_paths,
                       aligned_protein, curved_probe, fixed_axis_probe, metric_row,
                       accumulate_profile, probe_params, scale_params, system_universe,
                       METRIC_COLS)


def run(cfg, max_frames=None, with_axis=False, prefix='traj'):
    t0 = time.time()
    p = probe_params(cfg)
    out = cfg['output_dir']
    os.makedirs(out, exist_ok=True)
    n = int(cfg['reference']['n_protein_atoms'])
    zc = float(cfg['reference']['membrane_center_A'])

    SC = fit_scales(cfg)
    ug, ref_ca, REFC, RAD, RES_OF_RES, ID_OF_RES, RESIDX = setup(cfg)
    CXY = pore_centres(cfg, REFC)
    P, info = consensus_paths(cfg, ref_ca, REFC, CXY)
    print('scales: layers=%d Hydropathy R2=%.3f Polarity R2=%.3f' %
          (SC['_n_layers'], SC['Hydropathy_R2'], SC['Polarity_R2']))
    print('pore xy', np.round(CXY, 2).tolist(), 'paths from', info)

    zbins = np.arange(-p['vest_outer_A'], p['vest_outer_A'] + 1e-6, p['zbin_A'])
    zcen = (zbins[:-1] + zbins[1:]) / 2
    labels = [s['label'] for s in cfg['systems']]
    acc = {(c, j): np.zeros((len(zcen), 2)) for c in labels for j in P}
    rows, axis_rows = [], []

    for s in cfg['systems']:
        cond = s['label']
        u = system_universe(cfg, s)
        nframes = len(u.trajectory) if max_frames is None else min(max_frames, len(u.trajectory))
        ion_start = s.get('ion_start')
        n_ion = int(s.get('n_ion', 0))
        print('\n=== %s (%d frames) ===' % (cond, nframes))
        for fi in range(nframes):
            u.trajectory[fi]
            ts = u.trajectory.ts
            pa, ca, Rm = aligned_protein(u, n, ref_ca, REFC)
            ion_xyz = None
            if ion_start and n_ion:
                ion_xyz = (u.atoms.positions[ion_start:ion_start + n_ion] - ca.mean(0)) @ Rm + REFC
            best_list, frame_start = [], len(rows)
            for j, path in P.items():
                pts, R, best, tree = curved_probe(pa, RAD, path, cfg)
                best_list.append(best)
                r = metric_row(cfg, SC, pts, R, best, tree, RES_OF_RES,
                               ID_OF_RES, RESIDX, cond, fi, j, ts.time / 1000.)
                rows.append(r)
                accumulate_profile(acc, (cond, j), pts[:, 2] - zc, R, zbins)
                if with_axis:
                    zz, Ra, besta, treea = fixed_axis_probe(pa, RAD, CXY[j - 1], cfg)
                    ptsa = np.column_stack([np.full(len(zz), CXY[j - 1, 0]),
                                            np.full(len(zz), CXY[j - 1, 1]),
                                            zz + zc])
                    ra = metric_row(cfg, SC, ptsa, Ra, besta, treea, RES_OF_RES,
                                    ID_OF_RES, RESIDX, cond, fi, j, ts.time / 1000., tag='fixed_Z_axis')
                    axis_rows.append(ra)
            if ion_xyz is not None:
                dd = min(np.linalg.norm(ion_xyz[:, None, :] - bb[None, :, :], axis=2).min()
                         for bb in best_list)
                for k in range(frame_start, len(rows)):
                    rows[k]['离子到孔轴最小距离_A'] = float(dd)
            if fi % 100 == 0:
                print('  frame %4d  %.1f ns  %.1fs' % (fi, ts.time / 1000., time.time() - t0))

    df = pd.DataFrame(rows)
    csv = os.path.join(out, prefix + '_channel_metrics.csv')
    df.to_csv(csv, index=False, encoding='utf-8-sig')
    np.savez(os.path.join(out, prefix + '_profiles.npz'), z=zcen,
             **{'%s_p%d' % (c, j): np.where(acc[(c, j)][:, 1] > 0,
                                            acc[(c, j)][:, 0] / np.maximum(acc[(c, j)][:, 1], 1), 0)
                for c in labels for j in P})
    meta = dict(scales=SC, ref_c=REFC.tolist(), pore_xy=CXY.tolist(),
                membrane_center_A=zc, probe=p, scale_params=scale_params(cfg),
                path_info=[[str(x) for x in r] for r in info],
                path_len={str(j): len(P[j]) for j in P},
                n_frames={s['label']: (max_frames or len(system_universe(cfg, s).trajectory))
                          for s in cfg['systems']},
                method='curved MOLE-consensus path max-empty-sphere probe',
                config=cfg['_config_path'], conditions=labels)
    with open(os.path.join(out, prefix + '_meta.json'), 'w') as f:
        json.dump(meta, f, indent=1, ensure_ascii=False)
    if with_axis and axis_rows:
        pd.DataFrame(axis_rows).to_csv(os.path.join(out, prefix + '_channel_metrics_axis.csv'),
                                       index=False, encoding='utf-8-sig')
    print('\nrows %d  elapsed %.1fs' % (len(df), time.time() - t0))
    print(df.groupby('体系')[METRIC_COLS].agg(['mean', 'std']).round(3).to_string())
    return df


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('config')
    ap.add_argument('--max-frames', type=int, default=None)
    ap.add_argument('--axis', action='store_true')
    ap.add_argument('--prefix', default='traj')
    a = ap.parse_args()
    run(load_config(a.config), a.max_frames, a.axis, a.prefix)
