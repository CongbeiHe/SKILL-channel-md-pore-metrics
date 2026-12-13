# -*- coding: utf-8 -*-
"""Pre-flight checks. Run this BEFORE any analysis; it catches the mistakes that
silently corrupt pore metrics (wrong topology, mismatched atom order, broken MOLE XML)."""
import os
import sys
import json
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pore_core import (load_config, system_universe, fit_scales, setup,
                       pore_centres, consensus_paths, find_frames_by_time,
                       scale_params)


def check(cfg):
    ok = True
    ref = cfg['reference']
    n = int(ref['n_protein_atoms'])
    out = []

    def say(good, msg):
        nonlocal ok
        ok = ok and good
        out.append(('OK  ' if good else 'FAIL') + '  ' + msg)
        print(out[-1])

    say(os.path.isfile(ref['gro']), 'reference gro: %s' % ref['gro'])
    ug, caref, REFC, RAD, RES_OF_RES, ID_OF_RES, RESIDX = setup(cfg)
    say(caref.shape[0] >= 20, 'reference CA count = %d' % caref.shape[0])
    say(len(RES_OF_RES) > 0, 'reference residues = %d' % len(RES_OF_RES))

    for s in cfg['systems']:
        lab = s['label']
        say(os.path.isfile(s['gro']) and os.path.isfile(s['xtc']),
            '%s gro + xtc exist' % lab)
        u = system_universe(cfg, s)
        say(u.atoms.n_atoms == mda_natoms(s['gro']),
            '%s gro atoms == Universe atoms (%d)' % (lab, u.atoms.n_atoms))
        u.trajectory[0]
        x0 = u.atoms.positions[:n].copy()
        g0 = __import__('MDAnalysis').Universe(s['gro']).atoms.positions[:n]
        rms = float(np.sqrt(((x0 - g0) ** 2).sum(1).mean()))
        say(rms < 0.05, '%s frame 0 == gro (RMSD %.4f A)' % (lab, rms))
        ca = u.atoms[:n].select_atoms('name CA').positions
        dc = np.linalg.norm(np.diff(ca, axis=0), axis=1)
        say(3.0 < np.median(dc) < 4.2,
            '%s consecutive CA distance median %.3f A (atom order sanity)' % (lab, np.median(dc)))
        tt = np.array([u.trajectory[i].time for i in range(len(u.trajectory))])
        dt = np.unique(np.round(np.diff(tt), 2))
        say(True, '%s frames=%d  t=%.1f..%.1f ps  dt=%s' % (lab, len(tt), tt[0], tt[-1], dt[:6]))
        if len(dt) > 1:
            out.append('WARN  %s time axis has duplicate/irregular stamps; use find_frames_by_time()' % lab)
            print(out[-1])
        p = os.path.join(s['mole_dir'], cfg['mole'].get('tunnels_xml', 'xml\\tunnels.xml'))
        say(os.path.isfile(p), '%s MOLE tunnels.xml exists' % lab)

    SC = fit_scales(cfg)
    say(SC['_n_layers'] > 50, 'MOLE layers used for scale inversion = %d' % SC['_n_layers'])
    say(SC['Hydropathy_R2'] > 0.8,
        'Hydropathy scale R2 = %.3f; Polarity R2 = %.3f' % (SC['Hydropathy_R2'], SC['Polarity_R2']))
    CXY = pore_centres(cfg, REFC)
    say(True, 'consensus pore xy = %s' % np.round(CXY, 2).tolist())
    P, info = consensus_paths(cfg, caref, REFC, CXY)
    for j, pa in P.items():
        say(pa[:, 2].max() - pa[:, 2].min() > 20,
            'path %d z span %.1f A' % (j, pa[:, 2].max() - pa[:, 2].min()))
    say(True, 'paths from %s' % (info,))
    if cfg.get('instant_pdb'):
        fr, tt = find_frames_by_time(cfg, cfg['instant_pdb']['times_ns'])
        say(len(set(fr)) == len(fr), 'instant-PDB frames %s for %s ns' % (fr, cfg['instant_pdb']['times_ns']))
    os.makedirs(cfg['output_dir'], exist_ok=True)
    say(True, 'output dir %s' % cfg['output_dir'])
    print('\n%s  (%d checks, %d failed)' % ('PASS' if ok else 'FAIL', len(out), sum(1 for x in out if x.startswith('FAIL'))))
    return ok


def mda_natoms(gro):
    with open(gro) as f:
        f.readline()
        return int(f.readline().strip())


if __name__ == '__main__':
    if len(sys.argv) < 2:
        print('Usage: validate_inputs.py config.json')
        sys.exit(2)
    cfg = load_config(sys.argv[1])
    sys.exit(0 if check(cfg) else 1)
