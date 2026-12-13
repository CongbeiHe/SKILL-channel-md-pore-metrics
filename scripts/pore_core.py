# -*- coding: utf-8 -*-
"""
Core library: geometry/chemistry metrics for a membrane channel from MD trajectories.

This is the parameterised, reusable form of the TMEM163 40 ns analysis. It keeps
the exact algorithms that were validated on real data:

  * Kabsch alignment of protein CA to one common reference (removes lateral drift)
  * k-means pore-centre detection from MOLE transmembrane tunnel centrelines
  * consensus curved pathways shared by ALL conditions (no condition bias)
  * maximum-empty-sphere probe (cKDTree, k nearest protein heavy atoms)
  * MOLE-consistent per-residue physicochemical scales inverted by least squares
  * five per-(pore, frame) metrics defined in references/methodology.md

All system-specific constants live in config.json; nothing is hard-coded here.
Column names of the output CSV are kept identical to the original TMEM163 run
so that a re-run can be diffed against the published numbers.
"""
import os
import re
import glob
import json
import collections
import itertools
import xml.etree.ElementTree as ET

import numpy as np
import MDAnalysis as mda
from scipy.spatial import cKDTree
from scipy.cluster.vq import kmeans2
from scipy import stats

DEFAULT_VDW = {'C': 1.70, 'N': 1.55, 'O': 1.52, 'S': 1.80, 'P': 1.80, 'H': 1.20}
DEFAULT_KEYS = ['Hydropathy', 'Polarity', 'Charge', 'Ionizable',
                'NumNegatives', 'Hydrophobicity', 'LogP', 'Mutability']
DEFAULT_ACIDIC = ['ASP', 'GLU']
DEFAULT_HIS = ['HSD', 'HIS', 'HSE', 'HSP']

METRIC_COLS = ['疏水门', '瓶颈Hydropathy', '前庭最大半径_A',
               '瓶颈半径_A', '酸性_His衬里比例']
GEO_COLS = ['前庭最大半径_A', '瓶颈半径_A']


def load_config(path):
    """Load config.json, resolve relative paths against the config file's directory."""
    path = os.path.abspath(os.path.expanduser(path))
    with open(path, encoding='utf-8') as f:
        cfg = json.load(f)
    base = os.path.dirname(path)
    cfg['_config_path'] = path
    cfg['_base'] = base

    def ab(p):
        if not p:
            return p
        return p if os.path.isabs(p) else os.path.normpath(os.path.join(base, os.path.expanduser(p)))

    cfg['output_dir'] = ab(cfg.get('output_dir', '.'))
    cfg['reference']['gro'] = ab(cfg['reference']['gro'])
    cfg['mole']['root'] = ab(cfg['mole']['root'])
    for s in cfg['systems']:
        for k in ('gro', 'xtc', 'mole_dir', 'chain_template_pdb'):
            if k in s and s[k]:
                s[k] = ab(s[k])
    for k in ('chain_template_pdb',):
        if cfg.get('instant_pdb', {}).get(k):
            cfg['instant_pdb'][k] = ab(cfg['instant_pdb'][k])
    return cfg


def probe_params(cfg):
    p = dict(step_A=0.7, half_A=3.0, grid_A=0.5, k_neighbors=12,
             cap_A=5.5, lining_extra_A=3.5, bn_slab_A=2.0,
             core_A=12.0, vest_outer_A=24.0,
             hydropathy_gt=0.5, polarity_lt=10.0,
             zbin_A=0.8, z_half_axis_A=26.0, z_step_axis_A=0.5,
             xy_half_axis_A=4.5, xy_step_axis_A=0.5,
             open_radius_A=1.40, bare_radius_A=0.69, hydrated_radius_A=3.46)
    p.update(cfg.get('probe', {}))
    p['vdw'] = dict(DEFAULT_VDW, **p.get('vdw', {}))
    return p


def scale_params(cfg):
    s = dict(keys=list(DEFAULT_KEYS), acidic=list(DEFAULT_ACIDIC),
             his=list(DEFAULT_HIS), n_resample=100, min_z_span_A=25.0,
             membrane_midplane_window_A=4.0, tilt_max=0.55,
             kmeans_seed=7, n_pores=2)
    s.update(cfg.get('scales', {}))
    return s


# ------------------------------------------------------------------ physicochemical scales
def fit_scales(cfg):
    """Invert one per-residue scale for each MOLE Layer property by least squares.

    For each Layer: X row = residue-name fractions of the layer's Residues list,
    y = the Layer's Properties value. Solving min||A c - y|| gives a scale that
    reproduces MOLE's own numbers (Hydropathy R2 was 0.965 on 2301 layers).
    """
    sc = scale_params(cfg)
    root = cfg['mole']['root']
    pattern = cfg['mole'].get('glob', '*')
    xml_rel = cfg['mole'].get('tunnels_xml', 'xml\\tunnels.xml')
    X, Y = [], []
    for dd in sorted(glob.glob(os.path.join(root, pattern))):
        p = os.path.join(dd, xml_rel)
        if not os.path.isfile(p):
            continue
        for t in ET.parse(p).getroot().findall('Tunnel'):
            le = t.find('Layers')
            if le is None:
                continue
            for l in le.findall('Layer'):
                lp = l.find('Properties')
                if lp is None:
                    continue
                items = [x.strip() for x in re.split(r'[,;]', l.findtext('Residues', '') or '') if x.strip()]
                c = collections.Counter(x.split()[0] for x in items if x.split())
                if not c:
                    continue
                try:
                    y = {k: float(lp.get(k)) for k in sc['keys']}
                except (TypeError, ValueError):
                    continue
                X.append(c)
                Y.append(y)
    if not X:
        raise RuntimeError('No MOLE Layer/Properties pairs found; check mole.root / mole.glob / mole.tunnels_xml')
    rn = sorted(set().union(*[set(c) for c in X]))
    A = np.array([[c.get(r, 0) / sum(c.values()) for r in rn] for c in X])
    out = {'_n_layers': len(X), '_resnames': rn}
    for k in sc['keys']:
        y = np.array([d[k] for d in Y])
        coef, *_ = np.linalg.lstsq(A, y, rcond=None)
        out[k] = {r: float(v) for r, v in zip(rn, coef)}
        denom = ((y - y.mean()) ** 2).sum()
        out[k + '_R2'] = float(1 - ((y - A @ coef) ** 2).sum() / denom) if denom else float('nan')
    return out


# ------------------------------------------------------------------ common reference frame
def setup(cfg):
    """Return the reference CA coordinates, atom vdW radii and residue lookup arrays."""
    ref = cfg['reference']
    ug = mda.Universe(ref['gro'])
    n = int(ref['n_protein_atoms'])
    prot = ug.atoms[:n]
    caref = prot.select_atoms(ref.get('ca_selection', 'name CA')).positions.copy()
    REFC = caref.mean(0)
    vdw = probe_params(cfg)['vdw']
    names = ug.atoms.names[:n]
    RAD = np.array([vdw.get(x.lstrip('0123456789')[:1] or 'C', 1.70) for x in names])
    RES_OF_RES = np.array([r.resname for r in prot.residues])
    ID_OF_RES = np.array([r.resid for r in prot.residues])
    RESIDX = ug.atoms.resindices[:n]
    return ug, caref, REFC, RAD, RES_OF_RES, ID_OF_RES, RESIDX


def kabsch(ca, ref_ca, REFC):
    """Rotation matrix aligning mobile CA onto the reference CA (proper rotation)."""
    r0 = ref_ca - REFC
    p0 = ca - ca.mean(0)
    U, S, Vt = np.linalg.svd(p0.T @ r0)
    return U @ np.diag([1, 1, np.sign(np.linalg.det(U @ Vt))]) @ Vt


def aligned_protein(u, n, ref_ca, REFC):
    """Protein heavy-atom coordinates in the common reference frame for the current frame."""
    ca = u.atoms[:n].select_atoms('name CA').positions.copy()
    Rm = kabsch(ca, ref_ca, REFC)
    return (u.atoms.positions[:n] - ca.mean(0)) @ Rm + REFC, ca, Rm


def system_universe(cfg, sysconf):
    return mda.Universe(sysconf['gro'], sysconf['xtc'])


# ------------------------------------------------------------------ pore centres and paths
def _tunnel_nodes(root, min_z_span):
    for t in root.findall('Tunnel'):
        nodes = t.find('Profile').findall('Node')
        if not nodes:
            continue
        xyz = np.array([[float(x.get('X')), float(x.get('Y')), float(x.get('Z'))] for x in nodes])
        if xyz[:, 2].max() - xyz[:, 2].min() < min_z_span:
            continue
        yield t, xyz


def pore_centres(cfg, REFC):
    """k-means on MOLE transmembrane tunnel centrelines at the membrane midplane.

    Each system's centres are translated into the common reference frame, then
    averaged across systems so both conditions use one consensus set.
    """
    sc = scale_params(cfg)
    ref = cfg['reference']
    n = int(ref['n_protein_atoms'])
    zc = float(ref['membrane_center_A'])
    cs = []
    for s in cfg['systems']:
        p = os.path.join(s['mole_dir'], cfg['mole'].get('tunnels_xml', 'xml\\tunnels.xml'))
        root = ET.parse(p).getroot()
        pts = []
        for t, xyz in _tunnel_nodes(root, sc['min_z_span_A']):
            pts.extend(xyz[np.abs(xyz[:, 2] - zc) < sc['membrane_midplane_window_A']][:, :2].tolist())
        c, _ = kmeans2(np.array(pts), sc['n_pores'], minit='++', seed=sc['kmeans_seed'])
        u = system_universe(cfg, s)
        ca = u.atoms[:n].select_atoms('name CA')
        u.trajectory[-1]
        cs.append(c + (REFC - ca.positions.mean(0))[:2])
    return np.mean(cs, axis=0)


def mole_candidates(cfg, sysconf, ref_ca, REFC, CXY):
    """All MOLE tunnels of one system, mapped into the common reference frame."""
    sc = scale_params(cfg)
    p = os.path.join(sysconf['mole_dir'], cfg['mole'].get('tunnels_xml', 'xml\\tunnels.xml'))
    root = ET.parse(p).getroot()
    u = system_universe(cfg, sysconf)
    n = int(cfg['reference']['n_protein_atoms'])
    ca = u.atoms[:n].select_atoms('name CA')
    u.trajectory[-1]
    Rm = kabsch(ca.positions.copy(), ref_ca, REFC)
    cen = ca.positions.mean(0)
    zc = float(cfg['reference']['membrane_center_A'])
    out = []
    for t, xyz in _tunnel_nodes(root, sc['min_z_span_A']):
        le = t.find('Layers')
        bn = [l for l in le.findall('Layer') if l.get('Bottleneck') == '1'] if le is not None else []
        bnr = min([float(l.get('MinRadius')) for l in bn], default=np.nan)
        xa = (xyz - cen) @ Rm + REFC
        m = xa[np.abs(xa[:, 2] - zc) < 4]
        mid = np.median(m[:, :2], axis=0) if len(m) else np.median(xa[:, :2], axis=0)
        j = int(np.argmin(np.linalg.norm(CXY - mid, axis=1))) + 1
        xy = np.linalg.norm(xa[-1, :2] - xa[0, :2])
        dz = abs(xa[-1, 2] - xa[0, 2])
        out.append(dict(id=t.get('Id'), pore=j, bn=bnr, xyz=xa,
                        tilt=xy / max(dz, 1), n=len(xa)))
    return out


def resample(path, n=100):
    d = np.linalg.norm(np.diff(path, axis=0), axis=1)
    s = np.concatenate([[0], np.cumsum(d)])
    ss = np.linspace(0, s[-1], n)
    return np.column_stack([np.interp(ss, s, path[:, k]) for k in range(3)])


def consensus_paths(cfg, ref_ca, REFC, CXY):
    """Average the most vertical / widest MOLE tunnel of each system per pore.

    The resulting paths are shared by ALL conditions: this removes the otherwise
    dominant bias of selecting a different tunnel in each condition.
    """
    sc = scale_params(cfg)
    C = {s['label']: mole_candidates(cfg, s, ref_ca, REFC, CXY) for s in cfg['systems']}
    P, info = {}, []
    for j in range(1, sc['n_pores'] + 1):
        sel = []
        for s in cfg['systems']:
            c = [x for x in C[s['label']] if x['pore'] == j and x['tilt'] < sc['tilt_max']]
            if not c:
                c = [x for x in C[s['label']] if x['pore'] == j]
            if not c:
                raise RuntimeError('No MOLE tunnel assigned to pore %d in %s' % (j, s['label']))
            b = max(c, key=lambda x: x['bn'])
            sel.append(b)
            info.append((s['label'], j, b['id'], round(b['bn'], 2), round(b['tilt'], 2)))
        paths = [resample(x['xyz'], sc['n_resample']) for x in sel]
        for k in range(1, len(paths)):
            if (paths[0][-1, 2] - paths[0][0, 2]) * (paths[k][-1, 2] - paths[k][0, 2]) < 0:
                paths[k] = paths[k][::-1]
        P[j] = np.mean(paths, axis=0)
    return P, info


# ------------------------------------------------------------------ maximum-empty-sphere probe
def curved_probe(pa, RAD, path, cfg):
    """R(s) along a curved path: largest sphere clearance in the local normal plane."""
    p = probe_params(cfg)
    step, half, gs = p['step_A'], p['half_A'], p['grid_A']
    pts = resample(path, int(max(2, np.linalg.norm(np.diff(path, axis=0), axis=1).sum() / step)))
    tang = np.gradient(pts, axis=0)
    tang /= np.linalg.norm(tang, axis=1)[:, None]
    a = np.tile([1., 0, 0], (len(pts), 1))
    a -= np.sum(a * tang, axis=1)[:, None] * tang
    a /= np.linalg.norm(a, axis=1)[:, None]
    b = np.cross(tang, a)
    g = np.arange(-half, half + 1e-6, gs)
    gx, gy = np.meshgrid(g, g)
    Q = (pts[:, None, :] + a[:, None, :] * gx.ravel()[None, :, None]
         + b[:, None, :] * gy.ravel()[None, :, None]).reshape(-1, 3)
    tree = cKDTree(pa)
    dd, idx = tree.query(Q, k=int(p['k_neighbors']), workers=-1)
    clr = np.min(dd - RAD[idx], axis=1)
    clr = np.where(clr > p['cap_A'], 0., np.clip(clr, 0, None))
    M = clr.reshape(len(pts), gx.size)
    bx = M.argmax(axis=1)
    best = pts + a * gx.ravel()[bx][:, None] + b * gy.ravel()[bx][:, None]
    return pts, M.max(axis=1), best, tree


def fixed_axis_probe(pa, RAD, cxy, cfg):
    """Straight-Z cross-check probe (sensitivity control, NOT the primary method)."""
    p = probe_params(cfg)
    zc = float(cfg['reference']['membrane_center_A'])
    zs = np.arange(-p['z_half_axis_A'], p['z_half_axis_A'] + 1e-6, p['z_step_axis_A']) + zc
    g = np.arange(-p['xy_half_axis_A'], p['xy_half_axis_A'] + 1e-6, p['xy_step_axis_A'])
    gx, gy = np.meshgrid(g, g)
    pts = np.column_stack([np.tile(gx.ravel() + cxy[0], len(zs)),
                           np.tile(gy.ravel() + cxy[1], len(zs)),
                           np.repeat(zs, gx.size)])
    tree = cKDTree(pa)
    dd, idx = tree.query(pts, k=int(p['k_neighbors']), workers=-1)
    clr = np.min(dd - RAD[idx], axis=1)
    clr = np.where(clr > p['cap_A'], 0., np.clip(clr, 0, None))
    M = clr.reshape(len(zs), gx.size)
    bx = M.argmax(axis=1)
    best = np.column_stack([gx.ravel()[bx] + cxy[0], gy.ravel()[bx] + cxy[1]])
    return zs - zc, M.max(axis=1), best, tree


def lining_residues(tree, pts, R, best, RESIDX, mask, extra):
    """Residue indices whose heavy atoms lie within R+extra of the centreline points."""
    ii = np.where(mask)[0]
    if not len(ii):
        return np.array([], dtype=int)
    nb = tree.query_ball_point(best[ii], R[ii] + extra)
    out = set()
    for k in nb:
        if k:
            out.update(RESIDX[k])
    return np.array(sorted(out), dtype=int)


def physchem(SC, ridx, key, RES_OF_RES):
    if not len(ridx):
        return np.nan
    return float(np.nanmean([SC[key].get(RES_OF_RES[i], np.nan) for i in ridx]))


def fractions(ridx, RES_OF_RES, cfg):
    sc = scale_params(cfg)
    acidic, his = set(sc['acidic']), set(sc['his'])
    n = len(ridx)
    if not n:
        return (np.nan,) * 5
    ac = sum(RES_OF_RES[i] in acidic for i in ridx)
    hi = sum(RES_OF_RES[i] in his for i in ridx)
    cy = sum(RES_OF_RES[i] == 'CYS' for i in ridx)
    return ac / n, hi / n, (ac + hi) / n, cy / n, n


# ------------------------------------------------------------------ the five metrics
def metric_row(cfg, SC, pts, R, best, tree, RES_OF_RES, ID_OF_RES, RESIDX,
               cond, frame, pore, time_ns, tag=''):
    """Compute all five metrics for one (pore, frame). See references/methodology.md."""
    p = probe_params(cfg)
    zc = float(cfg['reference']['membrane_center_A'])
    zz = pts[:, 2] - zc
    core = np.abs(zz) <= p['core_A']
    if core.sum() < 5:
        core = np.abs(zz) <= p['core_A'] + 3
    vest = (np.abs(zz) > p['core_A']) & (np.abs(zz) <= p['vest_outer_A'])
    ib = np.where(core)[0][np.argmin(R[core])]
    iv = np.where(vest)[0][np.argmax(R[vest])] if vest.any() else int(np.argmax(R))
    bn_mask = (np.abs(zz - zz[ib]) <= p['bn_slab_A']) & core
    bn_lin = lining_residues(tree, pts, R, best, RESIDX, bn_mask, p['lining_extra_A'])
    all_lin = lining_residues(tree, pts, R, best, RESIDX,
                              np.abs(zz) <= p['vest_outer_A'], p['lining_extra_A'])
    hy = physchem(SC, bn_lin, 'Hydropathy', RES_OF_RES)
    pol = physchem(SC, bn_lin, 'Polarity', RES_OF_RES)
    ac, hi, ah, cy, nl = fractions(bn_lin, RES_OF_RES, cfg)
    acA, hiA, ahA, cyA, nlA = fractions(all_lin, RES_OF_RES, cfg)
    return dict(
        体系=cond, 帧=frame, 孔=pore, 时间_ns=time_ns, 方法=tag or 'curved_path',
        疏水门=int(hy > p['hydropathy_gt'] and pol < p['polarity_lt']),
        瓶颈Hydropathy=hy, 瓶颈Polarity=pol,
        前庭最大半径_A=float(R[iv]), 瓶颈半径_A=float(R[ib]),
        瓶颈z_A=float(zz[ib]), 前庭z_A=float(zz[iv]),
        酸性_His衬里比例=ah, 酸性衬里比例=ac, His衬里比例=hi, Cys衬里比例=cy,
        瓶颈衬里残基数=int(nl), 全通道酸性_His比例=ahA, 全通道衬里残基数=nlA,
        核心中位半径_A=float(np.median(R[core])),
        核心贯通_1p40=float((R[core] >= p['open_radius_A']).mean()),
        核心贯通_0p69=float((R[core] >= p['bare_radius_A']).mean()),
        核心贯通_3p46=float((R[core] >= p['hydrated_radius_A']).mean()),
        瓶颈残基=';'.join(
            '%s%d%s' % (RES_OF_RES[i], ID_OF_RES[i], _chain_of(i, len(RES_OF_RES), cfg))
            for i in bn_lin)[:240],
    )


def _chain_of(i, n_res, cfg):
    """Optional chain letter for the lining-residue list (cosmetic, aids cross-checking)."""
    n_chains = int(cfg['reference'].get('n_chains', 1))
    if n_chains <= 1:
        return ''
    per = max(1, n_res // n_chains)
    return chr(ord('A') + min(n_chains - 1, i // per))


def accumulate_profile(acc, key, zz, R, zbins):
    ibin = np.clip(np.digitize(zz, zbins) - 1, 0, len(zbins) - 2)
    for k in range(len(zbins) - 1):
        m = ibin == k
        if m.any():
            acc[key][k, 0] += R[m].mean()
            acc[key][k, 1] += 1
    return acc


# ------------------------------------------------------------------ statistics
def block_bootstrap(df, key, labels, nblock=20, nboot=5000, seed=11):
    """Block bootstrap on the difference of block means (corrects temporal autocorrelation)."""
    rng = np.random.default_rng(seed)
    frames = np.sort(df['帧'].unique())
    blocks = np.array_split(frames, nblock)
    out = {}
    for c in labels:
        sub = df[df['体系'] == c].set_index('帧')[key]
        out[c] = np.array([sub.loc[b].mean() for b in blocks])
    diff = out[labels[0]] - out[labels[1]]
    boot = np.array([rng.choice(diff, size=nblock, replace=True).mean() for _ in range(nboot)])
    lo, hi = np.percentile(boot, [2.5, 97.5])
    pv = 2 * min((boot <= 0).mean(), (boot >= 0).mean())
    return dict(diff=float(diff.mean()), ci_lo=float(lo), ci_hi=float(hi),
                p=max(float(pv), 1 / nboot))


def paired_permutation(df, key, labels):
    """Exact sign-flip permutation on (time, pore)-matched pairs; for few snapshots."""
    p = df.pivot_table(index=['时间_ns', '孔'], columns='体系', values=key)
    d = (p[labels[0]] - p[labels[1]]).values
    n = len(d)
    obs = abs(d.mean())
    signs = np.array(list(itertools.product([-1, 1], repeat=n)))
    null = np.abs((signs * d).mean(1))
    w = stats.wilcoxon(p[labels[0]], p[labels[1]]) if n >= 6 else None
    return dict(n=n, mean_diff=float(d.mean()), sd_diff=float(d.std(ddof=1)),
                p_exact=float((null >= obs - 1e-12).mean()),
                wilcoxon_p=float(w.pvalue) if w else np.nan, nperm=len(signs))


def fisher_gate(df, labels):
    """Fisher exact on the 2x2 hydrophobic-gate counts over all pore-frames."""
    a = ((df['体系'] == labels[0]) & (df['疏水门'] == 1)).sum()
    b = ((df['体系'] == labels[0]) & (df['疏水门'] == 0)).sum()
    c = ((df['体系'] == labels[1]) & (df['疏水门'] == 1)).sum()
    d = ((df['体系'] == labels[1]) & (df['疏水门'] == 0)).sum()
    odds, pv = stats.fisher_exact([[a, b], [c, d]])
    return dict(a=int(a), b=int(b), c=int(c), d=int(d), odds=float(odds), p=float(pv),
                ni_frac=float(a / (a + b)), na_frac=float(c / (c + d)))


def mannwhitney(df, key, labels):
    a = df[df['体系'] == labels[0]][key].dropna().values
    b = df[df['体系'] == labels[1]][key].dropna().values
    u, pv = stats.mannwhitneyu(a, b, alternative='two-sided')
    return dict(U=float(u), p=float(pv), n_a=len(a), n_b=len(b),
                mean_a=float(a.mean()), mean_b=float(b.mean()),
                sd_a=float(a.std(ddof=1)), sd_b=float(b.std(ddof=1)),
                median_a=float(np.median(a)), median_b=float(np.median(b)),
                rank_biserial=float(2 * u / (len(a) * len(b)) - 1))


# ------------------------------------------------------------------ instant PDB helpers
def find_frames_by_time(cfg, times_ns):
    """Locate frames by REAL xtc timestamps; never assume frame == time/dt."""
    s = cfg['systems'][0]
    u = system_universe(cfg, s)
    tt = np.array([u.trajectory[i].time for i in range(len(u.trajectory))])
    return [int(np.argmin(np.abs(tt - t * 1000))) for t in times_ns], tt


def parse_gro_atomnames(gro, n):
    out = []
    with open(gro) as f:
        f.readline()
        f.readline()
        for _ in range(n):
            l = f.readline()
            out.append((int(l[0:5]), l[5:10].strip(), l[10:15].strip()))
    return out


def chain_template(path, names, n):
    ch = []
    if path and os.path.exists(path):
        with open(path) as f:
            for l in f:
                if l.startswith(('ATOM', 'HETATM')):
                    ch.append(l[21].strip() or 'A')
                    if len(ch) == n:
                        break
    if len(ch) == n:
        return ch
    ch, seen = [], set()
    for rid, _, _ in names:
        if rid in seen and 'B' not in ch:
            ch = ['B'] * len(ch)
        seen.add(rid)
        ch.append('B' if 'B' in ch else 'A')
    return ch


def element_of(name):
    s = name.lstrip('0123456789')
    return (s[0] if s else 'C').upper()


def write_pdb(path, names, chains, xyz, box, time_ps):
    with open(path, 'w') as f:
        f.write('REMARK    GENERATED FROM MD trajectory (instantaneous protein structure)\n')
        f.write('TITLE     channel protein, t= %.5f ps\n' % time_ps)
        f.write('REMARK    THIS IS A SIMULATION BOX\n')
        f.write('CRYST1%9.3f%9.3f%9.3f  90.00  90.00  90.00 P 1           1\n' % tuple(box))
        f.write('MODEL        1\n')
        for i, ((rid, rn, an), ch, p) in enumerate(zip(names, chains, xyz), 1):
            nm = (' ' + an[:3].ljust(3))[:4]
            f.write('ATOM  %5d %4s%1s%3s %1s%4d%1s   %8.3f%8.3f%8.3f%6.2f%6.2f          %2s\n' % (
                i, nm, ' ', rn[:3], ch, rid, ' ', p[0], p[1], p[2], 1.00, 0.00, element_of(an)))
        f.write('TER\nENDMDL\n')
