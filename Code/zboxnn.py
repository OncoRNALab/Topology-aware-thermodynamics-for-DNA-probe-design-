#!/usr/bin/env python3
"""
zboxnn.py -- command-line audit tool for topology-aware thermodynamic probe
scoring (Z_box,NN / S_ECI framework).

Audits one probe against two target windows (intended vs off-target) and
reports:

  - retained islands and edge-corrected cores (k threshold)
  - S_ECI        = sum over islands of (retained core)^2
  - Z_box,NN     = sum over islands of exp(-dG_NN(box, T, salt)/RT)
  - Z_max        = largest single Boltzmann term (dominant-island variant)
  - Z_noinit     = variant with per-box initiation removed
  - Z_loop       = variant with an extra loop-initiation penalty per island
                   (only when --loop-sigma is given)
  - log10(Z_on/Z_off) and dG_disc = -RT ln(Z_on/Z_off)  (kcal/mol;
    NEGATIVE dG_disc means the intended target is thermodynamically favoured)

Parameters (SantaLucia 2004 unified NN set; SantaLucia 1998 salt correction):
  dG(T,[Na+]) = dH - T_K * (dS + 0.368*(N-1)*ln[Na+]) / 1000
  dG < 0 favours hybridisation; more stable (longer) boxes get LARGER weights.

Usage:
  python zboxnn.py --probe ACCGTT... --target1 <intended window> \
      --target2 <off-target window> [--T 60] [--salt 1000] [--k 2] \
      [--loop-sigma 1.0] [--json]

Targets may be pasted in either orientation; the tool evaluates both
orientations and uses the one with the higher Z (the antiparallel binding
orientation), reporting which was used. Sequences: A/C/G/T (N counts as a
mismatch).

Stdlib only; no installation required. Python >= 3.7.
"""

import argparse
import json
import math
import sys

# ---------------------------------------------------------------------------
# Nearest-neighbour parameters (SantaLucia 2004 unified DNA set)
# ---------------------------------------------------------------------------

NN_PARAMS = {
    'AA': (-7.9, -22.2), 'AT': (-7.2, -20.4), 'TA': (-6.0, -16.9),
    'CA': (-8.5, -22.7), 'GT': (-8.4, -22.4), 'CT': (-7.8, -21.0),
    'GA': (-8.2, -22.2), 'CG': (-10.6, -27.2), 'GC': (-9.8, -24.4),
    'GG': (-8.0, -19.9),
}  # (dH kcal/mol, dS cal/(mol*K)) for the Watson-Crick dinucleotide step

INIT_GC = (0.1, -2.8)   # terminal G*C initiation  (dH, dS)
INIT_AT = (2.3, 4.1)    # terminal A*T initiation

R_GAS = 1.987           # cal/(mol*K)

_COMP = str.maketrans('ACGTacgt', 'TGCAtgca')


def revcomp(s):
    return s.translate(_COMP)[::-1]


def comp(s):
    return s.translate(_COMP)


# ---------------------------------------------------------------------------
# Core scoring
# ---------------------------------------------------------------------------

def identify_retained_islands(probe_seq, ref_pm, threshold=2):
    """Retained islands of a probe vs the PM reference probe (same strand).

    A position is matched when the probe base equals the PM reference base
    (i.e. the probe Watson-Crick pairs with the target there). Islands are
    runs of matches; the retained core removes mismatch-exposed edges
    (c_i = L_i - e_i). Islands with core < threshold are dropped.
    """
    probe_seq = probe_seq.lower()
    ref_pm = ref_pm.lower()
    L = len(probe_seq)
    islands, start = [], None
    for i in range(L):
        ref_b = ref_pm[i] if i < len(ref_pm) else 'n'
        matched = (probe_seq[i] == ref_b)
        if matched and start is None:
            start = i
        elif not matched and start is not None:
            islands.append((start, i - 1))
            start = None
    if start is not None:
        islands.append((start, L - 1))

    retained = []
    for s, e in islands:
        length = e - s + 1
        edges = (1 if s > 0 else 0) + (1 if e < L - 1 else 0)
        core = max(0, length - edges)
        if core >= threshold:
            retained.append({
                'start': s + 1, 'end': e + 1, 'length': length,
                'edges': edges, 'retained_core': core,
                'box_seq': probe_seq[s:e + 1],
            })
    return retained


def box_dH_dS(box_seq, with_init=True):
    """dH (kcal/mol) and dS (cal/(mol*K)) of a perfectly matched box."""
    box = box_seq.upper()
    dH = dS = 0.0
    if with_init:
        for b in (box[0], box[-1]):
            h, s = INIT_GC if b in 'GC' else INIT_AT
            dH += h
            dS += s
    for i in range(len(box) - 1):
        step = box[i:i + 2]
        if step not in NN_PARAMS:
            step = revcomp(step)
        h, s = NN_PARAMS[step]
        dH += h
        dS += s
    return dH, dS


def dG_T(dH, dS, T_C, salt_mM, N):
    """dG(T, [Na+]) with the SantaLucia (1998) entropy salt correction."""
    T_K = T_C + 273.15
    dS_salt = 0.368 * max(N - 1, 1) * math.log(salt_mM / 1000.0)
    return dH - T_K * (dS + dS_salt) / 1000.0


def zbox_variants(islands, T_C, salt_mM, loop_sigma=None):
    """All Z_box variants for one probe-target comparison."""
    T_K = T_C + 273.15
    RT = R_GAS * T_K / 1000.0
    Z_full = Z_noinit = 0.0
    terms = []
    for isl in islands:
        seq = isl['box_seq']
        h0, s0 = box_dH_dS(seq, with_init=True)
        h1, s1 = box_dH_dS(seq, with_init=False)
        N = len(seq)
        z0 = math.exp(-dG_T(h0, s0, T_C, salt_mM, N) / RT)
        z1 = math.exp(-dG_T(h1, s1, T_C, salt_mM, N) / RT)
        Z_full += z0
        Z_noinit += z1
        terms.append(z0)
    Z_loop = None
    if loop_sigma is not None and islands:
        Z_loop = 0.0
        for isl in islands:
            seq = isl['box_seq']
            h0, s0 = box_dH_dS(seq, with_init=True)
            z = math.exp(-(dG_T(h0, s0, T_C, salt_mM, len(seq)) + loop_sigma) / RT)
            Z_loop += z
    return {
        'Z_full': Z_full,
        'Z_noinit': Z_noinit,
        'Z_max': max(terms) if terms else 0.0,
        'Z_loop': Z_loop,
        'Lmax': max((isl['length'] for isl in islands), default=0),
        'n_islands': len(islands),
        'S_ECI': sum(isl['retained_core'] ** 2 for isl in islands),
        'islands': islands,
    }


def score_vs_target(probe, target, T_C, salt_mM, k=2, loop_sigma=None):
    """Score probe vs one target window; auto-selects the binding
    orientation (the reference giving the higher Z_full). Accepts a true
    target window (5'->3'), in which case the antiparallel reference is
    revcomp(target), or a PM probe sequence, in which case the same-strand
    reference is the pasted sequence itself."""
    best = None
    for name, ref in (('revcomp', revcomp(target)),
                      ('complement', comp(target)),
                      ('same strand', target)):
        islands = identify_retained_islands(probe, ref, threshold=k)
        zv = zbox_variants(islands, T_C, salt_mM, loop_sigma=loop_sigma)
        if best is None or zv['Z_full'] > best['Z_full']:
            best = zv
            best['orientation'] = name
    return best


def audit_probe(probe, target_on, target_off, T_C=60, salt_mM=1000,
                k=2, loop_sigma=None):
    """Full single-probe audit: intended vs off-target window."""
    on = score_vs_target(probe, target_on, T_C, salt_mM, k, loop_sigma)
    off = score_vs_target(probe, target_off, T_C, salt_mM, k, loop_sigma)
    T_K = T_C + 273.15
    RT = R_GAS * T_K / 1000.0
    if on['Z_full'] == 0 and off['Z_full'] == 0:
        ratio = None  # no retained islands on either side: audit not informative
    elif off['Z_full'] == 0:
        ratio = float('inf')
    else:
        ratio = on['Z_full'] / off['Z_full']
    if ratio is None:
        log10_ratio = dg_disc = float('nan')
    elif math.isinf(ratio):
        log10_ratio = float('inf')
        dg_disc = float('-inf')
    else:
        log10_ratio = math.log10(ratio)
        dg_disc = -RT * math.log(ratio)
    return {
        'on': on, 'off': off,
        'log10_Zon_over_Zoff': log10_ratio,
        'dG_disc_kcal_mol': dg_disc,
        'RT_kcal_mol': RT,
    }


# ---------------------------------------------------------------------------
# Reporting
# ---------------------------------------------------------------------------

def fmt(x, nd=4):
    if isinstance(x, float):
        if math.isinf(x):
            return 'inf' if x > 0 else '-inf'
        return f'{x:.{nd}f}'
    return str(x)


def print_report(a, T_C, salt_mM, k, loop_sigma):
    for label, side in (('Intended target (on)', a['on']),
                        ('Off-target', a['off'])):
        print(f'--- {label} [aligned via {side["orientation"]}] ---')
        print(f'  retained islands : {side["n_islands"]}')
        for isl in side['islands']:
            print(f'    pos {isl["start"]:>3}-{isl["end"]:<3} '
                  f'len {isl["length"]:>2}  edges {isl["edges"]}  '
                  f'core {isl["retained_core"]:>2}  {isl["box_seq"].upper()}')
        print(f'  L_max            : {side["Lmax"]}')
        print(f'  S_ECI            : {fmt(side["S_ECI"])}')
        print(f'  Z_box,NN         : {fmt(side["Z_full"], 6)}')
        print(f'  Z_max (max-term) : {fmt(side["Z_max"], 6)}')
        print(f'  Z_noinit         : {fmt(side["Z_noinit"], 6)}')
        if loop_sigma is not None and side['Z_loop'] is not None:
            print(f'  Z_loop (sigma={loop_sigma:g} kcal/mol): '
                  f'{fmt(side["Z_loop"], 6)}')
        print()
    print('--- Discrimination ---')
    print(f'  log10(Z_on/Z_off) : {fmt(a["log10_Zon_over_Zoff"], 6)}')
    print(f'  dG_disc (kcal/mol): {fmt(a["dG_disc_kcal_mol"], 6)}')
    print('  Convention: NEGATIVE dG_disc = intended target favoured')
    print('  (Z_on > Z_off). |dG_disc| > ~1 kcal/mol is a strong margin '
          'at these panel sizes.')
    dg = a['dG_disc_kcal_mol']
    if math.isnan(dg):
        print('  NOTE: no retained islands under either target (raise T? '
              'lower k?): the audit is not informative.')
    else:
        verdict = ('FAVOURED' if dg < 0 else 'NOT favoured')
        print(f'  Intended target is {verdict} under this model '
              f'(T = {T_C:g} C, [Na+] = {salt_mM:g} mM, k = {k}).')


def main(argv=None):
    ap = argparse.ArgumentParser(
        description='Topology-aware thermodynamic audit of a single '
                    'DNA probe (Z_box,NN / S_ECI framework).')
    ap.add_argument('--probe', required=True, help='probe, 5\'->3\'')
    ap.add_argument('--target1', required=True,
                    help='intended (on-target) window, either orientation')
    ap.add_argument('--target2', required=True,
                    help='off-target window, either orientation')
    ap.add_argument('--T', type=float, default=60.0,
                    help='assay temperature in C (default 60)')
    ap.add_argument('--salt', type=float, default=1000.0,
                    help='monovalent salt concentration in mM (default 1000)')
    ap.add_argument('--k', type=int, default=2,
                    help='minimum retained core length (default 2)')
    ap.add_argument('--loop-sigma', type=float, default=None,
                    help='optional loop-initiation penalty per island '
                         '(kcal/mol); enables the Z_loop comparator')
    ap.add_argument('--json', action='store_true', help='machine-readable output')
    args = ap.parse_args(argv)

    def clean(s):
        s = ''.join(s.split()).upper()
        bad = set(s) - set('ACGTN')
        if bad:
            ap.error(f'invalid characters {sorted(bad)} in sequence')
        return s

    probe = clean(args.probe)
    t1, t2 = clean(args.target1), clean(args.target2)

    a = audit_probe(probe, t1, t2, T_C=args.T, salt_mM=args.salt, k=args.k,
                    loop_sigma=args.loop_sigma)
    if args.json:
        out = {
            'parameters': {'T_C': args.T, 'salt_mM': args.salt, 'k': args.k,
                           'loop_sigma': args.loop_sigma},
            'on_target': {kk: vv for kk, vv in a['on'].items()},
            'off_target': {kk: vv for kk, vv in a['off'].items()},
            'log10_Zon_over_Zoff': a['log10_Zon_over_Zoff'],
            'dG_disc_kcal_mol': a['dG_disc_kcal_mol'],
        }
        json.dump(out, sys.stdout, indent=2, default=str)
        print()
    else:
        print_report(a, args.T, args.salt, args.k, args.loop_sigma)


if __name__ == '__main__':
    main()
