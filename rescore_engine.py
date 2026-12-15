"""
Re-scoring engine for the PLOS ONE rework of the NAR manuscript.


Addresses referee points:
  R1.2  reformulated discrimination margin dGdisc = -RT ln(Z_on/Z_off) (kcal/mol)
  R1.3  max-term (dominant-island) variant + L_max, sign convention explicit
  R1.4  ensemble definition documented; optional loop-initiation variant
  R1.7  all dG evaluated at assay temperature; salt correction stated
  R2    mismatch-type-specific NN parameters (Allawi-SantaLucia) as alternative
  R3.1  internal-mismatch / terminal-mismatch energetics
  R3.3  initiation-term variant (initiation removed from internal boxes)

Conventions (stated once, per referee request):
  - dG < 0 favours hybridization. All NN parameters: SantaLucia 2004 unified set
    (identical to zbox_nn_compute.py). Salt: SantaLucia 1998 entropy correction,
    dS_salt = 0.368*(N-1)*ln[Na+] (M).
  - Z_box(k,T) = sum over retained islands (edge-corrected core >= k) of
    exp(-dG_NN(island,T)/RT), one term per island, each computed from the
    island's full sequence. Sign convention: since dG < 0, longer/more
    stable islands receive LARGER weights.
  - Alignment: probe and PM reference probe are on the same strand (NAR convention);
    retained islands = runs of identity vs the PM probe, edge-corrected cores >= k.
"""

import os as _os
import sys
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import numpy as np
import pandas as pd

from zbox_nn_compute import (NN_PARAMS, INIT_GC, INIT_AT, R_GAS,
                             identify_retained_islands)

# Allawi-SantaLucia internal mismatch parameters (Biopython DNA_IMM1, inosine removed)
from Bio.SeqUtils import MeltingTemp as MT
IMM1 = {k: v for k, v in MT.DNA_IMM1.items() if 'I' not in k}

COMP = str.maketrans('ACGT', 'TGCA')
def revcomp(s): return s.translate(COMP)[::-1]
def comp(s): return s.translate(COMP)


def _wc_step(top2):
    """Return (dH, dS) for a Watson-Crick step, resolving the 6 steps whose key
    is not among the 10 listed in NN_PARAMS via reverse complement."""
    p = NN_PARAMS.get(top2)
    if p is None:
        p = NN_PARAMS[revcomp(top2)]
    return p['dH'], p['dS']


def _mm_step(top2, bot2):
    """(dH, dS) for a general (possibly mismatched) NN step.
    top2: top-strand dinucleotide 5'->3'; bot2: bottom-strand 3'->5'."""
    if bot2 == comp(top2[0]) + comp(top2[1]):
        return _wc_step(top2)
    key = f'{top2}/{bot2}'
    if key in IMM1:
        return IMM1[key]
    key2 = f'{bot2[::-1]}/{top2[::-1]}'
    if key2 in IMM1:
        return IMM1[key2]
    # Tandem (double) mismatch step: no single-mismatch parameters exist.
    # Approximate as the Watson-Crick step of the target strand (documented
    # approximation; overestimates stability of doubly mismatched regions).
    return _wc_step(top2)


def duplex_dH_dS_mm(top, probe, skip_init=False):
    """Full-duplex dH (kcal/mol) and dS (cal/mol/K) with mismatch-aware NN steps.
    top: target-strand window 5'->3'; probe: oligo 5'->3' (antiparallel).
    skip_init: omit terminal initiation (R3.3 variant)."""
    L = len(top)
    dH = dS = 0.0
    if not skip_init:
        for b in (top[0], top[-1]):
            p = INIT_GC if b in 'GC' else INIT_AT
            dH += p['dH']; dS += p['dS']
    for i in range(L - 1):
        bot2 = probe[L - 1 - i] + probe[L - 2 - i]
        h, s = _mm_step(top[i:i + 2], bot2)
        dH += h; dS += s
    return dH, dS


def dG_T(dH, dS, T_C, salt_mM, N):
    """dG(T, [Na+]) = dH - T*(dS + 0.368*(N-1)*ln[Na+])/1000."""
    T_K = T_C + 273.15
    dS_salt = 0.368 * max(N - 1, 1) * np.log(salt_mM / 1000.0)
    return dH - T_K * (dS + dS_salt) / 1000.0


def box_dH_dS(box_seq, with_init=True):
    """dH/dS of a perfectly matched box; with_init=False for the R3.3 variant."""
    dH = dS = 0.0
    if with_init:
        for b in (box_seq[0], box_seq[-1]):
            p = INIT_GC if b.upper() in 'GC' else INIT_AT
            dH += p['dH']; dS += p['dS']
    for i in range(len(box_seq) - 1):
        h, s = _wc_step(box_seq[i:i + 2].upper())
        dH += h; dS += s
    return dH, dS


def probe_islands(probe, ref_pm, threshold=2):
    """Retained islands of a probe vs the PM reference (same-strand, NAR way)."""
    return identify_retained_islands(probe.lower(), ref_pm.lower(), threshold=threshold)


def zbox_variants(islands, T_C, salt_mM, loop_sigma=None):
    """Return dict of Z_box variants at (T, salt).
    full   : legacy (per-box initiation included)
    noinit : per-box initiation removed (R3.3)
    maxterm: single largest Boltzmann term (R1.3)
    loop   : each island pays an extra loop-initiation penalty loop_sigma
             (kcal/mol) for independently nucleating (R1.4 sensitivity)
    Also returns Lmax (longest island length) and n_islands.
    """
    T_K = T_C + 273.15
    RT = R_GAS * T_K / 1000.0
    Z_full = Z_noinit = 0.0
    terms_full = []
    for isl in islands:
        seq = isl['box_seq']
        h0, s0 = box_dH_dS(seq, with_init=True)
        h1, s1 = box_dH_dS(seq, with_init=False)
        N = len(seq)
        z0 = np.exp(-dG_T(h0, s0, T_C, salt_mM, N) / RT)
        z1 = np.exp(-dG_T(h1, s1, T_C, salt_mM, N) / RT)
        Z_full += z0; Z_noinit += z1
        terms_full.append(z0)
    Z_max = max(terms_full) if terms_full else 0.0
    Z_loop = np.nan
    if loop_sigma is not None and islands:
        Z_loop = 0.0
        for isl in islands:
            seq = isl['box_seq']
            h0, s0 = box_dH_dS(seq, with_init=True)
            z = np.exp(-(dG_T(h0, s0, T_C, salt_mM, len(seq)) + loop_sigma) / RT)
            Z_loop += z
    Lmax = max((isl['length'] for isl in islands), default=0)
    return dict(Z_full=Z_full, Z_noinit=Z_noinit, Z_max=Z_max,
                Z_loop=Z_loop, Lmax=Lmax, n_islands=len(islands))


def scalar_dG_full(probe, target_3p5p, T_C, salt_mM):
    """Scalar full-duplex dG at assay temperature with mismatch-aware NN steps
    (Allawi-SantaLucia internal mismatches; handles adjacent and terminal MMs).
    target_3p5p: target strand written 3'->5' (= complement of the PM probe)."""
    top = target_3p5p[::-1].upper()         # same strand written 5'->3' (plain reverse)
    pr = probe.upper()
    dH, dS = duplex_dH_dS_mm(top, pr)
    return dG_T(dH, dS, T_C, salt_mM, len(pr))


def scalar_dG_pm_only(probe, target_3p5p, T_C, salt_mM):
    """WC-only scalar dG: sums NN parameters along the target as if fully paired
    (ignores mismatches entirely). The strawman baseline named by the referees."""
    top = target_3p5p[::-1].upper()
    dH, dS = box_dH_dS(top, with_init=True)
    return dG_T(dH, dS, T_C, salt_mM, len(top))


def score_probe_pair(probe, mt_pm, wt_pm, T_C, salt_mM, k=2, loop_sigma=None):
    """Full score set for one probe against MT and WT targets at one condition.
    mt_pm / wt_pm: PM probe sequences (same strand as probe), 5'->3'.
    Returns dict of raw scores; ratios computed by the caller."""
    out = {}
    for allele, ref in (('MT', mt_pm), ('WT', wt_pm)):
        isl = probe_islands(probe, ref, threshold=k)
        zv = zbox_variants(isl, T_C, salt_mM, loop_sigma=loop_sigma)
        out[f'Zbox_{allele}'] = zv['Z_full']
        out[f'Zbox_noinit_{allele}'] = zv['Z_noinit']
        out[f'Zmax_{allele}'] = zv['Z_max']
        out[f'Zloop_{allele}'] = zv['Z_loop']
        out[f'Lmax_{allele}'] = zv['Lmax']
        out[f'n_isl_{allele}'] = zv['n_islands']
        out[f'S_ECI_{allele}'] = sum(i['retained_core'] ** 2 for i in isl)
        # scalar full-duplex dG, mismatch-aware (IMM1) and WC-only
        target_3p5p = compl_3p5p(ref)
        out[f'dGfull_{allele}'] = scalar_dG_full(probe, target_3p5p, T_C, salt_mM)
        out[f'dGpmonly_{allele}'] = scalar_dG_pm_only(probe, target_3p5p, T_C, salt_mM)
    return out


def compl_3p5p(pm_probe):
    """Target strand 3'->5' from a PM probe 5'->3' (plain complement)."""
    return comp(pm_probe.upper())


def safe_ratio(a, b):
    return a / b if b > 0 else np.inf


def ratios_from_scores(s):
    """All model ratios for one probe at one condition.
    Positive log-ratio = MT-preferring for every model (sign convention stated)."""
    RT = R_GAS * 310.15 / 1000.0  # only used for dGdisc conversion per condition
    r = {}
    r['log10_Zbox'] = np.log10(safe_ratio(s['Zbox_MT'], s['Zbox_WT']))
    r['log10_Zbox_noinit'] = np.log10(safe_ratio(s['Zbox_noinit_MT'], s['Zbox_noinit_WT']))
    r['log10_Zmax'] = np.log10(safe_ratio(s['Zmax_MT'], s['Zmax_WT']))
    r['log10_Zloop'] = np.log10(safe_ratio(s['Zloop_MT'], s['Zloop_WT']))
    r['log10_S_ECI'] = np.log10(safe_ratio(s['S_ECI_MT'], s['S_ECI_WT']))
    # discrimination free energy from the FULL Zbox (kcal/mol; MT minus WT)
    r['dGdisc_full'] = -RT * np.log(safe_ratio(s['Zbox_MT'], s['Zbox_WT']))
    r['dGdisc_max'] = -RT * np.log(safe_ratio(s['Zmax_MT'], s['Zmax_WT']))
    # scalar NN margins (kcal/mol): dG_WT - dG_MT (positive = MT more stable)
    r['ddG_imm1'] = s['dGfull_WT'] - s['dGfull_MT']
    r['ddG_pmonly'] = s['dGpmonly_WT'] - s['dGpmonly_MT']
    # longest retained island difference
    r['dLmax'] = s['Lmax_MT'] - s['Lmax_WT']
    return r
