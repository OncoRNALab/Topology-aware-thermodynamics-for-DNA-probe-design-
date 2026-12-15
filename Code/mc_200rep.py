"""Monte Carlo NN-parameter resampling for the Z_box,NN R2 claim (v14 check).

Uses exactly the master-table pipeline: probe_islands + box_dH_dS + dG_T.
Protocol A: each of the 12 NN parameters (10 WC steps + GC/AT initiation)
drawn once per replicate, delta ~ N(0, 0.1) kcal/mol, applied per occurrence.
Protocol B: independent delta per step occurrence (model-error propagation).
"""
import os as _os
import sys
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import numpy as np
import pandas as pd

ROOT = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))
from rescore_engine import probe_islands, dG_T, _wc_step, INIT_GC, INIT_AT

STEPS = ['AA','AT','TA','CA','GT','CT','GA','CG','GC','GG']

ms = pd.read_csv(f'{ROOT}/results/master_scores.csv')
RAW = {'KRAS': pd.read_csv(f'{ROOT}/data/KRAS_17mer.txt', sep='\t'),
       'BRAF': pd.read_csv(f'{ROOT}/data/BRAF_17mer.txt', sep='\t')}
PRIM = {'KRAS': (68, 1000), 'BRAF': (60, 1000)}


def pm_maps(df):
    mt = df[df['Probe_type'] == 'MT Probes'].groupby('SNV_position')['Sequence'].first().to_dict()
    wt = df[df['Probe_type'] == 'WT Probes'].groupby('SNV_position')['Sequence'].first().to_dict()
    return mt, wt


def island_counts(box_seq):
    """Counts over 10 WC steps + 2 initiation params for one island."""
    counts = np.zeros(12)
    for b in (box_seq[0], box_seq[-1]):
        counts[10 + (0 if b.upper() in 'GC' else 1)] += 1
    for i in range(len(box_seq) - 1):
        h, s = _wc_step(box_seq[i:i+2].upper())
        # resolve which key was used: match by (dH,dS)
        key = box_seq[i:i+2].upper()
        if key not in STEPS:
            key = key.translate(str.maketrans('ACGT','TGCA'))[::-1]
        counts[STEPS.index(key)] += 1
    return counts


def build_design(gene):
    T, salt = PRIM[gene]
    raw = RAW[gene]
    mt_pm_d, wt_pm_d = pm_maps(raw)
    sub = ms[(ms.target == gene) & (ms['T'] == T) & (ms.salt == salt)].dropna(subset=['measured'])
    probes = sub[['Probe_ID', 'Sequence', 'SNV_position']].drop_duplicates('Probe_ID')
    rows = []
    for _, p in probes.iterrows():
        probe = str(p['Sequence']).lower()
        snv = int(p['SNV_position'])
        rec = {'Probe_ID': p['Probe_ID'], 'measured': float(sub.loc[sub.Probe_ID == p['Probe_ID'], 'measured'].iloc[0])}
        for allele, pm in (('MT', mt_pm_d[snv]), ('WT', wt_pm_d[snv])):
            isl = probe_islands(probe, pm, threshold=2)
            C, Ns = [], []
            for i in isl:
                seq = i['box_seq'].upper()
                C.append(island_counts(seq))
                Ns.append(len(seq))
            C = np.array(C)
            rec[f'C_{allele}'] = C
            rec[f'N_{allele}'] = np.array(Ns)
        rows.append(rec)
    return rows, T, salt


def island_dG(counts, N, T_C, salt_mM, delta):
    """Island dG with per-parameter perturbation delta (12, kcal/mol at T)."""
    TK = T_C + 273.15
    # per-parameter dG at T: dG37-based? Use param dH,dS: dG_param(T)=dH-T*dS/1000
    params = []
    for k in STEPS:
        h, s = _wc_step(k + ('', ))[:2] if False else (None, None)
    # build param dG vector directly
    from rescore_engine import NN_PARAMS
    pdG = []
    for k in STEPS:
        p = NN_PARAMS.get(k) or NN_PARAMS[k.translate(str.maketrans('ACGT','TGCA'))[::-1]]
        pdG.append(p['dH'] - TK * p['dS'] / 1000.0)
    for init in (INIT_GC, INIT_AT):
        pdG.append(init['dH'] - TK * init['dS'] / 1000.0)
    pdG = np.array(pdG)
    base = counts @ (pdG + delta)
    dS_salt = 0.368 * max(N - 1, 1) * np.log(salt_mM / 1000.0)
    return base - TK * dS_salt / 1000.0


def margins(rows, T, salt, delta_per_probe=None):
    from rescore_engine import NN_PARAMS, R_GAS
    TK = T + 273.15
    RT = R_GAS * TK / 1000.0
    out_m, out_w = [], []
    for r_i, rec in enumerate(rows):
        z = {}
        for allele in ('MT', 'WT'):
            C = rec[f'C_{allele}']; N = rec[f'N_{allele}']
            tot = 0.0
            for j in range(len(C)):
                d = delta_per_probe[r_i] if delta_per_probe is not None else np.zeros(12)
                tot += np.exp(-island_dG(C[j], N[j], T, salt, d) / RT)
            z[allele] = tot
        out_m.append(np.log10(z['MT'] / z['WT']))
        out_w.append(0.0)
    return np.array(out_m)


def r2(x, y):
    s, i = np.polyfit(x, y, 1)
    return 1 - ((y - s*x - i)**2).sum() / ((y - y.mean())**2).sum()


def run(gene, protocol='A', nrep=200, seed=11):
    rows, T, salt = build_design(gene)
    y = np.array([r['measured'] for r in rows])
    m0 = margins(rows, T, salt)
    print(f"{gene}: nominal R2 {r2(m0, y):.4f} (check vs master log10_Zbox)")
    rng = np.random.default_rng(seed)
    r2s, sps = [], []
    for _ in range(nrep):
        if protocol == 'A':
            delta = rng.normal(0, 0.1, 12)
            m1 = margins(rows, T, salt, delta_per_probe=[delta] * len(rows))
        else:
            deltas = [rng.normal(0, 0.1, 12) for _ in rows]
            m1 = margins(rows, T, salt, delta_per_probe=deltas)
        r2s.append(r2(m1, y))
        sps.append(pd.Series(m0).corr(pd.Series(m1), method='spearman'))
    r2s = np.array(r2s)
    lo, hi = np.percentile(r2s, [2.5, 97.5])
    print(f"  protocol {protocol}: mean R2 {r2s.mean():.4f} 95% [{lo:.4f}, {hi:.4f}] "
          f"| Spearman vs nominal median {np.median(sps):.3f}")


if __name__ == '__main__':
    for gene in ['KRAS', 'BRAF']:
        run(gene, 'A')
