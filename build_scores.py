"""Build the master per-probe score table for the PLOS ONE rework.

One row per (target, probe, condition) with:
  - measured selectivity (log10 MT/WT normalized-count ratio, 100/0 vs 0/100)
  - published-model scores (S_ECI, Z_box legacy via zbox_nn_compute, published NN from S16)
  - reworked scores (rescore_engine): dGdisc, max-term, no-init, loop-penalty variants,
    IMM1 scalar dG, WC-only scalar dG, Lmax
  - published alpha/beta scalar NN (dg_model) recomputed at assay temperature
  - ViennaRNA ensemble duplex dG + MFE at assay temperature
"""
import os as _os
import sys
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import numpy as np
import pandas as pd

ROOT = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))

from zbox_nn_compute import compute_all_scores
from rescore_engine import score_probe_pair, ratios_from_scores, compl_3p5p, revcomp
from dg_model import DG_model
import ViennaRNA as RNA

S16 = pd.read_csv(f'{ROOT}/data/published_per_probe_scatter.csv')
RAW = {'KRAS': pd.read_csv(f'{ROOT}/data/KRAS_17mer.txt', sep='\t'),
       'BRAF': pd.read_csv(f'{ROOT}/data/BRAF_17mer.txt', sep='\t')}
END = {'KRAS': pd.read_csv(f'{ROOT}/data/endpoints_KRAS.csv'),
       'BRAF': pd.read_csv(f'{ROOT}/data/endpoints_BRAF.csv')}
T_SALT = {'KRAS': [(t, s) for t in (58, 60, 62, 64, 66, 68) for s in (600, 1000)],
          'BRAF': [(t, 1000) for t in (52, 56, 60, 64)]}
PRIMARY = {'KRAS': (68, 1000), 'BRAF': (60, 1000)}
SALT_M = {600: (0.6, 0.0), 1000: (1.0, 0.0)}


def pm_maps(df):
    mt = df[df['Probe_type'] == 'MT Probes'].groupby('SNV_position')['Sequence'].first().to_dict()
    wt = df[df['Probe_type'] == 'WT Probes'].groupby('SNV_position')['Sequence'].first().to_dict()
    return mt, wt


def main():
    out = []
    for target in ['KRAS', 'BRAF']:
        raw, end = RAW[target], END[target]
        mt_pm_d, wt_pm_d = pm_maps(raw)
        probes = S16[S16.target == target][['Probe_ID', 'Sequence', 'SNV_position', 'log10_NN_ratio']].drop_duplicates('Probe_ID')
        pub = S16[S16.target == target].set_index('Probe_ID')
        for (T, salt) in T_SALT[target]:
            e = end[(end.salt == salt) & (end.temperature == f'{T}°C')].set_index('Probe_ID')
            RNA.cvar.temperature = float(T)
            for _, p in probes.iterrows():
                pid = p['Probe_ID']
                if pid not in e.index:
                    continue
                probe = str(p['Sequence']).lower()
                snv = int(p['SNV_position'])
                mt_pm, wt_pm = mt_pm_d[snv], wt_pm_d[snv]
                s = score_probe_pair(probe, mt_pm, wt_pm, T, salt, k=2, loop_sigma=4.0)
                r = ratios_from_scores(s)
                # published-model recomputation (legacy module, as in NAR)
                sc_pub = compute_all_scores(probe, mt_pm.lower(), wt_pm.lower(),
                                            temperature_C=T, salt_mM=salt, threshold=2)
                # published alpha/beta scalar NN at assay temperature
                dg_mt_ab = DG_model(probe.upper(), compl_3p5p(mt_pm), T + 273.15,
                                    Salt=SALT_M[salt], edges=True, MMinteraction=True)
                dg_wt_ab = DG_model(probe.upper(), compl_3p5p(wt_pm), T + 273.15,
                                    Salt=SALT_M[salt], edges=True, MMinteraction=True)
                # ViennaRNA ensemble
                ens = {}
                for allele, pm in (('MT', mt_pm), ('WT', wt_pm)):
                    tgt5 = revcomp(pm.upper())
                    fc = RNA.fold_compound(probe.upper() + '&' + tgt5)
                    ens[f'ens_{allele}'] = fc.pf()[1]
                    ens[f'mfe_{allele}'] = fc.mfe()[1]
                out.append(dict(
                    target=target, Probe_ID=pid, Sequence=p['Sequence'], SNV_position=snv,
                    probe_type=pub.loc[pid, 'probe_type'],
                    T=T, salt=salt,
                    measured=np.log10(e.loc[pid, 'measured_ratio']) if np.isfinite(e.loc[pid, 'measured_ratio']) and e.loc[pid, 'measured_ratio'] > 0 else np.nan,
                    **{f'pub_{k}': v for k, v in dict(
                        S_ECI=np.log10(sc_pub['S_ECI_MT'] / max(sc_pub['S_ECI_WT'], 1e-300)),
                        Zbox=np.log10(sc_pub['Zbox_MT'] / max(sc_pub['Zbox_WT'], 1e-300))).items()},
                    NN_published=p['log10_NN_ratio'],
                    ddG_ab_WTminusMT=(dg_wt_ab - dg_mt_ab) if (np.isfinite(dg_mt_ab) and np.isfinite(dg_wt_ab)) else np.nan,
                    **r, **ens))
        print(f'{target} done', flush=True)
    df = pd.DataFrame(out)
    df.to_csv(f'{ROOT}/results/master_scores.csv', index=False)
    print('Saved', df.shape)


if __name__ == '__main__':
    main()
