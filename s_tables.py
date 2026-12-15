"""Build the computed supplementary tables (S1, S3, S11, S12, S13, S14, S15, S19)
from results/master_scores.csv and the raw panel data.

Canonical folding value: ViennaRNA 2.8, DNA Mathews-2004 parameters,
RNA.duplexfold (free alignment), at assay temperature. The per-probe folding
margins at the primary conditions are recomputed here from data/duplex_pairs.txt
(probe/target pairs, MT and WT lines interleaved per probe); the margin is
e(WT) - e(MT), sign-corrected to correlate positively with the measurement.
Engine margins for the independent-implementation comparison (primer3,
RNAstructure) were precomputed with primer3-py 2.4.0 and RNAstructure 6.6 and
are shipped in results/verification/; UNAFold values are as reported by the
original authors (not recomputable here).

Run from the repository root:  python3 code/s_tables.py
"""
import os as _os
import sys
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import numpy as np
import pandas as pd
import RNA
from scipy import stats

ROOT = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))
from rescore_engine import probe_islands, dG_T, box_dH_dS, R_GAS

ms = pd.read_csv(f'{ROOT}/results/master_scores.csv')
RAW = {'KRAS': pd.read_csv(f'{ROOT}/data/KRAS_17mer.txt', sep='\t'),
       'BRAF': pd.read_csv(f'{ROOT}/data/BRAF_17mer.txt', sep='\t')}
PRIM = {'KRAS': (68, 1000), 'BRAF': (60, 1000)}
OUT = f'{ROOT}/results/supplementary'
import os; os.makedirs(OUT, exist_ok=True)

STEPS = ['AA','AT','TA','CA','GT','CT','GA','CG','GC','GG']
COMP = str.maketrans('ACGT','TGCA')


def pm_maps(df):
    mt = df[df['Probe_type'] == 'MT Probes'].groupby('SNV_position')['Sequence'].first().to_dict()
    wt = df[df['Probe_type'] == 'WT Probes'].groupby('SNV_position')['Sequence'].first().to_dict()
    return mt, wt


def vienna_primary_margins(gene, T):
    """Per-probe ViennaRNA duplexfold margins (log10-scale discriminator
    proxy) at the primary condition, from data/duplex_pairs.txt."""
    pairs = [l.split() for l in open(f'{ROOT}/data/duplex_pairs.txt') if l.strip()]
    n_half = len(pairs) // 2
    idxs = range(0, n_half) if gene == 'KRAS' else range(n_half, len(pairs))
    RNA.params_load_DNA_Mathews2004()
    RNA.cvar.temperature = float(T)
    probes = [pairs[i][0] for i in idxs][::2]
    e = np.array([RNA.duplexfold(pairs[i][0].upper(), pairs[i][1].upper()).energy
                  for i in idxs]).reshape(-1, 2)
    fm = pd.DataFrame({'Sequence': probes, 'margin': e[:, 1] - e[:, 0]})
    return fm


def vienna_table(gene, T, salt):
    """ViennaRNA margins merged with measured selectivity, sign-corrected."""
    sub = ms[(ms.target == gene) & (ms['T'] == T) & (ms.salt == salt)].dropna(subset=['measured'])
    fm = vienna_primary_margins(gene, T)
    m = sub.merge(fm, on='Sequence')
    if m.margin.corr(m.measured) < 0:
        m['margin'] = -m.margin
    return m[['Probe_ID', 'measured', 'margin']].dropna()


def zbox_from_islands(islands, T, salt, mode='full', trim=0, side='both'):
    TK = T + 273.15; RT = R_GAS * TK / 1000.0
    Z = 0.0
    best = 0.0
    for isl in islands:
        seq = isl['box_seq'].upper()
        if trim and len(seq) > 2*trim and side == 'both':
            seq = seq[trim:len(seq)-trim]
        elif trim and len(seq) > trim:
            seq = seq[trim:] if side == 'first' else seq[:len(seq)-trim]
        h0, s0 = box_dH_dS(seq, with_init=(mode != 'noinit'))
        z = np.exp(-dG_T(h0, s0, T, salt, len(seq)) / RT)
        if mode == 'maxterm':
            best = max(best, z)
        else:
            Z += z
    return best if mode == 'maxterm' else Z


def margin_series(gene, T, salt, mode='full', trim=0, side='both', use_master_col=None):
    """log10 margin series aligned to the primary-condition probe set."""
    sub = ms[(ms.target == gene) & (ms['T'] == T) & (ms.salt == salt)].dropna(subset=['measured'])
    if use_master_col:
        return sub[['Probe_ID','measured']].assign(m=sub[use_master_col]).dropna()
    raw = RAW[gene]
    mt_d, wt_d = pm_maps(raw)
    probes = sub[['Probe_ID','Sequence','SNV_position']].drop_duplicates('Probe_ID')
    rows = []
    for _, p in probes.iterrows():
        probe = str(p['Sequence']).lower()
        snv = int(p['SNV_position'])
        z = {}
        for allele, pm in (('MT', mt_d[snv]), ('WT', wt_d[snv])):
            isl = probe_islands(probe, pm, threshold=2)
            z[allele] = zbox_from_islands(isl, T, salt, mode=mode, trim=trim, side=side)
        rows.append((p['Probe_ID'], float(sub.loc[sub.Probe_ID==p['Probe_ID'],'measured'].iloc[0]),
                     np.log10(z['MT']/z['WT']) if z['MT'] > 0 and z['WT'] > 0 else np.nan))
    return pd.DataFrame(rows, columns=['Probe_ID','measured','m'])


def r2(x, y):
    x = np.asarray(x, float); y = np.asarray(y, float)
    s, i = np.polyfit(x, y, 1)
    return 1 - ((y - s*x - i)**2).sum() / ((y - y.mean())**2).sum(), s


def slope(x, y):
    return np.polyfit(x, y, 1)[0]


# ---------------- S1: sensitivity ----------------
# Each row states in plain language what the variant tests; values are unchanged.
S1_TESTS = {
    'nominal': 'Reference score as used in the manuscript (initiation charged once per retained island)',
    'maxterm': 'Is the island sum needed? Keeps only the single most stable retained island',
    'noinit': 'Where the initiation penalty is charged: once per probe-target pair instead of once per island',
    'fray1_first': 'Terminal fraying: the outermost base pair at the SNV-proximal island end is discounted',
    'fray1_last': 'Terminal fraying: the outermost base pair at the SNV-distal island end is discounted',
    'fray1_both': 'Terminal fraying: the outermost base pair at both island ends is discounted',
    'fray2_both': 'Terminal fraying: the two outermost base pairs at both island ends are discounted',
    'fray3_both': 'Terminal fraying: the three outermost base pairs at both island ends are discounted',
    'fray4_both': 'Terminal fraying: the four outermost base pairs at both island ends are discounted',
}
rows = []
for gene, T in [('KRAS', 68), ('BRAF', 60)]:
    salt = 1000
    nom = margin_series(gene, T, salt)
    y = nom.measured.values; m0 = nom.m.values
    r2n, s0 = r2(m0, y)
    sp = lambda a, b: pd.Series(a).corr(pd.Series(b), method='spearman')
    rows.append(dict(gene=gene, what_the_variant_tests=S1_TESTS['nominal'],
                     variant='nominal (initiation once per retained island)', R2=round(r2n,4),
                     calibration_slope=round(slope(m0,y),3), spearman_rank_vs_nominal=1.0))
    # max-term (truncated)
    mx = margin_series(gene, T, salt, mode='maxterm')
    r2m, _ = r2(mx.m, mx.measured)
    rows.append(dict(gene=gene, what_the_variant_tests=S1_TESTS['maxterm'],
                     variant='largest retained box only (max-term)', R2=round(r2m,4),
                     calibration_slope=round(slope(mx.m,mx.measured),3),
                     spearman_rank_vs_nominal=round(sp(m0,mx.m),4)))
    # no-init
    ni = margin_series(gene, T, salt, mode='noinit')
    r2i, _ = r2(ni.m, ni.measured)
    rows.append(dict(gene=gene, what_the_variant_tests=S1_TESTS['noinit'],
                     variant='initiation once per duplex (no per-island initiation)', R2=round(r2i,4),
                     calibration_slope=round(slope(ni.m,ni.measured),3),
                     spearman_rank_vs_nominal=round(sp(m0,ni.m),4)))
    # terminal discounts: one position at the SNV-proximal end, at the distal
    # end, at both ends; then two to four positions at both ends
    side_lbl = {'first': 'SNV-proximal end', 'last': 'SNV-distal end', 'both': 'both ends'}
    for d, sd, lbl in [(1,'first',1),(1,'last',1),(1,'both',1),(2,'both',2),(3,'both',3),(4,'both',4)]:
        tr = margin_series(gene, T, salt, trim=d, side=sd)
        r2t, _ = r2(tr.m, tr.measured)
        unit = 'base pair' if lbl == 1 else 'base pairs'
        key = f'fray{lbl}_{sd}'
        rows.append(dict(gene=gene, what_the_variant_tests=S1_TESTS[key],
                         variant=f'terminal-fraying discount of {lbl} {unit} ({side_lbl[sd]})',
                         R2=round(r2t,4), calibration_slope=round(slope(tr.m,tr.measured),3),
                         spearman_rank_vs_nominal=round(sp(m0,tr.m),4)))
s1a = pd.DataFrame(rows)
s1a.to_csv(f'{OUT}/S1_sensitivity_partA.csv', index=False)
print("S1 part A done")

# ---------------- S1 Part B: NN parameter resampling (200 replicates) ----------------
from mc_200rep import build_design, margins, r2 as r2_mc
rows = []
for gene in ['KRAS', 'BRAF']:
    rows_t, T, salt = build_design(gene)
    y = np.array([r['measured'] for r in rows_t])
    m0 = margins(rows_t, T, salt)
    rng = np.random.default_rng(11)
    r2s, sps = [], []
    for _ in range(200):
        delta = rng.normal(0, 0.1, 12)
        m1 = margins(rows_t, T, salt, delta_per_probe=[delta] * len(rows_t))
        r2s.append(r2_mc(m1, y)); sps.append(pd.Series(m0).corr(pd.Series(m1), method='spearman'))
    r2s = np.array(r2s)
    lo, hi = np.percentile(r2s, [2.5, 97.5])
    rows.append(dict(gene=gene, n_replicates=200, applied_uncertainty_kcal_per_motif=0.1,
                     nominal_R2=round(r2_mc(m0, y), 4), mean_R2_over_replicates=round(r2s.mean(), 4),
                     ci95_lower=round(lo, 4), ci95_upper=round(hi, 4),
                     median_spearman_rank_vs_nominal=round(float(np.median(sps)), 4)))
    print('S1B', gene, rows[-1])
pd.DataFrame(rows).to_csv(f'{OUT}/S1_sensitivity_partB_resampling.csv', index=False)

# ---------------- S3: independent implementations ----------------
p3 = pd.read_csv(f'{ROOT}/results/verification/primer3_dG.csv')
piv = p3.pivot_table(index=['target','Probe_ID'], columns='allele', values='dG').reset_index()
piv['p3'] = piv['WT'] - piv['MT']
rowsA, rowsB = [], []
margins_by_engine = {}
for gene, T in [('KRAS', 68), ('BRAF', 60)]:
    sub = ms[(ms.target == gene) & (ms['T'] == T) & (ms.salt == 1000)].dropna(subset=['measured'])
    vd = vienna_table(gene, T, 1000)
    eng = {
        'ViennaRNA 2.8 (DNA params, free alignment)': vd,
        'primer3 thermodynamic alignment': sub[['Probe_ID','measured']].merge(piv[piv.target==gene][['Probe_ID','p3']], on='Probe_ID').rename(columns={'p3':'margin'}),
        'RNAstructure DuplexFold': pd.read_csv(f'{ROOT}/results/verification/duplexfold_{gene}_margins.csv')[['Probe_ID','margin','measured']],
    }
    for name, df in eng.items():
        df = df.dropna(subset=['margin']).copy()
        # harmonise margin signs: positive = MT-preferring, i.e. correlate
        # positively with the measured log10 selectivity (R^2 is sign-invariant;
        # the harmonisation matters only for the pairwise agreement in part B)
        if df.margin.corr(df.measured) < 0:
            df['margin'] = -df.margin
        r2e, _ = r2(df.margin, df.measured)
        # bootstrap percentile CI for the program's R2 (2,000 resamples)
        v, yv = df.margin.values, df.measured.values
        nna = len(v)
        idx_all = np.arange(nna)
        rng_e = np.random.default_rng(42)
        r2b = []
        for _ in range(2000):
            ii = rng_e.integers(0, nna, nna)
            yb = yv[ii]
            r2b.append(r2(v[ii], yb)[0])
        lo_e, hi_e = np.percentile(r2b, [2.5, 97.5])
        ndistinct = df.margin.round(6).nunique()
        modal = df.margin.round(6).value_counts().iloc[0] / len(df) * 100
        rowsA.append(dict(gene=gene, program=name, R2=round(r2e, 4), n=len(df),
                          distinct_values=ndistinct, modal_share_pct=round(modal, 1),
                          ci_lower=round(float(lo_e), 4), ci_upper=round(float(hi_e), 4),
                          source='recomputed' if 'UNAFold' not in name else 'as reported'))
        margins_by_engine[(gene, name)] = df.set_index('Probe_ID').margin
    # UNAFold: values reported by the authors, not verifiable here
    rowsA.append(dict(gene=gene, program='UNAFold hybrid-min (OligoArrayAux)', R2=np.nan, n=np.nan,
                      distinct_values=np.nan, modal_share_pct=np.nan, source='as reported (not verified)'))
    # published dG_NN column: R2 and bootstrap CI on the same probe set
    subc = ms[(ms.target == gene) & (ms['T'] == T) & (ms.salt == 1000)].dropna(
        subset=['measured', 'NN_published'])
    vc, yc = subc.NN_published.values, subc.measured.values
    r2c0, _ = r2(vc, yc)
    rng_c = np.random.default_rng(42)
    r2cb = []
    for _ in range(2000):
        ii = rng_c.integers(0, len(vc), len(vc))
        r2cb.append(r2(vc[ii], yc[ii])[0])
    lo_c, hi_c = np.percentile(r2cb, [2.5, 97.5])
    rowsA.append(dict(gene=gene, program='published scalar NN (the dG_NN column distributed with the panel)',
                      R2=round(r2c0, 4), n=len(vc), distinct_values=np.nan,
                      modal_share_pct=np.nan, ci_lower=round(float(lo_c), 4),
                      ci_upper=round(float(hi_c), 4), source='recomputed'))
    # melting temperature: mismatch-aware NN Tm (IMM1 dH/dS, SantaLucia salt
    # correction, Ct = 250 nM), margin = Tm(MT target) - Tm(WT target)
    from rescore_engine import duplex_dH_dS_mm, compl_3p5p
    raw = RAW[gene]
    d1000 = raw[raw.Salt == 1000]
    mt_pm_d = d1000[d1000['Probe_type'] == 'MT Probes'].groupby('SNV_position')['Sequence'].first().to_dict()
    wt_pm_d = d1000[d1000['Probe_type'] == 'WT Probes'].groupby('SNV_position')['Sequence'].first().to_dict()
    def tm(probe, target_3p5p, salt_mM=1000, Ct_nM=250):
        top = target_3p5p[::-1].upper()
        dH, dS = duplex_dH_dS_mm(top, probe.upper())
        dS_salt = dS + 0.368 * (len(top) - 1) * np.log(salt_mM / 1000.0)
        return dH*1000.0/(dS_salt + R_GAS*np.log(Ct_nM/4.0)) - 273.15
    sub_tm = ms[(ms.target == gene) & (ms['T'] == T) & (ms.salt == 1000)].dropna(subset=['measured']).copy()
    tmt = {s: compl_3p5p(mt_pm_d[s].upper()) for s in mt_pm_d}
    twt = {s: compl_3p5p(wt_pm_d[s].upper()) for s in wt_pm_d}
    sub_tm['tmm'] = [tm(p.upper(), tmt[s]) - tm(p.upper(), twt[s])
                     for s, p in zip(sub_tm.SNV_position, sub_tm.Sequence)]
    ok = np.isfinite(sub_tm.tmm)
    r2t, _ = r2(sub_tm.tmm[ok].values, sub_tm.measured[ok].values)
    rowsA.append(dict(gene=gene, program='melting temperature (NN internal-mismatch tables)',
                      R2=round(r2t, 4), n=int(ok.sum()), distinct_values=np.nan,
                      modal_share_pct=np.nan, source='recomputed'))
s3a = pd.DataFrame(rowsA)
# pairwise agreement
names = list(eng.keys())
for gene in ['KRAS', 'BRAF']:
    for i in range(len(names)):
        for j in range(i+1, len(names)):
            a, b = margins_by_engine[(gene, names[i])], margins_by_engine[(gene, names[j])]
            common = a.index.intersection(b.index)
            sp = stats.spearmanr(a[common], b[common]).statistic
            pe = np.corrcoef(a[common], b[common])[0,1]
            rowsB.append(dict(gene=gene, program_1=names[i], program_2=names[j],
                              spearman=round(float(sp), 3), pearson=round(float(pe), 3)))
pd.DataFrame(rowsA).to_csv(f'{OUT}/S6_implementations_partA.csv', index=False)
pd.DataFrame(rowsB).to_csv(f'{OUT}/S6_implementations_partB_pairwise.csv', index=False)

# ---- S3 part C: reproduction of the panel's distributed scalar DGNN column ----
# The published scalar NN model (dg_model) is rerun as a WT-minus-MT margin at
# the primary conditions under each combination of its optional corrections and
# compared with the distributed column (NN_published); the folding-program
# margins are compared with the same column for reference.
from dg_model import DG_model
from rescore_engine import compl_3p5p
combos = [
    ('published scalar NN, no corrections', {}),
    ('published scalar NN, + helix initiation', {'init': True}),
    ('published scalar NN, + A/T-end correction', {'ATend_correction': True}),
    ('published scalar NN, + edge terms', {'edges': True}),
    ('published scalar NN, + mismatch interaction', {'MMinteraction': True}),
    ('published scalar NN, edge + mismatch interaction', {'edges': True, 'MMinteraction': True}),
    ('published scalar NN, all corrections', {'init': True, 'ATend_correction': True,
                                              'edges': True, 'MMinteraction': True}),
]
rowsC = []
for gene, T in [('KRAS', 68), ('BRAF', 60)]:
    raw = RAW[gene]
    d1000 = raw[raw.Salt == 1000]
    mt_pm_d = d1000[d1000['Probe_type'] == 'MT Probes'].groupby('SNV_position')['Sequence'].first().to_dict()
    wt_pm_d = d1000[d1000['Probe_type'] == 'WT Probes'].groupby('SNV_position')['Sequence'].first().to_dict()
    sub = ms[(ms.target == gene) & (ms['T'] == T) & (ms.salt == 1000)].dropna(subset=['NN_published'])
    dg = {c: {'mt': {}, 'wt': {}} for c, _ in combos}
    for snv in sub.SNV_position.unique():
        t_mt, t_wt = compl_3p5p(mt_pm_d[snv].upper()), compl_3p5p(wt_pm_d[snv].upper())
        seqs = sub[sub.SNV_position == snv].Sequence.unique()
        for c, flags in combos:
            dg[c]['mt'][snv] = {p: DG_model(p, t_mt, T + 273.15, Salt=(1.0, 0.0), **flags) for p in seqs}
            dg[c]['wt'][snv] = {p: DG_model(p, t_wt, T + 273.15, Salt=(1.0, 0.0), **flags) for p in seqs}
    for c, flags in combos:
        m = sub.copy()
        m['repro'] = [dg[c]['wt'][s][p] - dg[c]['mt'][s][p] for s, p in zip(m.SNV_position, m.Sequence)]
        ok = np.isfinite(m.repro) & np.isfinite(m.NN_published)
        sp = float(stats.spearmanr(m.repro[ok], m.NN_published[ok]).statistic)
        pe = float(np.corrcoef(m.repro[ok], m.NN_published[ok])[0, 1])
        rowsC.append(dict(gene=gene, comparison=c, n=int(ok.sum()),
                          spearman_vs_scalar_column=round(sp, 3),
                          pearson_vs_scalar_column=round(pe, 4)))
    for name, col in [('ViennaRNA 2.8 duplexfold margins', None),
                      ('primer3 thermodynamic alignment margins', 'p3'),
                      ('RNAstructure DuplexFold margins', None)]:
        if col == 'p3':
            pv = pd.read_csv(f'{ROOT}/results/verification/primer3_dG.csv')
            pv = pv.pivot_table(index=['target', 'Probe_ID'], columns='allele', values='dG').reset_index()
            pv['p3'] = pv['WT'] - pv['MT']
            mm = sub.set_index('Probe_ID').join(pv[pv.target == gene].set_index('Probe_ID')['p3']).dropna()
            v = mm.p3.values
        elif name.startswith('ViennaRNA'):
            vd = vienna_table(gene, T, 1000)
            mm = sub.set_index('Probe_ID').join(vd.set_index('Probe_ID')['margin']).dropna()
            v = mm.margin.values
        else:
            rf = pd.read_csv(f'{ROOT}/results/verification/duplexfold_{gene}_margins.csv').set_index('Probe_ID')
            mm = sub.set_index('Probe_ID').join(rf['margin']).dropna()
            v = mm.margin.values
        ok = np.isfinite(v) & np.isfinite(mm.NN_published.values)
        sp = float(stats.spearmanr(v[ok], mm.NN_published.values[ok]).statistic)
        rowsC.append(dict(gene=gene, comparison=name, n=int(ok.sum()),
                          spearman_vs_scalar_column=round(abs(sp), 3),
                          pearson_vs_scalar_column=np.nan))
pd.DataFrame(rowsC).to_csv(f'{OUT}/S6_implementations_partC_scalar_reproduction.csv', index=False)
print('S3 done')

# ---------------- S19: single-model R2 + partials at primary ----------------
rows = []
for gene, T in [('KRAS', 68), ('BRAF', 60)]:
    sub = ms[(ms.target==gene)&(ms['T']==T)&(ms.salt==1000)].dropna(subset=['measured'])
    vd = vienna_table(gene, T, 1000)[['Probe_ID','margin']]
    m = sub.merge(vd, on='Probe_ID').dropna()
    y = m.measured.values
    for model, col in [('S_ECI (topology-only)', 'pub_S_ECI'),
                       ('duplex free energy (folding software)', 'margin'),
                       ('Z_box,NN', 'log10_Zbox')]:
        r2m, sl = r2(m[col].values, y)
        rows.append(dict(gene=gene, model=model, R2=round(r2m, 4), calibration_slope=round(sl, 3), n=len(m)))
    # partial correlations: each model beyond Z_box,NN
    z = m['log10_Zbox'].values
    for model, col in [('S_ECI | Z_box,NN', 'pub_S_ECI'), ('folding | Z_box,NN', 'margin')]:
        ry = y - np.polyval(np.polyfit(z, y, 1), z)
        rm = m[col].values - np.polyval(np.polyfit(z, m[col].values, 1), z)
        rows.append(dict(gene=gene, model=model, R2=round(float(np.corrcoef(rm, ry)[0,1]**2), 4),
                         calibration_slope=np.nan, n=len(m)))
pd.DataFrame(rows).to_csv(f'{OUT}/S14_single_model_primary.csv', index=False)
print('S19 done')

# ---------------- S11: model classes, bootstrap CIs + combined ----------------
rng = np.random.default_rng(42)
rowsA, rowsB = [], []
for gene, T in [('KRAS', 68), ('BRAF', 60)]:
    sub = ms[(ms.target==gene)&(ms['T']==T)&(ms.salt==1000)].dropna(subset=['measured'])
    vd = vienna_table(gene, T, 1000)[['Probe_ID','margin']].dropna()
    m = sub.merge(vd, on='Probe_ID')
    y = m.measured.values; z = m.log10_Zbox.values; s = m.pub_S_ECI.values; f = m.margin.values
    n = len(m)
    def two(X, yy):
        A = np.column_stack([np.ones(len(yy)), X])
        b, *_ = np.linalg.lstsq(A, yy, rcond=None)
        return 1-((yy-A@b)**2).sum()/((yy-yy.mean())**2).sum()
    data = {'S_ECI': s, 'folding free energy': f, 'Z_box,NN': z}
    boots = {k: [] for k in data}
    comb = []
    for _ in range(2000):
        idx = rng.integers(0, n, n); yb = y[idx]
        for k, v in data.items():
            boots[k].append(r2(v[idx], yb)[0])
        comb.append(two(np.column_stack([f[idx], z[idx]]), yb))
    # per-model R2 with bootstrap percentile CIs (2,000 resamples)
    for k, v in data.items():
        lo, hi = np.percentile(boots[k], [2.5, 97.5])
        r2m, sl = r2(v, y)
        rowsA.append(dict(gene=gene, model=k, R2=round(r2m, 4), n=n,
                          ci_lower=round(float(lo), 4), ci_upper=round(float(hi), 4)))
    for pair in [('Z_box,NN','S_ECI'), ('Z_box,NN','folding free energy')]:
        d = np.array(boots[pair[0]]) - np.array(boots[pair[1]])
        lo, hi = np.percentile(d, [2.5, 97.5])
        rowsA.append(dict(gene=gene, model=f'{pair[0]} − {pair[1]} (bootstrap)',
                          R2=round(float(np.median(d)),4), n=n))
        rowsA[-1]['ci_lower'] = round(lo,4); rowsA[-1]['ci_upper'] = round(hi,4)
    lo, hi = np.percentile(comb, [2.5, 97.5])
    rowsB.append(dict(gene=gene, combined='Z_box,NN + folding free energy',
                      R2=round(two(np.column_stack([f, z]), y),4),
                      ci_lower=round(lo,4), ci_upper=round(hi,4), n=n))
pd.DataFrame(rowsA).to_csv(f'{OUT}/S15_model_classes_partA.csv', index=False)
pd.DataFrame(rowsB).to_csv(f'{OUT}/S15_model_classes_partB_combined.csv', index=False)
print('S11 done')

# ---------------- S12: per-condition sweep (reference: distributed scalar DGNN column) ----------------
# The text and Fig. 3 use the panel's distributed scalar NN column as the sweep
# reference, because it is the only descriptor available at every condition.
sweep_rows = []
for gene in ['KRAS', 'BRAF']:
    sub_all = ms[ms.target == gene]
    for T in sorted(sub_all['T'].unique()):
        for salt in sorted(sub_all[sub_all['T'] == T].salt.unique()):
            ss = sub_all[(sub_all['T'] == T) & (sub_all.salt == salt)].dropna(
                subset=['measured', 'NN_published'])
            r2s, _ = r2(ss.NN_published.values, ss.measured.values)
            r2z, _ = r2(ss.log10_Zbox.values, ss.measured.values)
            r2e, _ = r2(ss.pub_S_ECI.values, ss.measured.values)
            # partial r of Z_box,NN beyond the scalar column
            ry = ss.measured - np.polyval(np.polyfit(ss.NN_published, ss.measured, 1), ss.NN_published)
            rz = ss.log10_Zbox - np.polyval(np.polyfit(ss.NN_published, ss.log10_Zbox, 1), ss.NN_published)
            pz = np.corrcoef(rz, ry)[0, 1]
            # partial r of S_ECI beyond Z_box,NN
            ry2 = ss.measured - np.polyval(np.polyfit(ss.log10_Zbox, ss.measured, 1), ss.log10_Zbox)
            rs2 = ss.pub_S_ECI - np.polyval(np.polyfit(ss.log10_Zbox, ss.pub_S_ECI, 1), ss.log10_Zbox)
            pe = np.corrcoef(rs2, ry2)[0, 1]
            sweep_rows.append(dict(gene=gene, temp_C=T, salt_mM=salt, n=len(ss),
                                   R2_S_ECI=round(r2e, 4), R2_dGNN=round(r2s, 4),
                                   R2_Zbox=round(r2z, 4),
                                   partial_r_Zbox_beyond_dGNN=round(float(pz), 3),
                                   partial_r_S_ECI_beyond_Zbox=round(float(pe), 3)))
    print('S12', gene, 'done')
pd.DataFrame(sweep_rows).to_csv(f'{OUT}/S16_stringency_sweep.csv', index=False)

# ---------------- S13: top-quantile identification with bootstrap CIs ----------------
from scipy.stats import binomtest
rng = np.random.default_rng(7)
rows = []
for gene, T in [('KRAS', 68), ('BRAF', 60)]:
    sub = ms[(ms.target==gene)&(ms['T']==T)&(ms.salt==1000)].dropna(subset=['measured'])
    vd = vienna_table(gene, T, 1000)[['Probe_ID','margin']].dropna()
    m = sub.merge(vd, on='Probe_ID')
    cols = {'S_ECI': 'pub_S_ECI', 'folding free energy': 'margin', 'Z_box,NN': 'log10_Zbox',
            'published NN model (dG_NN column)': 'NN_published',
            'primer3 alignment': 'ddG_pmonly',
            'RNAstructure DuplexFold': 'dGdisc_full'}
    n = len(m)
    def mc_nemar(b, c):
        nb = b + c
        return 1.0 if nb == 0 else min(1.0, 2 * binomtest(min(b, c), nb, 0.5).pvalue)
    for q in [0.05, 0.10, 0.25]:
        k = int(np.ceil(q * n))
        top_measured = set(np.argsort(-m.measured.values)[:k])
        for name, col in cols.items():
            cnts, ps_ = [], []
            v = m[col].values
            pz = []
            for _ in range(1000):
                vv = v + rng.uniform(0, 1e-9, n)
                sel = set(np.argsort(-vv)[:k])
                cnts.append(len(sel & top_measured))
                # paired McNemar against Z_box,NN on the same tie-break draw
                tz = set(np.argsort(-(m['log10_Zbox'].values + rng.uniform(0, 1e-9, n)))[:k])
                pz.append(mc_nemar(len((tz & top_measured) - sel),
                                   len((sel & top_measured) - (tz & top_measured))))
            # bootstrap CI on the recovery rate
            rates = np.array(cnts)/k
            lo, hi = np.percentile(rates, [2.5, 97.5])
            rows.append(dict(gene=gene, quantile=f'top {int(q*100)}%', model=name,
                             recovered_median=int(np.median(cnts)), out_of_probes=k,
                             recovered_q25=float(np.percentile(cnts, 25)),
                             recovered_q75=float(np.percentile(cnts, 75)),
                             rate=round(float(np.median(cnts))/k, 3),
                             ci_lower=round(float(lo),3), ci_upper=round(float(hi),3),
                             mcnemar_p_vs_Zbox=round(float(np.median(pz)), 4)
                             if name != 'Z_box,NN' else np.nan))
pd.DataFrame(rows).to_csv(f'{OUT}/S17_top_quantile.csv', index=False)
print('S13 done')

# ---------------- S13 part B/C: paired tie-break audit at the top 5% ----------------
# Part B summarises, per panel and model, the paired exact-McNemar comparison
# against Z_box,NN over 1,000 random tie-breaks: median discordant counts
# (probes in the measured top 5% recovered by one model and not the other)
# and the p distribution. Part C is the auditable per-draw table.
# RNG consumption replicates the originally deposited audit bit-for-bit:
# one rng across genes, models in the order S_ECI then folding, no draws for
# Z_box,NN (its own top set is tied and defines the comparison).
rngB = np.random.default_rng(7)
rowsB, rowsC = [], []
for gene, T in [('KRAS', 68), ('BRAF', 60)]:
    sub = ms[(ms.target == gene) & (ms['T'] == T) & (ms.salt == 1000)].dropna(subset=['measured'])
    vd = vienna_table(gene, T, 1000)[['Probe_ID', 'margin']].dropna()
    m = sub.merge(vd, on='Probe_ID')
    n = len(m)
    k = int(np.ceil(0.05 * n))
    top_measured = set(np.argsort(-m.measured.values)[:k])
    vZ = m['log10_Zbox'].values
    for name, col in [('S_ECI', 'pub_S_ECI'), ('folding free energy', 'margin')]:
        v = m[col].values
        cnts, bs, cs, ps_ = [], [], [], []
        for draw in range(1000):
            sel = set(np.argsort(-(v + rngB.uniform(0, 1e-9, n)))[:k])
            tz = set(np.argsort(-(vZ + rngB.uniform(0, 1e-9, n)))[:k])
            b = len((tz & top_measured) - sel)   # Z_box,NN recovered, model did not
            c = len((sel & top_measured) - (tz & top_measured))   # model recovered, Z did not
            nb = b + c
            p_draw = 1.0 if nb == 0 else min(1.0, 2 * binomtest(min(b, c), nb, 0.5).pvalue)
            cnts.append(len(sel & top_measured))
            bs.append(b)
            cs.append(c)
            ps_.append(p_draw)
            rowsC.append(dict(gene=gene, model=name, draw=draw, b_Zbox_not_model=b,
                              c_model_not_Zbox=c, recovered_by_model=int(cnts[-1]),
                              exact_mcnemar_p=p_draw))
        bs, cs, ps_ = map(np.array, (bs, cs, ps_))
        cnts = np.array(cnts)
        rowsB.append(dict(gene=gene, model=name, out_of_probes=k,
                          recovered_median=int(np.median(cnts)),
                          recovered_q25=float(np.percentile(cnts, 25)),
                          recovered_q75=float(np.percentile(cnts, 75)),
                          median_discordant_Z_better=int(np.median(bs)),
                          median_discordant_model_better=int(np.median(cs)),
                          mean_discordant_Z_better=round(float(bs.mean()), 2),
                          mean_discordant_model_better=round(float(cs.mean()), 2),
                          p_median=round(float(np.median(ps_)), 4),
                          p_q25=round(float(np.percentile(ps_, 25)), 4),
                          p_q75=round(float(np.percentile(ps_, 75)), 4),
                          frac_tiebreaks_p_lt_0_05=round(float((ps_ < 0.05).mean()), 3)))
pd.DataFrame(rowsB).to_csv(f'{OUT}/S17_top_quantile_partB_tiebreaks.csv', index=False)
pd.DataFrame(rowsC).to_csv(f'{OUT}/S17_top_quantile_partC_paired_draws.csv', index=False)
print('S13 parts B/C done')
print(pd.DataFrame(rowsB).to_string())

# ---------------- S14: per-target 10-target R2 ----------------
t10 = pd.read_csv(f'{ROOT}/data/ten_target_generalization_R2.csv')
t10.to_csv(f'{OUT}/S18_10target_generalization_R2.csv', index=False)
print('S14 done (deposited per-target computation)')

# ---------------- S15: per-probe predictions ----------------
frames = []
for gene, T in [('KRAS', 68), ('BRAF', 60)]:
    sub = ms[(ms.target==gene)&(ms['T']==T)&(ms.salt==1000)].dropna(subset=['measured'])
    vd = vienna_table(gene, T, 1000)[['Probe_ID','margin']].dropna()
    m = sub.merge(vd, on='Probe_ID')
    frames.append(pd.DataFrame({
        'target': gene, 'Probe_ID': m.Probe_ID, 'T_C': T, 'salt_mM': 1000,
        'measured_log10_MT_WT': m.measured.round(6),
        'S_ECI': m.pub_S_ECI.round(6),
        'folding_dGdisc_log10': m.margin.round(6),
        'Zbox_NN_log10': m.log10_Zbox.round(6)}))
pd.concat(frames).to_csv(f'{OUT}/S19_per_probe_predictions.csv', index=False)
print('S15 done')
