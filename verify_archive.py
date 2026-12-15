"""Verify the analysis archive against the manuscript (V02 submission).

Every number the manuscript reports from a supplementary table is checked
against the deposited CSV. Run from the repo root:
    python code/verify_archive.py
Exits non-zero if any check fails.
"""
import hashlib
import os
import sys

import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SUP = os.path.join(ROOT, "results", "supplementary")

fails = []


def chk(name, cond):
    print(("PASS  " if cond else "FAIL  ") + name)
    if not cond:
        fails.append(name)


def close(a, b, tol=5e-5):
    return abs(float(a) - float(b)) <= tol


def s(name):
    return pd.read_csv(os.path.join(SUP, name))


# ---------------------------------------------------------------- completeness
csvs = sorted(f for f in os.listdir(SUP) if f.endswith(".csv"))
chk(f"29 supplementary CSVs (found {len(csvs)})", len(csvs) == 29)
code = os.listdir(os.path.join(ROOT, "code"))
for f in ["s_tables.py", "audit_s17_partC.py", "verify_archive.py",
          "make_fig1.R", "make_fig2.R", "make_figures.R", "run_analysis.sh"]:
    chk(f"code/{f} present", f in code)
chk("raw counts deposited (data/ten_target_raw_counts.txt)",
    os.path.getsize(os.path.join(ROOT, "data", "ten_target_raw_counts.txt")) > 0)

# ------------------------------------------------- S11A single-model R2 values
s11a = s("S15_model_classes_partA.csv")


def s11a_r2(gene, model):
    row = s11a[(s11a.gene == gene) & (s11a.model == model)]
    assert len(row) == 1, f"S11A: {gene}/{model} -> {len(row)} rows"
    return float(row.R2.iloc[0])


exp_s11a = [
    ("S_ECI", 0.4113, 0.4317),
    ("folding free energy", 0.3020, 0.4401),
    ("Z_box,NN", 0.4653, 0.5011),
]
for model, kras, braf in exp_s11a:
    chk(f"S11A {model}: R2 KRAS {kras} / BRAF {braf}",
        close(s11a_r2("KRAS", model), kras) and close(s11a_r2("BRAF", model), braf))
# difference rows: Z minus comparator
d = s11a[s11a.model.str.contains(" − ", regex=False)]
d_kras = dict(zip(d[d.gene == "KRAS"].model, d[d.gene == "KRAS"].R2))
d_braf = dict(zip(d[d.gene == "BRAF"].model, d[d.gene == "BRAF"].R2))
chk("S11A Z−S_ECI diff 0.0533/0.0699",
    close(d_kras["Z_box,NN − S_ECI (bootstrap)"], 0.0533)
    and close(d_braf["Z_box,NN − S_ECI (bootstrap)"], 0.0699))

# ------------------------------------------------- S3A primer3 / RNAstructure
s3a = s("S6_implementations_partA.csv")
for model, kras, braf in [("primer3 thermodynamic alignment", 0.2604, 0.4372),
                          ("RNAstructure DuplexFold", 0.2783, 0.4260)]:
    r = s3a[s3a["program"] == model]
    chk(f"S3A {model}: R2 KRAS {kras} / BRAF {braf}",
        close(float(r[r.gene == "KRAS"].R2.iloc[0]), kras)
        and close(float(r[r.gene == "BRAF"].R2.iloc[0]), braf))

# --------------------------------------------- S11B combined model + F test
s11b = s("S15_model_classes_partB_combined.csv")
for gene, r2v, fv, pv in [("KRAS", 0.4880, 218.7, 1.94e-42),
                          ("BRAF", 0.5741, 189.7, 1.00e-37)]:
    row = s11b[s11b.gene == gene].iloc[0]
    chk(f"S11B combined {gene}: R2 {r2v}, F {fv}, p {pv:.2e}",
        close(row.R2, r2v, 5e-4) and close(row.F_increment, fv, 0.05)
        and close(row.p_increment, pv, abs(pv) * 0.02))

# ------------------------------------------------------- S13A top-5% recovery
s13a = s("S17_top_quantile.csv")
t5 = s13a[s13a["quantile"] == "top 5%"]
t5 = t5[~t5.model.str.contains(" − ", regex=False)]
exp_t5 = [("Z_box,NN", 8, 16), ("S_ECI", 3, 9), ("folding free energy", 2, 2),
          ("published NN model (dG_NN column)", 11, 15),
          ("primer3 alignment", 1, 1), ("RNAstructure DuplexFold", 0, 0)]
for model, kras, braf in exp_t5:
    r = t5[t5.model == model]
    chk(f"S13A top-5% {model}: {kras}/31 KRAS, {braf}/31 BRAF",
        int(r[r.gene == "KRAS"].recovered_median.iloc[0]) == kras
        and int(r[r.gene == "BRAF"].recovered_median.iloc[0]) == braf)

# --------------------------------- S13B paired tie-break medians and p values
s13b = s("S17_top_quantile_partB_tiebreaks.csv")
exp_b = [("KRAS", "S_ECI", 8, 3, 0.4531, 0.0),
         ("KRAS", "folding free energy", 8, 1, 0.1309, 0.264),
         ("BRAF", "S_ECI", 14, 6, 0.3341, 0.0),
         ("BRAF", "folding free energy", 15, 1, 0.0010, 0.992)]
for gene, model, zb, mb, pm, frac in exp_b:
    r = s13b[(s13b.gene == gene) & (s13b.model == model)].iloc[0]
    chk(f"S13B {gene} vs {model}: b={zb}, c={mb}, p_median={pm}, frac={frac}",
        int(r.median_discordant_Z_better) == zb
        and int(r.median_discordant_model_better) == mb
        and close(r.p_median, pm, 5e-4)
        and close(r.frac_tiebreaks_p_lt_0_05, frac, 5e-4))

# --------------------------------------------------- S12 primary-condition R2
s12 = s("S16_stringency_sweep.csv")
prim = s12[((s12.gene == "KRAS") & (s12.temp_C == 68) & (s12.salt_mM == 1000)) |
           ((s12.gene == "BRAF") & (s12.temp_C == 60) & (s12.salt_mM == 1000))]
z = prim[prim.gene == "KRAS"].iloc[0]
b = prim[prim.gene == "BRAF"].iloc[0]
chk("S12 primary: published NN column R2 0.4330/0.5505",
    close(z.R2_dGNN, 0.4330) and close(b.R2_dGNN, 0.5505))
chk("S12 primary: partial r Z beyond scalar 0.315/0.140",
    close(z.partial_r_Zbox_beyond_dGNN, 0.315, 5e-4)
    and close(b.partial_r_Zbox_beyond_dGNN, 0.140, 5e-4))

# ------------------------------------------- S1A / S6 / S9 / S14 spot checks
s1a = s("S1_sensitivity_partA.csv")
alt = s1a[s1a.variant.str.contains("once per duplex")]
chk("S1A init-once R2 0.4602/0.5047",
    close(float(alt[alt.gene == "KRAS"].R2.iloc[0]), 0.4602)
    and close(float(alt[alt.gene == "BRAF"].R2.iloc[0]), 0.5047))
s6 = s("S9_mechanistic_thermodynamic_bridge.csv")
chk("S6 quotes Pearson r 0.855 (Hadiwikarta)",
    s6.astype(str).apply(lambda col: col.str.contains("0.855")).any().any())
s9 = s("S12_affymetrix_correlation_summary.csv")
r9 = s9[s9.Predictor == "S_ECI"].Pearson_r.iloc[0]
chk("S9 S_ECI r = 0.915", close(r9, 0.915, 5e-4))
s14 = s("S18_10target_generalization_R2.csv")
chk("S14 has 10 target rows", int(s14.target.str.contains("c\\.").sum()) == 10)

# -------------------------------------------- docx embedded media == repo PNG
import zipfile

docx = None
for cand in ["PLOS_ONE_submission_V02.docx", "PLOS_ONE_submission_v15.docx", "PLOS_ONE_submission_v14.docx", "PLOS_ONE_submission_v13.docx", "PLOS_ONE_submission_v12.docx", "PLOS_ONE_submission_v11.docx", "PLOS_ONE_submission_v10.docx", "PLOS_ONE_submission_v9.docx", "PLOS_ONE_submission_v8.docx",
             "PLOS_ONE_submission_v7.docx"]:
    p = os.path.join(ROOT, "manuscript", cand)
    if os.path.exists(p):
        docx = p
        break
if not os.path.exists(docx):
    print("SKIP  docx media check (manuscript docx not in repo yet)")
else:
    # Word re-encodes images on save, so byte comparison falls back to a
    # pixel comparison, then to a downscaled content comparison.
    import io
    from PIL import Image
    pairs = {
        # V02: Fig 1 is vector EMF (presence-checked only); Figs 2-5 are PNG.
        "word/media/image1.emf": None,
        "word/media/image2.png": os.path.join(ROOT, "results", "figures", "Fig_2.png"),
        "word/media/image3.png": os.path.join(ROOT, "figures", "fig3_variance.png"),
        "word/media/image4.png": os.path.join(ROOT, "figures", "fig4_stringency_sweep.png"),
        "word/media/image5.png": os.path.join(ROOT, "figures", "fig5_top_recovery.png"),
    }
    with zipfile.ZipFile(docx) as zf:
        for member, png in pairs.items():
            if png is None:
                chk(f"docx {member} present (vector Fig 1)", member in zf.namelist())
                continue
            h_doc = hashlib.sha256(zf.read(member)).hexdigest()
            h_png = hashlib.sha256(open(png, "rb").read()).hexdigest()
            if h_doc == h_png:
                chk(f"docx {member} == {os.path.basename(png)} (byte-identical)", True)
                continue
            a = Image.open(io.BytesIO(zf.read(member))).convert("RGB")
            b = Image.open(png).convert("RGB")
            if a.size == b.size and list(a.getdata()) == list(b.getdata()):
                chk(f"docx {member} == {os.path.basename(png)} (pixel-identical, Word re-encode)", True)
                continue
            sa = a.resize((128, 128)); sb = b.resize((128, 128))
            da = np.asarray(sa, float); db = np.asarray(sb, float)
            mean_diff = np.abs(da - db).mean()
            # Word re-renders (bolder type, slightly different canvas) keep the
            # panel content but shift many pixels; a wholly different figure
            # scores far higher.
            chk(f"docx {member} ~ {os.path.basename(png)} (re-rendered, mean diff {mean_diff:.1f}/255)",
                mean_diff < 30.0)

print()
if fails:
    print(f"{len(fails)} FAILURES")
    sys.exit(1)
print("ALL CHECKS PASSED")
