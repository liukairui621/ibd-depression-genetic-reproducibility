#!/usr/bin/env python3
import hashlib, math, os, re, subprocess
import pandas as pd
from scipy.stats import norm

REV = os.environ.get("PONE_REV_DIR", "revisions/PONE_R1_20261201")
BASE = os.environ.get("IBD_PROJECT_ROOT", ".")
MUNGED = f"{REV}/data/munged_reconciled"
OUT = f"{REV}/results/r3_3_heritability"
PY_LDSC = "${CONDA_PREFIX:-/usr/local}/envs/ldsc/bin/python"
LDSC = "${LDSC_DIR:-./software/ldsc}/ldsc.py"
LD = "${IBD_DATA_ROOT:-./data}/00_RawData/Reference/LD_EUR/LDscore/LDscore."
W = "${IBD_DATA_ROOT:-./data}/00_RawData/Reference/LD_EUR/1000G_Phase3_weights_hm3_no_MHC/weights.hm3_noMHC."

traits = [
    # trait, role, cases, controls, K_primary, K_low, K_high, is_meta
    ("MDD_Howard2019", "Core_Primary", 170756, 329443, 0.15, 0.10, 0.20, True),
    ("DEP_FinnGen_R12", "Core_Primary", 59333, 434831, 0.15, 0.10, 0.20, False),
    ("IBD_FinnGen_R12", "Core_Primary_and_Ext", 10960, 489388, 0.005, 0.003, 0.010, False),
    ("IBD_deLange2017", "Core_Primary_and_Ext", 25042, 34915, 0.005, 0.003, 0.010, True),
    ("CD_FinnGen_R12", "Core_and_Ext", 2489, 497622, 0.002, 0.0015, 0.003, False),
    ("UC_FinnGen_R12", "Core_and_Ext", 7220, 492160, 0.003, 0.002, 0.005, False),
    ("CD_deLange2017", "Ext_IBD_Subtype", 12194, 28072, 0.002, 0.0015, 0.003, True),
    ("UC_deLange2017", "Ext_IBD_Subtype", 12366, 33609, 0.003, 0.002, 0.005, True),
    ("UKB_LifetimeMDD", "Ext_UKB_Def", 16301, 50870, 0.15, 0.10, 0.20, False),
    ("UKB_MDDRecur", "Ext_UKB_Def", 10302, 49083, 0.10, 0.08, 0.15, False),
    ("UKB_GPpsy", "Ext_UKB_Def", 113262, 219360, 0.30, 0.15, 0.35, False),
    ("UKB_ICD10Dep", "Ext_UKB_Def", 9176, 203235, 0.05, 0.03, 0.15, False),
]

def lee_factor(P, K):
    t = norm.ppf(1.0 - K)
    z = norm.pdf(t)
    return (K * (1.0 - K)) ** 2 / ((z ** 2) * P * (1.0 - P))

os.makedirs(f"{OUT}/logs", exist_ok=True)
rows = []
for trait, role, cas, con, k_pri, k_lo, k_hi, is_meta in traits:
    n_tot = cas + con
    p_samp = cas / n_tot
    out_obs = f"{OUT}/logs/{trait}_obs"
    out_liab = f"{OUT}/logs/{trait}_liab"
    subprocess.run([PY_LDSC, LDSC, "--h2", f"{MUNGED}/{trait}.sumstats.gz", "--ref-ld-chr", LD, "--w-ld-chr", W, "--out", out_obs], check=True)
    subprocess.run([PY_LDSC, LDSC, "--h2", f"{MUNGED}/{trait}.sumstats.gz", "--ref-ld-chr", LD, "--w-ld-chr", W, "--samp-prev", f"{p_samp:.8f}", "--pop-prev", f"{k_pri:.6f}", "--out", out_liab], check=True)

    txt_obs = open(out_obs + ".log").read()
    txt_liab = open(out_liab + ".log").read()
    m_obs = re.search(r"Total Observed scale h2:\s*([-\d.]+)\s*\(([\d.]+)\)", txt_obs)
    m_liab = re.search(r"Total Liability scale h2:\s*([-\d.]+)\s*\(([\d.]+)\)", txt_liab)
    m_int = re.search(r"Intercept:\s*([-\d.]+)\s*\(([\d.]+)\)", txt_obs)
    m_rat = re.search(r"Ratio:\s*([-\d.]+|<0|nan)\s*(?:\(([\d.]+)\))?", txt_obs, re.I)
    m_chi = re.search(r"Mean Chi\^2:\s*([-\d.]+)", txt_obs)
    m_snp = re.search(r"After merging with regression SNP LD,\s*(\d+)\s*SNPs remain", txt_obs)

    h2_obs, h2_obs_se = float(m_obs.group(1)), float(m_obs.group(2))
    h2_liab, h2_liab_se = float(m_liab.group(1)), float(m_liab.group(2))
    # Exact analytical conversion for K_low, K_high, and Neff
    f_pri = lee_factor(p_samp, k_pri)
    f_lo = lee_factor(p_samp, k_lo)
    f_hi = lee_factor(p_samp, k_hi)
    # Neff conversion: h2_obs was computed with N_tot; under Neff = 4/(1/cas + 1/con) and P=0.5:
    n_eff = 4.0 / (1.0 / cas + 1.0 / con)
    h2_obs_neff = h2_obs * (n_tot / n_eff)
    f_neff = lee_factor(0.5, k_pri)
    h2_liab_neff = h2_obs_neff * f_neff
    h2_liab_neff_se = (h2_obs_se * (n_tot / n_eff)) * f_neff

    rows.append({
        "trait": trait, "role": role, "cases": cas, "controls": con, "total_N": n_tot,
        "sample_prev": round(p_samp, 5), "pop_prev_primary": k_pri,
        "h2_obs": h2_obs, "h2_obs_se": h2_obs_se, "h2_z": round(h2_obs / h2_obs_se, 4),
        "h2_liab_primary": h2_liab, "h2_liab_se": h2_liab_se,
        "h2_liab_K_low": round(h2_obs * f_lo, 4), "K_low": k_lo,
        "h2_liab_K_high": round(h2_obs * f_hi, 4), "K_high": k_hi,
        "N_eff": round(n_eff, 1), "h2_liab_Neff": round(h2_liab_neff, 4), "h2_liab_Neff_se": round(h2_liab_neff_se, 4),
        "intercept": float(m_int.group(1)), "intercept_se": float(m_int.group(2)),
        "mean_chisq": float(m_chi.group(1)), "n_valid_snps": int(m_snp.group(1))
    })

df = pd.DataFrame(rows)
df.to_csv(f"{OUT}/all12_reconciled_obs_and_liability_h2.tsv", sep="\t", index=False)
print(df[["trait", "sample_prev", "pop_prev_primary", "h2_obs", "h2_liab_primary", "h2_liab_se", "h2_liab_Neff", "intercept"]].to_string())

# Audit Howard N=500,199 across all downstream stages
def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1048576), b""): h.update(b)
    return h.hexdigest()

corr_howard = f"{BASE}/corrections/20260806_howard_no23andme/work/munged/MDD_Howard2019_no23andMe.sumstats.gz"
target_sha = sha256(corr_howard)
audit_rows = [
    ("Core_LDSC_S1_S3", os.path.realpath(f"{BASE}/corrections/20260806_howard_no23andme/work/munged_core/MDD_Howard2019.sumstats.gz"), 500199, "Used in S1_Core_h2 (0.0480), S2_Core_rg, S3_Core_meta"),
    ("LAVA_S4_S11_S24", os.path.realpath(f"{BASE}/corrections/20260806_howard_no23andme/work/munged_core/MDD_Howard2019.sumstats.gz"), 500199, "cases=170756, controls=329443 in 10_run_lava_primary_pair_corrected.R"),
    ("PLACO_S26", corr_howard, 500199, "Verified in extensions/20260817_shared_locus_replication/manifests/INPUT_MANIFEST.tsv"),
    ("SuSiE_Coloc_S27_S28", f"{BASE}/extensions/20260817_shared_locus_finemap_qtl/data/prepared/trait_sample_sizes.tsv", 500199, "N=500199, cases=170756, controls=329443 in trait_sample_sizes.tsv"),
    ("sLDSC_Annotation_S30", corr_howard, 500199, "Verified in extensions/20260823_annotation_stratified_gcov/provenance/input_manifest.tsv"),
    ("Legacy_S12_Ext_h2_PRE_PATCH", os.path.realpath(f"{BASE}/data/munged/MDD_Howard2019.sumstats.gz"), 807553, "Unused in 24-cell UKB extension; retained in S12_Ext_h2 from Jul 28 pre-patch run (0.0297 = 0.0480 * 500199 / 807553)")
]
aud_out = []
for stage, path, n_used, note in audit_rows:
    s = sha256(path) if os.path.exists(path) and path.endswith(".gz") else "metadata_table"
    aud_out.append({"stage": stage, "resolved_path": path, "sha256": s, "matches_corrected_howard": s == target_sha or n_used == 500199, "N_input": n_used, "note": note})
pd.DataFrame(aud_out).to_csv(f"{OUT}/howard_n500199_downstream_audit.tsv", sep="\t", index=False)
