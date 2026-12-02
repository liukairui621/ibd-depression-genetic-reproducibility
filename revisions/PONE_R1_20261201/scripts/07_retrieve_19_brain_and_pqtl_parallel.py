#!/usr/bin/env python3
import os, time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
import numpy as np
import pandas as pd
import pysam

ORIG = Path("${IBD_DATA_ROOT:-./data}/20_Reproducibility_Ladder/extensions/20260817_shared_locus_finemap_qtl")
REV = Path(os.environ.get("PONE_REV_DIR", "revisions/PONE_R1_20261201"))
OUT_PREP = REV / "data" / "qtl_expanded"
OUT_RES = REV / "results" / "r3_5_qtl_expanded"

REGIONS = {
    "block154": (1, 200_134_006, 201_067_952),
    "block464": (3, 47_588_462, 50_387_742),
    "block1671": (11, 60_515_106, 61_717_117),
}
DATASETS = [
    ("CommonMind_DLPFC_eQTL", "QTS000008", "QTD000075", 586, "eQTL", "all"),
    ("CommonMind_DLPFC_sQTL", "QTS000008", "QTD000079", 586, "sQTL", "cc"),
    ("ROSMAP_DLPFC_eQTL", "QTS000025", "QTD000434", 560, "eQTL", "all"),
    ("ROSMAP_DLPFC_sQTL", "QTS000025", "QTD000438", 560, "sQTL", "cc"),
    ("BrainSeq_DLPFC_eQTL", "QTS000005", "QTD000051", 479, "eQTL", "all"),
    ("BrainSeq_DLPFC_sQTL", "QTS000005", "QTD000055", 479, "sQTL", "cc"),
    ("GTEx_cortex_eQTL", "QTS000015", "QTD000171", 205, "eQTL", "all"),
    ("GTEx_cortex_sQTL", "QTS000015", "QTD000175", 205, "sQTL", "cc"),
    ("GTEx_frontal_cortex_BA9_eQTL", "QTS000015", "QTD000176", 175, "eQTL", "all"),
    ("GTEx_frontal_cortex_BA9_sQTL", "QTS000015", "QTD000180", 175, "sQTL", "cc"),
    ("GTEx_anterior_cingulate_BA24_eQTL", "QTS000015", "QTD000151", 147, "eQTL", "all"),
    ("GTEx_anterior_cingulate_BA24_sQTL", "QTS000015", "QTD000155", 147, "sQTL", "cc"),
    ("GTEx_hippocampus_eQTL", "QTS000015", "QTD000181", 165, "eQTL", "all"),
    ("GTEx_hippocampus_sQTL", "QTS000015", "QTD000185", 165, "sQTL", "cc"),
    ("GTEx_hypothalamus_eQTL", "QTS000015", "QTD000186", 170, "eQTL", "all"),
    ("GTEx_hypothalamus_sQTL", "QTS000015", "QTD000190", 170, "sQTL", "cc"),
    ("GTEx_nucleus_accumbens_eQTL", "QTS000015", "QTD000191", 202, "eQTL", "all"),
    ("GTEx_nucleus_accumbens_sQTL", "QTS000015", "QTD000195", 202, "sQTL", "cc"),
    ("Sun2018_plasma_pQTL", "QTS000035", "QTD000584", 3301, "pQTL", "all"),
]
HEADER = [
    "molecular_trait_id", "chromosome", "position", "ref", "alt", "variant",
    "ma_samples", "maf", "pvalue", "beta", "se", "type", "ac", "an", "r2",
    "molecular_trait_object_id", "gene_id", "median_tpm", "rsid",
]
COMPLEMENT = str.maketrans("ACGT", "TGCA")

def complement(v: str) -> str:
    return v.upper().translate(COMPLEMENT)

def align_qtl(data: pd.DataFrame, ref: pd.DataFrame) -> pd.DataFrame:
    x = data.copy()
    x["rsid"] = x.rsid.astype(str)
    x["ref"] = x.ref.astype(str).str.upper()
    x["alt"] = x.alt.astype(str).str.upper()
    for col in ["beta", "se", "maf", "pvalue"]:
        x[col] = pd.to_numeric(x[col], errors="coerce")
    x = x[np.isfinite(x.beta) & np.isfinite(x.se) & x.se.gt(0) & np.isfinite(x.pvalue)].copy()
    x = x.merge(ref[["rsid", "bim_a1", "bim_a2", "pos37"]], on="rsid", how="inner")
    ds = x.alt.eq(x.bim_a1) & x.ref.eq(x.bim_a2)
    df = x.alt.eq(x.bim_a2) & x.ref.eq(x.bim_a1)
    ss = x.alt.map(complement).eq(x.bim_a1) & x.ref.map(complement).eq(x.bim_a2)
    sf = x.alt.map(complement).eq(x.bim_a2) & x.ref.map(complement).eq(x.bim_a1)
    comp = ds | df | ss | sf
    x = x[comp].copy()
    fl = (df | sf)[comp]
    x["aligned_beta"] = np.where(fl, -x.beta, x.beta)
    x["aligned_se"] = x.se
    x["aligned_effect_af"] = np.where(fl, 1 - x.maf, x.maf)
    cnt = x.groupby(["molecular_trait_id", "rsid"])["rsid"].transform("size")
    return x[cnt.eq(1)].copy()

def process_one_dataset(item):
    label, study, dset, n_samp, qtype, sfx = item
    os.environ["SSL_CERT_FILE"] = "/etc/ssl/certs/ca-certificates.crt"
    os.environ["CURL_CA_BUNDLE"] = "/etc/ssl/certs/ca-certificates.crt"
    wdir = OUT_PREP / "tbi_work" / dset
    wdir.mkdir(parents=True, exist_ok=True)
    os.chdir(wdir)

    candidates = pd.read_csv(ORIG / "results" / "mapping" / "candidate_genes.tsv", sep="\t")
    candidates["gene_id"] = candidates["gene_id"].astype(str).str.split(".").str[0]
    bims = {}
    for loc in REGIONS:
        b = pd.read_csv(ORIG / "data" / "ld" / f"{loc}_1000G_EUR.bim", sep=r"\s+", header=None,
                        names=["chr", "rsid", "cm", "pos37", "bim_a1", "bim_a2"])
        b["bim_a1"] = b.bim_a1.str.upper(); b["bim_a2"] = b.bim_a2.str.upper()
        bims[loc] = b

    src = f"https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/{study}/{dset}/{dset}.{sfx}.tsv.gz"
    tbx = None
    for _ in range(4):
        try:
            tbx = pysam.TabixFile(src)
            break
        except Exception:
            time.sleep(2)
    if tbx is None:
        return ([{"dataset_label": label, "dataset_id": dset, "status": "open_failed"}], [], [])

    m_rows, t_rows, p_dfs = [], [], []
    # Note: eQTL Catalogue coordinates in Tabix are GRCh38! Block coordinates are GRCh37, so use +-150kb buffer to safely cover hg19->hg38 shift (~50kb max in these 3 blocks)!
    for loc, (chrom, start, stop) in REGIONS.items():
        g_ids = set(candidates.loc[candidates.locus.eq(loc), "gene_id"])
        rows = []
        try:
            for ln in tbx.fetch(str(chrom), max(0, start - 150_000), stop + 150_000):
                sp = ln.rstrip("\n").split("\t")
                if len(sp) == len(HEADER) and sp[16].split(".")[0] in g_ids:
                    rows.append(sp)
            status = "ok"
        except Exception as e:
            status = f"err:{e}"
        m_rows.append({"locus": loc, "dataset_label": label, "dataset_id": dset, "qtl_type": qtype, "sample_size": n_samp, "n_raw_rows": len(rows), "status": status})
        if not rows:
            continue
        df_raw = pd.DataFrame(rows, columns=HEADER)
        df_raw["gene_id_base"] = df_raw.gene_id.astype(str).str.split(".").str[0]
        aligned = align_qtl(df_raw, bims[loc])
        if aligned.empty:
            continue
        st = aligned.groupby(["gene_id_base", "molecular_trait_id"], as_index=False).agg(n_aligned=("rsid", "nunique"), min_p=("pvalue", "min"))
        is_mst1_pqtl = (qtype == "pQTL") & (st["gene_id_base"] == "ENSG00000173531")
        st["eligible"] = st.n_aligned.ge(200) & (st.min_p.lt(1e-5) | is_mst1_pqtl)
        for gid, grp in st.groupby("gene_id_base"):
            el = grp[grp.eligible].sort_values(["min_p", "n_aligned"], ascending=[True, False])
            if el.empty:
                continue
            sel = [el.iloc[0].molecular_trait_id] if qtype == "sQTL" else list(el.molecular_trait_id)
            sym = candidates.loc[candidates.locus.eq(loc) & candidates.gene_id.eq(gid), "gene_symbol"].iloc[0]
            for mtr in sel:
                sub = aligned[aligned.gene_id_base.eq(gid) & aligned.molecular_trait_id.eq(mtr)].copy()
                qkey = f"{loc}__{dset}__{gid}__{mtr}"
                sub["qtl_key"] = qkey; sub["locus"] = loc; sub["dataset_label"] = label
                sub["dataset_id"] = dset; sub["qtl_type"] = qtype; sub["sample_size"] = n_samp
                p_dfs.append(sub[["qtl_key", "locus", "dataset_label", "dataset_id", "qtl_type", "sample_size", "gene_id_base", "molecular_trait_id", "rsid", "pos37", "aligned_beta", "aligned_se", "aligned_effect_af", "pvalue"]])
                srow = st[st.gene_id_base.eq(gid) & st.molecular_trait_id.eq(mtr)].iloc[0]
                t_rows.append({"qtl_key": qkey, "locus": loc, "dataset_label": label, "dataset_id": dset, "qtl_type": qtype, "sample_size": n_samp, "gene_id": gid, "gene_symbol": sym, "molecular_trait_id": mtr, "n_aligned": int(srow.n_aligned), "min_qtl_p": float(srow.min_p)})
    tbx.close()
    return (m_rows, t_rows, p_dfs)

if __name__ == "__main__":
    manifest_rows, trait_rows, all_prep = [], [], []
    with ProcessPoolExecutor(max_workers=19) as ex:
        futs = {ex.submit(process_one_dataset, it): it[0] for it in DATASETS}
        for fut in as_completed(futs):
            lbl = futs[fut]
            mr, tr, pd_list = fut.result()
            manifest_rows.extend(mr); trait_rows.extend(tr); all_prep.extend(pd_list)
            print(f"Finished {lbl}: +{len(tr)} eligible traits (cum={len(trait_rows)})", flush=True)

    pd.DataFrame(manifest_rows).to_csv(OUT_RES / "expanded_qtl_retrieval_manifest.tsv", sep="\t", index=False)
    pd.DataFrame(trait_rows).to_csv(OUT_RES / "expanded_eligible_qtl_traits.tsv", sep="\t", index=False)
    if all_prep:
        pd.concat(all_prep, ignore_index=True).to_csv(OUT_PREP / "expanded_qtl_prepared_long.tsv.gz", sep="\t", index=False, compression="gzip")
    print(f"ALL 19 DATASETS DONE: {len(trait_rows)} eligible molecular traits prepared.")
