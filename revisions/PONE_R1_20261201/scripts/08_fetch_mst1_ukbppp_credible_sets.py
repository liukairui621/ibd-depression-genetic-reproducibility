#!/usr/bin/env python3
import json, os, requests
import pandas as pd

ORIG = "${IBD_DATA_ROOT:-./data}/20_Reproducibility_Ladder/extensions/20260817_shared_locus_finemap_qtl"
REV = os.environ.get("PONE_REV_DIR", "revisions/PONE_R1_20261201")
OUT = f"{REV}/results/r3_5_mst1_local"
URL = "https://api.platform.opentargets.org/api/v4/graphql"

# Read all MST1 pQTL credible sets from saved JSON and filter to block464 neighborhood (chr3:47.0-51.0 Mb)
with open(f"{ORIG}/data/opentargets/MST1_pqtl_credible_sets.json") as fh:
    cs_list = json.load(fh)

blk_cs = [c for c in cs_list if str(c.get("chromosome")) == "3" and 47_000_000 <= int(c.get("position", 0)) <= 51_000_000]
print(f"Found {len(blk_cs)} UKB-PPP MST1 cis-pQTL credible sets in chr3:47-51 Mb")

q_locus = """
query($id: String!, $pageIdx: Int!) {
  credibleSet(studyLocusId: $id) {
    studyLocusId studyId finemappingMethod
    variant { id rsIds }
    locus(page: {index: $pageIdx, size: 500}) {
      count
      rows {
        posteriorProbability logBF beta standardError pValueMantissa pValueExponent is95CredibleSet
        variant { id rsIds }
      }
    }
  }
}
"""

rows = []
for c in blk_cs:
    slid = c["studyLocusId"]
    lead_rs = (c.get("variant", {}).get("rsIds") or [""])[0]
    lead_id = c.get("variant", {}).get("id", "")
    page = 0
    while True:
        r = requests.post(URL, json={"query": q_locus, "variables": {"id": slid, "pageIdx": page}}, timeout=30).json()
        cs_data = r.get("data", {}).get("credibleSet") or {}
        loc = cs_data.get("locus") or {}
        lrows = loc.get("rows") or []
        for lr in lrows:
            v = lr.get("variant") or {}
            v_id = v.get("id", "") # chr_pos38_ref_alt
            sp = v_id.split("_")
            rs_list = v.get("rsIds") or []
            for rs in (rs_list if rs_list else [""]):
                rows.append({
                    "pqtl_study_locus_id": slid,
                    "pqtl_study_id": cs_data.get("studyId", ""),
                    "lead_variant_id38": lead_id,
                    "lead_rsid": lead_rs,
                    "lead_pos38": int(c.get("position", 0)),
                    "variant_id38": v_id,
                    "chr": sp[0] if len(sp)==4 else "",
                    "pos38": int(sp[1]) if len(sp)==4 else 0,
                    "ref38": sp[2] if len(sp)==4 else "",
                    "alt38": sp[3] if len(sp)==4 else "",
                    "rsid": rs,
                    "pip": lr.get("posteriorProbability"),
                    "logBF": lr.get("logBF"),
                    "beta": lr.get("beta"),
                    "is95cs": lr.get("is95CredibleSet")
                })
        if len(lrows) < 500:
            break
        page += 1

df = pd.DataFrame(rows)
df.to_csv(f"{OUT}/ukbppp_mst1_block464_credible_set_variants.tsv", sep="\t", index=False)
print(f"Saved {len(df)} variant-CS rows across {df['pqtl_study_locus_id'].nunique()} credible sets.")
