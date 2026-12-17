"""AlphaGenome Atlas: AVI for all exon 7 SNVs of SLC20A2 + feature attributions for the two stop-gains flanking the
c.687dup PTC (Atlas does not score insertions). Writes outputs/alphagenome_atlas_*.tsv"""
import os, json, numpy as np, pandas as pd
from Bio.Seq import Seq
from Bio.SeqUtils import seq3
from alphagenome.atlas import atlas
from alphagenome.data import genome
c = atlas.create(os.environ["ALPHAGENOME_API_KEY"])
try:
    c.query_variant(genome.Variant("chr8", 42444688, "C", "CA"), requested_scorers=["AVI_SCORE"])
    ins_note = "scored"
except Exception as e:
    ins_note = str(e)[:120]
r = c.query_interval(genome.Interval("chr8", 42439449, 42439653), requested_scorers=["AVI_SCORE"], progress_bar=False)["AVI_SCORE"]
cds = open("outputs/ENST00000520262_CDS.txt").read().strip()
d = json.load(open("outputs/ensembl_ENST00000520262.json")); cs, ce = d["Translation"]["start"], d["Translation"]["end"]
g2c, k = {}, 0
for s, e in sorted([(max(x["start"], cs), min(x["end"], ce)) for x in d["Exon"] if x["end"] >= cs and x["start"] <= ce], key=lambda t: -t[1]):
    for gp in range(e, s - 1, -1):
        k += 1; g2c[gp] = k
comp = {"A": "T", "C": "G", "G": "C", "T": "A"}
rows = []
for v, avi, q in zip(r.obs["variant"], np.asarray(r.X).ravel(), np.asarray(r.layers["quantiles"]).ravel()):
    cp = g2c.get(v.position); cons = prot = hg = ""
    if cp:
        i = (cp - 1) // 3 * 3; cod = cds[i:i + 3]; j = (cp - 1) % 3
        mc = cod[:j] + comp[v.alternate_bases] + cod[j + 1:]
        a1, a2 = str(Seq(cod).translate()), str(Seq(mc).translate())
        cons = "stop_gained" if a2 == "*" else ("synonymous" if a1 == a2 else "missense")
        prot = f"p.{seq3(a1)}{i // 3 + 1}{'Ter' if a2 == '*' else seq3(a2)}"
        hg = f"c.{cp}{comp[v.reference_bases]}>{comp[v.alternate_bases]}"
    rows.append(dict(variant_GRCh38=f"chr8:{v.position} {v.reference_bases}>{v.alternate_bases}", hgvs_c=hg, protein=prot,
                     consequence=cons, AVI=round(float(avi), 4), AVI_genome_quantile=round(float(q), 6)))
t = pd.DataFrame(rows)
t["flanking_c.687dup_PTC_proxy"] = t.protein.isin(["p.Glu258Ter", "p.Arg254Ter"])
t.to_csv("outputs/alphagenome_atlas_AVI_exon7_SNVs.tsv", sep="\t", index=False)
fi = []
for _, row in t[t["flanking_c.687dup_PTC_proxy"]].iterrows():
    pos = int(row.variant_GRCh38.split(":")[1].split()[0]); ref, alt = row.variant_GRCh38.split()[1].split(">")
    a = c.query_variant(genome.Variant("chr8", pos, ref, alt), requested_scorers=["AVI_SCORE_FEATURE_IMPORTANCE"])["AVI_SCORE_FEATURE_IMPORTANCE"]
    names = a.var["name"].tolist() if "name" in a.var else a.var.index.tolist()
    for n, val in zip(names, np.asarray(a.X).ravel()):
        fi.append(dict(variant=row.protein, feature=n, contribution=round(float(val), 4)))
pd.DataFrame(fi).to_csv("outputs/alphagenome_atlas_AVI_feature_importance_proxies.tsv", sep="\t", index=False)
open("outputs/alphagenome_atlas_insertion_query.txt", "w").write(f"chr8:42444688 C>CA (c.687dup): {ins_note}\n")
print(t.groupby("consequence").AVI.describe().round(3)); print(ins_note)
