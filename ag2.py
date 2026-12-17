import os, pandas as pd
from alphagenome.data import genome
from alphagenome.models.v2 import dna_client as dc
m = dc.create(os.environ['ALPHAGENOME_API_KEY'])
c = pd.read_csv("conditions.csv")  # m.supported_conditions().to_csv(...); idc = c.columns[0]; namec = c.columns[2]
want = ['brain','brain astrocyte','brain endothelial cell','brain smooth muscle cell','brain pericyte']
conds = c[c[namec].isin(want)][[idc,namec]].values.tolist(); print(conds)
v = genome.Variant('chr8', 42444688, 'C', 'CA', name='SLC20A2_c.687dupT')
iv = v.reference_interval.resize(dc.SEQUENCE_LENGTH_1MB)
rows=[]
for cid,cname in conds:
    for ad in m.score_variant(iv, v, condition=cid):
        obs = ad.obs.copy(); var = ad.var.copy()
        df = pd.DataFrame(ad.X, index=obs.index, columns=var.index)
        if 'gene_name' in obs: df = df[obs['gene_name'].astype(str).eq('SLC20A2').values] if obs['gene_name'].astype(str).eq('SLC20A2').any() else df
        scorer = str(ad.uns.get('variant_scorer', ''))[:70]
        for g, r in df.iterrows():
            for tr, val in r.items():
                rows.append(dict(condition=cname, scorer=scorer, gene=obs.loc[g].get('gene_name', g) if 'gene_name' in obs else g, track=var.loc[tr].get('name', tr) if 'name' in var else tr, output=var.loc[tr].get('output_type','') if 'output_type' in var else '', score=float(val)))
out = pd.DataFrame(rows); out.to_csv('ag2_scores.csv', index=False)
print(out.shape)
print(out.assign(a=out.score.abs()).sort_values('a',ascending=False).groupby(['condition','scorer']).head(1).drop(columns='a').to_string(max_colwidth=60))
