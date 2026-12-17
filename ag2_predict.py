"""AlphaGenome 2: REF/ALT predictions for SLC20A2 c.687dup (hg38 chr8:42444688 C>CA); saved as pickle."""
import os, pickle
from alphagenome.data import genome
from alphagenome.models.v2 import dna_client as dc
m = dc.create(os.environ["ALPHAGENOME_API_KEY"])
v = genome.Variant("chr8", 42444688, "C", "CA", name="SLC20A2 c.687dup")
iv = v.reference_interval.resize(dc.SEQUENCE_LENGTH_1MB)
O = dc.OutputType
outs = {}
for cid, name in [("UBERON:0000955", "brain"), ("UBERON:0000955_CL:0000127", "brain astrocyte"),
                  ("UBERON:0000955_CL:0000115", "brain endothelial cell")]:
    outs[name] = m.predict_variant(iv, v, condition=cid,
        requested_outputs=[O.RNA_SEQ, O.SPLICE_SITES, O.SPLICE_SITE_USAGE, O.SPLICE_JUNCTIONS, O.DNASE, O.ATAC, O.CAGE])
    print(name, "ok", flush=True)
pickle.dump({"variant": v, "interval": iv, "outs": outs}, open("figures/ag2_predict_variant.pkl", "wb"))
o = outs["brain"]
print(type(o.reference), [a for a in dir(o.reference) if not a.startswith("_")])
for a in ["rna_seq", "splice_sites", "splice_site_usage", "splice_junctions", "dnase", "atac", "cage"]:
    x = getattr(o.reference, a, None)
    print(a, None if x is None else (type(x).__name__, getattr(x, "values", None).shape if hasattr(x, "values") and x.values is not None else "", list(x.metadata.columns)[:8] if hasattr(x, "metadata") else ""))
