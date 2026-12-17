"""NMDetective-AI (local CPU) for SLC20A2 — writes outputs/ tables.

Run from inside the NMDetectiveAI repo (commit 3c04f01) with the `nmdai` conda env:
  cp run_nmdai_all.py <repo>/ && cd <repo> && python run_nmdai_all.py <this folder>/outputs <this folder>/NMDetectiveAI_SLC20A2.bed

1) Validation: every published precomputed SLC20A2 stop-gain prediction (ENST00000520262) recomputed locally.
2) c.687dup mutant transcript: primary (training-style) encoding + sensitivity encodings; WT reference.
"""
import sys, time
import numpy as np, pandas as pd, torch
from genome_kit import Genome
from NMD.modeling.TrainerConfig import TrainerConfig
from NMD.modeling.models.NMDetectiveAI import NMDetectiveAI
from NMD.utils import load_model
from NMD.config import DEFAULT_MODEL_PATH, GENCODE_VERSION
from NMD.data.transcripts import create_six_track_encoding, find_transcript

OUT, BED = sys.argv[1], sys.argv[2]
torch.set_num_threads(8)
cfg = TrainerConfig()
model = NMDetectiveAI(hidden_dims=cfg.dnn_hidden_dims, dropout=cfg.dnn_dropout, random_init=cfg.random_init,
                      use_mlm=cfg.Orthrus_MLM, activation_function=cfg.activation_function,
                      use_layer_norm=cfg.use_layer_norm)
load_model(model, DEFAULT_MODEL_PATH, device="cpu"); model.eval()


def pred(x):
    with torch.no_grad():
        return float(model(torch.tensor(x, dtype=torch.float)[None], torch.tensor([x.shape[0]])).squeeze())


g = Genome(GENCODE_VERSION)
tr = find_transcript(g, "ENST00000520262")
utr5 = sum(len(e) for e in tr.utr5s); lcds = sum(len(e) for e in tr.cdss)
wt = create_six_track_encoding(tr.id.split(".")[0])
OH = {"A": [1, 0, 0, 0], "C": [0, 1, 0, 0], "G": [0, 0, 1, 0], "T": [0, 0, 0, 1]}

# ---- 1) validation against all published SLC20A2 predictions
bed = pd.read_csv(BED, sep="\t")
bed = bed[bed.transcriptId.str.startswith("ENST00000520262")]
rows = []
t0 = time.time()
for _, r in bed.iterrows():
    s = wt.copy(); p = utr5 + (int(r.aaPosition) - 1) * 3
    s[p:p + 3, :4] = np.array([OH[b] for b in r.mutCodon])
    rows.append(dict(variant=r["name"], aa_position=int(r.aaPosition), ref_codon=r.refCodon, mut_codon=r.mutCodon,
                     published=float(r.prediction), local=round(pred(s), 4)))
val = pd.DataFrame(rows); val["abs_diff"] = (val.local - val.published).abs().round(4)
val.to_csv(f"{OUT}/nmdetectiveai_validation_SLC20A2.tsv", sep="\t", index=False)
print(f"validation n={len(val)} max|diff|={val.abs_diff.max():.4f} ({time.time()-t0:.0f}s)", flush=True)

# ---- 2) c.687dup
seq = "".join("ACGT"[i] for i in wt[:, :4].argmax(1))
assert seq[utr5 + 680:utr5 + 687] == "TTTTTTT"
ins = utr5 + 687                                  # extra T after c.687 (HGVS 3' rule)
L = wt.shape[0]
oh = np.insert(wt[:, :4], ins, OH["T"], axis=0)
spl_wt = np.where(wt[:, 5] == 1)[0]
spl_shift = np.zeros(L + 1); spl_shift[[q if q < ins else q + 1 for q in spl_wt]] = 1
spl_noshift = np.zeros(L + 1); spl_noshift[spl_wt] = 1


def cds_track(n_cds_nt):
    c = np.zeros(L + 1); c[utr5:utr5 + n_cds_nt:3] = 1; return c


enc = {
    "primary: codon track over mutant CDS, splice track shifted (+1)": (cds_track(lcds + 1), spl_shift),
    "sensitivity: codon track +1 extra mark": (cds_track(lcds + 4), spl_shift),
    "sensitivity: splice track not shifted": (cds_track(lcds + 1), spl_noshift),
    "sensitivity: WT annotation tracks (frame not shifted)": (np.insert(wt[:, 4], ins, 0), np.insert(wt[:, 5], ins, 0)),
}
res = [dict(input="WT transcript (no PTC)", score=round(pred(wt), 4))]
for name, (c, sp) in enc.items():
    res.append(dict(input="c.687dup — " + name, score=round(pred(np.concatenate([oh, c[:, None], sp[:, None]], 1)), 4)))
s = wt.copy(); p = utr5 + 256 * 3; s[p:p + 3, :4] = np.array([OH[b] for b in "TAA"])
res.append(dict(input="WT + TAA at codon 257 (SNV-equivalent PTC)", score=round(pred(s), 4)))
res = pd.DataFrame(res)
res["transcript"] = tr.id; res["model"] = "NMDetectiveAI.pt (commit 3c04f01), CPU selective_scan_ref"
res.to_csv(f"{OUT}/nmdetectiveai_variant_scores.tsv", sep="\t", index=False)
print(res.to_string(), flush=True)
