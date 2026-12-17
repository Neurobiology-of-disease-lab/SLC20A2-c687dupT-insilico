"""NMDetective-AI: SLC20A2 c.687dup (ENST00000520262), encoded like the authors' training
encoding (create_6track_onehot_sequence): mutant mRNA, codon track every 3 nt over the mutant CDS,
splice track at (shifted) exon ends."""
import numpy as np, torch
from genome_kit import Genome, Variant, VariantGenome
from NMD.modeling.TrainerConfig import TrainerConfig
from NMD.modeling.models.NMDetectiveAI import NMDetectiveAI
from NMD.utils import load_model
from NMD.config import DEFAULT_MODEL_PATH, GENCODE_VERSION
from NMD.data.transcripts import create_six_track_encoding, create_one_hot_encoding, find_transcript

torch.set_num_threads(8)
cfg = TrainerConfig()
model = NMDetectiveAI(hidden_dims=cfg.dnn_hidden_dims, dropout=cfg.dnn_dropout, random_init=cfg.random_init,
                      use_mlm=cfg.Orthrus_MLM, activation_function=cfg.activation_function,
                      use_layer_norm=cfg.use_layer_norm)
load_model(model, DEFAULT_MODEL_PATH, device="cpu"); model.eval()
pred = lambda s: float(model(torch.tensor(s, dtype=torch.float)[None], torch.tensor([s.shape[0]])).squeeze().detach())

g = Genome(GENCODE_VERSION)
tr = find_transcript(g, "ENST00000520262")
utr5 = sum(len(e) for e in tr.utr5s); lcds = sum(len(e) for e in tr.cdss)
wt = create_six_track_encoding(tr.id.split(".")[0])
L = wt.shape[0]
seq = "".join("ACGT"[i] if r.any() else "N" for r, i in zip(wt[:, :4], wt[:, :4].argmax(1)))
cds = seq[utr5:utr5 + lcds]
assert cds[680:687] == "TTTTTTT", cds[675:695]
ins = utr5 + 687                                  # c.687dupT -> extra T after c.687 (HGVS 3' rule)

# authors' VariantGenome one-hot for the mutant (independent check of the inserted sequence)
vg = VariantGenome(g, Variant("chr8", 42444688 - 1, "C", "CA", g))
oh_vg = create_one_hot_encoding(vg.transcripts[tr.id], vg)

oh = np.insert(wt[:, :4], ins, [0, 0, 0, 1], axis=0)
print("one-hot identical to GenomeKit VariantGenome:", oh.shape == oh_vg.shape and np.array_equal(oh, oh_vg))
mseq = seq[:ins] + "T" + seq[ins:]
stop = next(i for i in range(utr5, len(mseq), 3) if mseq[i:i + 3] in ("TAA", "TAG", "TGA"))
print("new stop codon #", (stop - utr5) // 3 + 1, mseq[stop:stop + 3])

# (1) training-style encoding: codon track over mutant CDS, splice track shifted after insertion
cds_tr = np.zeros(L + 1); cds_tr[utr5:utr5 + lcds + 1:3] = 1
spl_wt = np.where(wt[:, 5] == 1)[0]
spl = np.zeros(L + 1); spl[[p if p < ins else p + 1 for p in spl_wt]] = 1
enc1 = np.concatenate([oh, cds_tr[:, None], spl[:, None]], axis=1)
# (2) sensitivity: WT annotation tracks, zero row inserted (frame track not shifted)
enc2 = np.concatenate([oh, np.insert(wt[:, 4:], ins, [0, 0], axis=0)], axis=1)

with torch.no_grad():
    print(f"WT transcript:                           {pred(wt):.4f}")
    print(f"c.687dup  (training-style encoding):     {pred(enc1):.4f}")
    print(f"c.687dup  (WT tracks, sensitivity):      {pred(enc2):.4f}")
    s = wt.copy(); p = utr5 + 256 * 3; s[p:p + 3, :4] = [[0,0,0,1],[1,0,0,0],[1,0,0,0]]
    print(f"WT + TAA at codon 257 (SNV-equivalent):  {pred(s):.4f}")
