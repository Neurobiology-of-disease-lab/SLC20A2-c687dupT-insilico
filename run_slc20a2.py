"""NMDetective-AI local CPU run for SLC20A2 c.687dup (hg38 chr8:42444688 C>CA).

1) Validation: reproduce published precomputed scores for SNV PTCs
   (Glu258Ter TAA = 0.6920, Arg254Ter TGA = 0.6901, Gln264Ter TAG = 0.7888).
2) Variant: full mutant transcript via GenomeKit VariantGenome (authors' own function).
"""
import sys, time
import numpy as np, torch
from genome_kit import Genome
from NMD.modeling.TrainerConfig import TrainerConfig
from NMD.modeling.models.NMDetectiveAI import NMDetectiveAI
from NMD.utils import load_model
from NMD.config import DEFAULT_MODEL_PATH, GENCODE_VERSION
from NMD.data.transcripts import (create_six_track_encoding, create_six_track_encoding_with_variant,
                                  find_transcript)

torch.set_num_threads(8)
cfg = TrainerConfig()
model = NMDetectiveAI(hidden_dims=cfg.dnn_hidden_dims, dropout=cfg.dnn_dropout, random_init=cfg.random_init,
                      use_mlm=cfg.Orthrus_MLM, activation_function=cfg.activation_function,
                      use_layer_norm=cfg.use_layer_norm)
load_model(model, DEFAULT_MODEL_PATH, device="cpu")
model.eval()


def predict(seq):
    x = torch.tensor(seq, dtype=torch.float)[None]
    with torch.no_grad():
        return float(model(x, torch.tensor([x.shape[1]])).squeeze())


genome = Genome(GENCODE_VERSION)
tr = find_transcript(genome, "ENST00000520262")
print("transcript", tr.id, "strand", tr.strand, flush=True)
utr5 = sum(len(e) for e in tr.utr5s)
wt = create_six_track_encoding(tr.id.split(".")[0])
OH = {"T": [0, 0, 0, 1], "A": [1, 0, 0, 0], "G": [0, 0, 1, 0]}

t0 = time.time()
print("WT (no PTC):", round(predict(wt), 4), flush=True)
for codon, stop, pub in [(258, "TAA", 0.6920), (254, "TGA", 0.6901), (264, "TAG", 0.7888)]:
    s = wt.copy(); p = utr5 + (codon - 1) * 3
    s[p:p + 3, :4] = np.array([OH[b] for b in stop])
    print(f"validation codon {codon} {stop}: local {predict(s):.4f}  published {pub:.4f}", flush=True)
print(f"({time.time() - t0:.0f} s for 4 predictions)", flush=True)

mut = create_six_track_encoding_with_variant("ENST00000520262", "chr8:42444688:C:CA", genome=genome)
print("mutant length", mut.shape[0], "WT length", wt.shape[0])
print("c.687dup (frameshift, PTC codon 257): NMDetective-AI =", round(predict(mut), 4), flush=True)
