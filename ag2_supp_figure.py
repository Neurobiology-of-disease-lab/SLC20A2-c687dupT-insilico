"""Supplementary Figure S1 — SLC20A2 c.687dup: splicing / transcription (AlphaGenome 2) and mRNA folding (RNAfold).

Panels: A gene model (exons 8-5) with c.687dup + PTC; B REF/ALT RNA-seq (3 brain cell types, ALT re-aligned);
C RNAfold MFE/centroid structures of PiT2-WT/-TR mRNA
(tiles rendered from RNAfold web server SVG output, 2026-12-15, outputs/rnafold_web_2026-12-15 -> figures/rnafold_tiles/; MFE = minimum free energy of the MFE structure, not ensemble energy).
Input: figures/ag2_predict_variant.pkl (ag2_predict.py); GENCODE v46 feather via env AG_GTF.
"""
import io, os, pickle
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.ticker import FuncFormatter
from PIL import Image, ImageChops
from alphagenome.data import gene_annotation, genome
from alphagenome.data import transcript as transcript_utils
from alphagenome.visualization import plot_components as pc

FD = "/Applications/Microsoft Word.app/Contents/Resources/DFonts/"
for f in ("Calibri.ttf", "Calibrib.ttf", "Calibrii.ttf"):
    fm.fontManager.addfont(FD + f)
plt.rcParams.update({"font.family": "Calibri", "font.size": 15})
DPI = 250

d = pickle.load(open("figures/ag2_predict_variant.pkl", "rb"))
v, iv, outs = d["variant"], d["interval"], d["outs"]
VP = 42444688 - iv.start
for o in outs.values():  # re-align ALT (1-nt insertion -> +1 shift downstream of the variant)
    for name in ["rna_seq", "splice_sites", "splice_site_usage", "dnase", "atac", "cage"]:
        td = getattr(o.alternate, name, None)
        if td is not None and td.values is not None:
            td.values[VP:-1] = td.values[VP + 1:].copy()

gtf = pd.read_feather(os.environ["AG_GTF"])
tx = transcript_utils.TranscriptExtractor(
    gene_annotation.filter_to_mane_select_transcript(gene_annotation.filter_protein_coding(gtf)))
ZOOM = genome.Interval("chr8", 42436700, 42460300, strand="-")
COND = [("brain", "Brain tissue"), ("brain astrocyte", "Astrocyte"), ("brain endothelial cell", "Endothelial cell")]
first = lambda t: t.select_tracks_by_index([0])
jfirst = lambda j: j.filter_tracks([i == 0 for i in range(j.num_tracks)])
minus = lambda t: t.filter_to_nonpositive_strand()

# ---------------------------------------------------------------- A-C (AlphaGenome)
ptc = genome.Variant("chr8", 42439615, "N", "N")
ann = [pc.VariantAnnotation([v, ptc], labels=["c.687dupT", "PTC (codon 257)"], use_default_labels=False,
                            colors=["orange", "purple"], alpha=0.9)]
comps = [pc.TranscriptAnnotation(tx.extract(ZOOM), fig_height=0.7)]
for k, lab in COND:
    o = outs[k]
    comps.append(pc.OverlaidTracks(tdata={"REF": first(minus(o.reference.rna_seq)),
                                          "ALT": first(minus(o.alternate.rna_seq))},
                                   colors={"REF": "dimgrey", "ALT": "red"},
                                   ylabel_template=lab + "\nRNA-seq"))
b = outs["brain"]
f1 = pc.plot(comps, annotations=ann, interval=ZOOM, title="", despine_keep_bottom=True)
f1.set_size_inches(14, 6.6)
for ax in f1.axes:
    ax.yaxis.label.set_size(15); ax.tick_params(labelsize=12)
f1.subplots_adjust(left=0.20, right=0.89)
# uniform, right-aligned row labels (gene name + track names) at the same x position
tax = f1.axes[1]
for t in list(tax.texts):
    if t.get_text().strip() == "SLC20A2":
        t.remove()
tax.set_ylabel("SLC20A2", fontstyle="italic")
for ax in f1.axes[1:]:
    lab = ax.yaxis.label
    lab.set_rotation(0); lab.set_horizontalalignment("right"); lab.set_multialignment("right"); lab.set_verticalalignment("center")
    lab.set_size(16)
    ax.yaxis.set_label_coords(-0.035, 0.5)
# REF/ALT legend outside each track, on the right
for i, ax in enumerate(f1.axes[2:]):
    lg = ax.get_legend()
    if lg is None:
        continue
    h = list(lg.legend_handles); l = [t.get_text() for t in lg.get_texts()]
    lg.remove()
    ax.legend(h, l, loc="center left", bbox_to_anchor=(1.005, 0.5), frameon=False, fontsize=15)
f1.axes[-1].xaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{x / 1e6:.3f}"))
f1.axes[-1].xaxis.get_offset_text().set_visible(False)
f1.axes[-1].set_xlabel("chr8 position (Mb, hg38)", fontsize=15)
pos = {"A": f1.axes[1].get_position().y1, "B": f1.axes[2].get_position().y1}
buf = io.BytesIO(); f1.savefig(buf, dpi=DPI, facecolor="white"); plt.close(f1)
im = Image.open(buf).convert("RGB")
top = max(ImageChops.difference(im, Image.new("RGB", im.size, "white")).getbbox()[1] - 40, 0)
H0 = im.height
im1 = im.crop((0, top, im.width, im.height))
pos = {k: 1 - ((1 - y) * H0 - top) / (H0 - top) for k, y in pos.items()}

# ---------------------------------------------------------------- D (RNAfold)
TILES = [("tile0.png", "PiT2-WT", "−733.70"), ("tile1.png", "PiT2-TR", "−734.60"),
         ("tile2.png", "PiT2-WT", "−572.71"), ("tile3.png", "PiT2-TR", "−576.21")]
f2 = plt.figure(figsize=(14, 4.4))
for i, (fn, lab, dg) in enumerate(TILES):
    a = f2.add_axes([0.02 + i * 0.245, 0.12, 0.225, 0.64])
    a.imshow(Image.open("figures/rnafold_tiles/" + fn)); a.axis("off")
    a.set_title(lab, fontsize=17, pad=4)
    a.text(0.5, -0.05, f"ΔG = {dg} kcal/mol", transform=a.transAxes, ha="center", va="top", fontsize=15)
f2.text(0.255, 0.96, "MFE structure", ha="center", va="top", fontsize=18, fontweight="bold")
f2.text(0.745, 0.96, "Centroid structure", ha="center", va="top", fontsize=18, fontweight="bold")
f2.add_artist(plt.Line2D([0.5, 0.5], [0.05, 0.9], color="lightgrey", lw=1))
buf = io.BytesIO(); f2.savefig(buf, dpi=DPI, facecolor="white"); plt.close(f2)
im2 = Image.open(buf).convert("RGB")

# ---------------------------------------------------------------- compose + legend
legend = (
    "Supplementary Figure S1. In silico assessment of transcription and mRNA folding for SLC20A2 c.687dup.  "
    "A, MANE Select transcript ENST00000520262 (exons 8–5; minus strand) showing c.687dup in exon 6 "
    "(GRCh38 chr8:42,444,688 C>CA; orange) and the resulting premature termination codon in exon 7 (codon 257; purple).  "
    "B, AlphaGenome 2 predicted RNA-seq coverage for the reference (REF, grey) and variant (ALT, red) alleles in brain "
    "tissue, astrocytes and brain endothelial cells. The curves overlap.  "
    "C, RNAfold minimum free energy (MFE) and centroid secondary structures of the PiT2-WT and PiT2-TR coding sequences, "
    "with their free energies. The variant leaves global folding essentially unchanged.  "
    "AlphaGenome 2 (ALL_FOLDS, 1-Mb window); ALT outputs were re-aligned to reference coordinates for the 1-nt "
    "insertion. AlphaGenome does not model translation-dependent mRNA decay; NMD was assessed separately (Table 2)."
)
W = max(im1.width, im2.width)
# panels only (legend goes into the PPTX text box -> build_fig7.py)
fig = plt.figure(figsize=(W / DPI, (im1.height + im2.height) / DPI), dpi=DPI)
H = fig.get_figheight() * DPI
fig.add_axes([0, 1 - im1.height / H, im1.width / W, im1.height / H]).imshow(im1)
fig.add_axes([0, 0, im2.width / W, im2.height / H]).imshow(im2)
for a in fig.axes:
    a.axis("off")
top1 = 1 - im1.height / H
for L, yf in pos.items():
    fig.text(0.008, top1 + yf * im1.height / H, L, fontsize=30, fontweight="bold", va="top")
fig.text(0.008, top1 - 0.005, "C", fontsize=30, fontweight="bold", va="top")
out = "figures/Fig7_panels"
fig.savefig(out + ".png", dpi=DPI, facecolor="white")
print("saved", out)
