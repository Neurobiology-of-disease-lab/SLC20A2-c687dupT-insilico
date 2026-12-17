"""AlphaGenome 2 figures for SLC20A2 c.687dup.

Fig S-AG-native : AlphaGenome's own plot_components style (as in the official tutorials).
Fig AG-main     : manuscript-oriented zoom (exons 5-8) with panel letters + legend.
Input: figures/ag2_predict_variant.pkl (from ag2_predict.py).
"""
import os
import pickle
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from alphagenome.data import gene_annotation, genome
from alphagenome.data import transcript as transcript_utils
from alphagenome.visualization import plot_components as pc

OUT = "figures/"
d = pickle.load(open(OUT + "ag2_predict_variant.pkl", "rb"))
v, outs = d["variant"], d["outs"]
ALIGN = os.environ.get("AG_ALIGN", "1") == "1"

# AlphaGenome 2 returns ALT tracks in ALT-sequence coordinates: after the 1-nt insertion every ALT
# position is shifted by +1 (verified: ALT[i] ~ REF[i-1] right of the variant). Re-align ALT to REF
# coordinates (drop the inserted base) so ALT-REF differences are not edge artefacts.
VP = 42444688 - d["interval"].start          # 0-based index right after the anchor base C


def realign(o):
    import copy
    o = copy.deepcopy(o)
    for name in ["rna_seq", "splice_sites", "splice_site_usage", "dnase", "atac", "cage"]:
        td = getattr(o.alternate, name, None)
        if td is not None and td.values is not None:
            vals = td.values
            vals[VP:-1] = vals[VP + 1:].copy()
    return o


if ALIGN:
    outs = {k: realign(o) for k, o in outs.items()}

import os
GTF = os.environ.get("AG_GTF", "gencode.v46.annotation.gtf.gz.feather")  # from storage.googleapis.com/alphagenome/reference/gencode/hg38/
gtf = pd.read_feather(GTF)
gtf_t = gene_annotation.filter_to_mane_select_transcript(gene_annotation.filter_protein_coding(gtf))
tx_ext = transcript_utils.TranscriptExtractor(gtf_t)

GENE = genome.Interval("chr8", 42416000, 42502000, strand="-")      # SLC20A2 MANE span (+margin)
ZOOM = genome.Interval("chr8", 42436700, 42460300, strand="-")      # exons 5-8 (dup ex6, PTC ex7)
VA = [pc.VariantAnnotation([v], alpha=0.8)]


def save(fig, name):
    for ext in ("png", "pdf"):
        fig.savefig(OUT + f"{name}.{ext}", dpi=200, bbox_inches="tight", facecolor="white")
    fig.savefig(OUT + f"{name}.tif", dpi=300, bbox_inches="tight", facecolor="white",
                pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig); print("saved", name)


def minus(td):
    return td.filter_to_nonpositive_strand()


# ---------------------------------------------------------------- 1) native AlphaGenome figures
for cond, o in outs.items():
    ref, alt = o.reference, o.alternate
    fig = pc.plot(
        [
            pc.TranscriptAnnotation(tx_ext.extract(GENE)),
            pc.OverlaidTracks(tdata={"REF": minus(ref.rna_seq), "ALT": minus(alt.rna_seq)},
                              colors={"REF": "dimgrey", "ALT": "red"},
                              ylabel_template="RNA_SEQ: {biosample_name} ({strand})\n{name}"),
            pc.Sashimi(ref.splice_junctions.filter_to_strand("-"),
                       ylabel_template="REF junctions: {biosample_name}\n{name}"),
            pc.Sashimi(alt.splice_junctions.filter_to_strand("-"),
                       ylabel_template="ALT junctions: {biosample_name}\n{name}"),
            pc.Tracks(tdata=minus(alt.rna_seq) - minus(ref.rna_seq), filled=True,
                      ylabel_template="ALT−REF RNA_SEQ\n{biosample_name} ({strand})\n{name}"),
            pc.Tracks(tdata=alt.dnase - ref.dnase, filled=True,
                      ylabel_template="ALT−REF DNASE\n{biosample_name}\n{name}"),
            pc.Tracks(tdata=alt.atac - ref.atac, filled=True,
                      ylabel_template="ALT−REF ATAC\n{biosample_name}\n{name}"),
            pc.Tracks(tdata=minus(alt.cage) - minus(ref.cage), filled=True,
                      ylabel_template="ALT−REF CAGE\n{biosample_name} ({strand})\n{name}"),
        ],
        annotations=VA, interval=GENE,
        title=f"AlphaGenome 2 — SLC20A2 c.687dup (chr8:42444688 C>CA), {cond}" + (" — ALT re-aligned to REF coordinates" if ALIGN else " — raw API output"),
    )
    save(fig, "AG2_native_" + cond.replace(" ", "_") + ("_aligned" if ALIGN else "_raw"))

# ---------------------------------------------------------------- 2) manuscript zoom figure
if not ALIGN:
    raise SystemExit
COND = ["brain", "brain astrocyte", "brain endothelial cell"]
jfirst = lambda jd: jd.filter_tracks([i == 0 for i in range(jd.num_tracks)])
first = lambda td: td.select_tracks_by_index([0]) if td.num_tracks > 1 else td
components = [pc.TranscriptAnnotation(tx_ext.extract(ZOOM), fig_height=0.6)]
for c in COND:
    o = outs[c]
    components.append(pc.OverlaidTracks(
        tdata={"REF": first(minus(o.reference.rna_seq)), "ALT": first(minus(o.alternate.rna_seq))},
        colors={"REF": "dimgrey", "ALT": "red"},
        ylabel_template=c.replace("brain ", "") .capitalize() + "\nRNA-seq ({strand})"))
b = outs["brain"]
components += [
    pc.OverlaidTracks(tdata={"REF": first(minus(b.reference.splice_site_usage)),
                             "ALT": first(minus(b.alternate.splice_site_usage))},
                      colors={"REF": "dimgrey", "ALT": "red"},
                      ylabel_template="Brain\nsplice-site usage"),
    pc.Sashimi(jfirst(b.reference.splice_junctions.filter_to_strand("-")),
               ylabel_template="Brain REF\njunctions"),
    pc.Sashimi(jfirst(b.alternate.splice_junctions.filter_to_strand("-")),
               ylabel_template="Brain ALT\njunctions"),
]
fig = pc.plot(components, annotations=VA, interval=ZOOM, despine_keep_bottom=True,
              title="")
fig.set_size_inches(14, fig.get_size_inches()[1])

# panel letters: A = gene model, B = RNA-seq (3 rows), C = splice-site usage, D = junctions
fig.subplots_adjust(bottom=0.20)
axes = fig.axes
print([(i, round(a.get_position().y0,3), round(a.get_position().y1,3), a.get_ylabel()[:25]) for i, a in enumerate(axes)])
lab = {"A": axes[1], "B": axes[2], "C": axes[5], "D": axes[6]}
for L, ax in lab.items():
    bb = ax.get_position()
    fig.text(0.005, bb.y1, L, fontsize=22, fontweight="bold", va="top")
legend = (
    "A, MANE Select transcript of SLC20A2 (ENST00000520262; exons 5–8 shown, minus strand) with the c.687dup "
    "variant position (exon 6; hg38 chr8:42,444,688 C>CA). The premature termination codon lies in exon 7.  "
    "B, AlphaGenome 2 predicted RNA-seq coverage (minus strand) for the reference (REF, grey) and alternate "
    "(ALT, red) alleles in brain tissue, brain astrocytes and brain endothelial cells; the tracks overlap, "
    "indicating no predicted change in transcription or exon coverage.  "
    "C, Predicted splice-site usage in brain for REF and ALT.  "
    "D, Predicted splice junctions (sashimi) in brain for REF and ALT; no novel or lost junction is predicted.  "
    "ALT predictions were re-aligned to reference coordinates (the inserted base removed) before plotting.  "
    "AlphaGenome models transcription, splicing and chromatin from DNA sequence; it does not model "
    "translation-dependent mRNA decay (NMD), so these panels address only splicing/regulatory side effects."
)
fig.text(0.01, 0.01, legend, fontsize=11, wrap=True, va="bottom", ha="left")
save(fig, "AG2_main_SLC20A2_c687dup")
