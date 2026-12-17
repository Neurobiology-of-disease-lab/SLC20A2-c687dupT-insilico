"""Figure 7: PPTX (panels + legend text box with margins) and TIFF rendered from that PPTX.
Input: figures/Fig7_panels.png (ag2_supp_figure.py). Output: figures/FigS_AlphaGenome2_SLC20A2_c687dup.{pptx,tif}
"""
import subprocess, tempfile, shutil, os
from pathlib import Path
from PIL import Image
from pptx import Presentation
from pptx.util import Inches, Pt

PANELS = "figures/Fig7_panels.png"
OUT = Path("figures/FigS_AlphaGenome2_SLC20A2_c687dup")

LEGEND = [
    ("Figure 7. ", True), ("Predicted transcription and coding-sequence folding of ", False), ("SLC20A2", "i"), (" c.687dupT. ", False),
    ("(A) ", True), ("Exons 8 to 5 of the ", False), ("SLC20A2", "i"),
    (" MANE Select transcript (ENST00000520262, minus strand). The orange line marks c.687dupT in exon 6 "
     "(GRCh38 chr8:42,444,688 C>CA), and the purple line marks the premature stop codon it creates in exon 7 "
     "(codon 257). ", False),
    ("(B) ", True),
    ("RNA-seq coverage predicted by AlphaGenome 2 for the reference (REF, grey) and variant (ALT, red) alleles "
     "in brain tissue, astrocytes and brain endothelial cells. The two alleles give almost identical profiles. "
     "ALT predictions were shifted back to reference coordinates to correct for the 1\u2011nt insertion. ", False),
    ("(C) ", True),
    ("Minimum free energy (MFE) and centroid secondary structures of the PiT2-WT and PiT2-TR coding sequences "
     "(1,959 and 1,960 nt) predicted by the RNAfold web server (default settings), with the free energy of each "
     "structure; bases are coloured by base-pair probability (blue, 0; red, 1). AlphaGenome does not model NMD, which was assessed separately (Table 2).", False),
]

w_px, h_px = Image.open(PANELS).size
M = 0.5                      # margin (in)
IMG_W = 9.0
IMG_H = IMG_W * h_px / w_px
LEG_H = 1.75
prs = Presentation()
prs.slide_width = Inches(IMG_W + 2 * M)
prs.slide_height = Inches(M + IMG_H + 0.2 + LEG_H + M)
s = prs.slides.add_slide(prs.slide_layouts[6])
s.shapes.add_picture(PANELS, Inches(M), Inches(M), width=Inches(IMG_W))
tb = s.shapes.add_textbox(Inches(M), Inches(M + IMG_H + 0.2), Inches(IMG_W), Inches(LEG_H))
tf = tb.text_frame; tf.word_wrap = True
for m in ("margin_left", "margin_right", "margin_top", "margin_bottom"):
    setattr(tf, m, 0)
p = tf.paragraphs[0]
for text, style in LEGEND:
    r = p.add_run(); r.text = text
    r.font.name = "Calibri"; r.font.size = Pt(11)
    r.font.bold = style is True
    r.font.italic = style == "i"
prs.save(str(OUT) + ".pptx")

# TIFF from the PPTX itself (LibreOffice -> PDF -> 300 dpi raster)
tmp = Path(tempfile.mkdtemp())
shutil.copy(str(OUT) + ".pptx", tmp / "fig7.pptx")
subprocess.run(["soffice", "--headless", "--convert-to", "pdf", "--outdir", str(tmp), str(tmp / "fig7.pptx")],
               check=True, capture_output=True)
import pymupdf
pg = pymupdf.open(tmp / "fig7.pdf")[0]
pix = pg.get_pixmap(dpi=300)
pix.save(tmp / "fig7.png")
Image.open(tmp / "fig7.png").convert("RGB").save(str(OUT) + ".tif", dpi=(300, 300), compression="tiff_lzw")
shutil.copy(tmp / "fig7.png", str(OUT) + "_preview.png")
print("saved", OUT.with_suffix(".pptx"), OUT.with_suffix(".tif"), pix.width, "x", pix.height)
