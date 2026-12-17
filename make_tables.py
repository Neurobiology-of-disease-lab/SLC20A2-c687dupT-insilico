"""Tables 1, 2 and combined — SLC20A2 c.687dup NMD analysis (booktabs style, Calibri).

Output: table1.tif, table2.tif, table_combined.tif (+ .png/.pdf) in this folder.
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from pathlib import Path

FD = "/Applications/Microsoft Word.app/Contents/Resources/DFonts/"
F = {k: fm.FontProperties(fname=FD + f) for k, f in
     {"r": "Calibri.ttf", "b": "Calibrib.ttf", "i": "Calibrii.ttf", "bi": "Calibriz.ttf"}.items()}
OUT = Path(__file__).parent
W_PX, DPI, FS, LINE = 2150, 200, 17.5, 0.285
XL, XR = 0.019, 0.981
COLS = [0.019, 0.250, 0.605]
T, Fa = "True", "False"
SUS = [(T, "b"), (" (Susceptible)", "r")]
MANE = [("ENST00000520262 (MANE Select)", "r")]
UCSC = [("uc003xpe.5 (UCSC; CDS = MANE)", "r")]

# ---------------------------------------------------------------- data
# Values verified in ANALIZ_NOTLARI.md / DENETIM_BIRLESIK_RAPOR.md (2026-11-24).
MASONMD = ([("masonmd", "b"), (" (R)", "r")], [
    ("Target Transcript", [("UCSC hg19 (CDS = MANE)", "r")]),
    ("Mutant Transcript NMD", SUS),
    ("Wild-Type (WT) NMD", [(Fa, "b")]),
    ("Presence of PTC", [(T, "b")]),
    ("PTC Position (mutant CDS, nt)", [("769", "r")]),
    ("Last Exon-Exon Junction (nt)", [("1793 (tool-internal); WT c.1794", "r")]),
    ("Coding Exon Count‡", [("10", "r")]),
])
AENMD = ([("aenmd", "b")], [
    ("Target Transcript", [("Ensembl v105; MANE (GENCODE v43)", "r")]),
    ("PTC Generated", [(T, "b")]),
    ("Located in Last Exon", [(Fa, "b")]),
    ("Penultimate-Exon 50 nt Rule", [(Fa, "b")]),
    ("Start-Proximal / CSS Escape", [(Fa, "b")]),
    ("Single-Exon Transcript", [(Fa, "b")]),
    ("Long Exon (≥407 nt)", [(Fa, "b")]),
])
NMDET_B = ([("NMDetective-B", "b"), (" (2019)", "r")], [
    ("Target Transcript", [("uc003xpe.5 (CDS = MANE)", "r")]),
    ("Class Score at PTC*", [("0.65 (NMD class)", "r")]),
    ("NMD Predicted", SUS),
])
NMDET_A = ([("NMDetective-A", "b"), (" (2019)", "r")], [
    ("Target Transcript", [("uc003xpe.5 (CDS = MANE)", "r")]),
    ("PTC Position (hg38)", [("chr8:42,439,614–42,439,616", "r")]),
    ("Score at PTC*", [("0.61", "r")]),
    ("Last-Exon PTCs (range)", [("0.08–0.19", "r")]),
    ("Maximum for SLC20A2 PTCs", [("0.67", "r")]),
    ("NMD Predicted†", [(T, "b"), (" (vs last-exon PTCs)", "r")]),
])
NMDAP = ([("NMDap", "b"), (" (2026)", "r")], [
    ("Target Transcript", MANE),
    ("Stop-gain SNVs, codons 246–273*", [("1.44–1.48", "r")]),
    ("Escape Threshold (authors)", [("< 0.65", "r")]),
    ("NMD Predicted", SUS),
])
NMDET_AI = ([("NMDetective-AI", "b"), (" (2026)", "r")], [
    ("Target Transcript", [("ENST00000520262.5 (CDS = MANE)", "r")]),
    ("Score (mutant transcript)", [("0.65", "r")]),
    ("Genome-wide percentile", [("77th", "r")]),
    ("Last-Exon PTCs (mean)", [("−0.48", "r")]),
    ("NMD Predicted†", [(T, "b"), (" (vs last-exon PTCs)", "r")]),
])

TABLES = {
    "table1": ([("Table 1: ", "b"), ("In silico nonsense-mediated mRNA decay (NMD) escape and susceptibility "
                "analysis for ", "r"), ("SLC20A2 ", "i"), ("c.687dup variant using rule-based prediction tools.", "r")],
               "Software / Package", [MASONMD, AENMD, NMDET_B]),
    "table2": ([("Table 2: ", "b"), ("In silico quantitative prediction of nonsense-mediated mRNA decay (NMD) "
                "for ", "r"), ("SLC20A2 ", "i"), ("c.687dup variant using machine-learning-based models.", "r")],
               "Software / Model", [NMDET_A, NMDAP, NMDET_AI]),
    "table_combined": ([],
                       "Software / Model",
                       ["Rule-based / decision-tree tools", MASONMD, AENMD, NMDET_B,
                        "Machine-learning-based models", NMDET_A, NMDAP, NMDET_AI]),
}


# ---------------------------------------------------------------- renderer
def render(name, caption, col0, items):
    n_rows = sum(len(it[1]) for it in items if not isinstance(it, str))
    n_grp = sum(1 for it in items if not isinstance(it, str))
    n_sub = sum(1 for it in items if isinstance(it, str))
    H = 0.30 + 2 * LINE + 0.35 + LINE + 0.25 + n_rows * LINE + n_grp * 0.23 + n_sub * (LINE + 0.12) + 0.30
    fig = plt.figure(figsize=(W_PX / DPI, H), dpi=DPI)
    r = fig.canvas.get_renderer()
    y = lambda inch: 1 - inch / H

    def runs(x, yy, parts, wrap=None):
        line = 0.0
        for txt, st in parts:
            words = txt.split(" ") if wrap else [txt]
            for k, w in enumerate(words):
                if wrap and w == "":
                    continue
                s = (w + (" " if (k < len(words) - 1 or txt.endswith(" ")) else "")) if wrap else w
                t = fig.text(x, yy - line, s, fontproperties=F[st], fontsize=FS)
                wd = t.get_window_extent(r).width / fig.bbox.width
                if wrap and x + wd > wrap:
                    t.remove(); line += LINE * 0.98 / H; x = XL
                    t = fig.text(x, yy - line, s, fontproperties=F[st], fontsize=FS)
                x += wd
        return line

    def rule(inch, lw):
        fig.lines.append(plt.Line2D([XL, XR], [y(inch)] * 2, lw=lw, color="black", transform=fig.transFigure))

    cur = 0.30
    if caption:
        extra = runs(XL, y(cur + 0.2), caption, wrap=XR)
        cur += 0.2 + extra * H + 0.35
    else:
        cur = 0.15
    rule(cur, 1.6); cur += LINE + 0.05
    for x, h in zip(COLS, [col0, "Parameter / Feature", "Value / Status"]):
        fig.text(x, y(cur), h, fontproperties=F["b"], fontsize=FS)
    cur += 0.17; rule(cur, 0.9); cur += LINE + 0.06
    groups = [it for it in items if not isinstance(it, str)]
    gi = 0
    for it in items:
        if isinstance(it, str):                       # italic sub-heading row
            fig.text(XL, y(cur), it, fontproperties=F["bi"], fontsize=FS)
            cur += 0.17; rule(cur, 0.5); cur += LINE + 0.06
            continue
        gname, rows = it
        top = cur
        for p, v in rows:
            fig.text(COLS[1], y(cur), p, fontproperties=F["r"], fontsize=FS)
            runs(COLS[2], y(cur), v)
            cur += LINE
        runs(COLS[0], y((top + cur - LINE) / 2), gname)
        gi += 1
        cur += -LINE + 0.17
        rule(cur, 1.6 if gi == len(groups) else 0.9)
        cur += LINE + 0.06
    for ext in ("tif", "png", "pdf"):
        fig.savefig(OUT / f"{name}.{ext}", dpi=300, facecolor="white",
                    **({"pil_kwargs": {"compression": "tiff_lzw"}} if ext == "tif" else {}))
    plt.close(fig)
    print("saved", OUT / f"{name}.tif")


if __name__ == "__main__":
    for name, (cap, col0, items) in TABLES.items():
        render(name, cap, col0, items)
