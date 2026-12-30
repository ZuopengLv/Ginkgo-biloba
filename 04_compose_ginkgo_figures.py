# =====================================================================
# 04_compose_ginkgo_figures.py  (纯矢量 PDF 组版，兼容 pypdf 7.x / PyPDF2)
# 自动识别当前目录与上一级目录的 results/panels，一键输出 Fig. 1 – Fig. 4
# =====================================================================
from reportlab.pdfgen import canvas as rl_canvas
from reportlab.lib.colors import Color
from reportlab.lib.utils import ImageReader
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from PIL import Image

try:
    from pypdf import PdfReader, PdfWriter, Transformation
    from pypdf.generic import RectangleObject
except ImportError:
    from PyPDF2 import PdfReader, PdfWriter, Transformation
    from PyPDF2.generic import RectangleObject

import matplotlib
import os
import io
import shutil
import subprocess

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
SEARCH_DIRS = [
    os.path.join(BASE_DIR, "results", "panels"),
    os.path.join(os.path.dirname(BASE_DIR), "results", "panels"),
]
OUT_DIR = os.path.join(BASE_DIR, "results", "figures")

DPI      = 300
PX2PT    = 72.0 / DPI
W        = 2161
MARGIN   = 44
TITLE_H  = 54
BOX_PAD  = 18
CARD_GAP = 25
RADIUS   = 28


def find_fonts():
    ttf_dir = os.path.join(matplotlib.get_data_path(), "fonts", "ttf")
    candidates_b = [
        os.path.join(ttf_dir, "DejaVuSans-Bold.ttf"),
        "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf",
        "/System/Library/Fonts/Supplemental/Arial Bold.ttf",
    ]
    candidates_r = [
        os.path.join(ttf_dir, "DejaVuSans.ttf"),
        "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
        "/System/Library/Fonts/Supplemental/Arial.ttf",
    ]
    fb = next((p for p in candidates_b if os.path.exists(p)), None)
    fr = next((p for p in candidates_r if os.path.exists(p)), fb)
    if fb is None:
        raise FileNotFoundError("未找到 DejaVuSans-Bold.ttf 或 Arial Bold.ttf 字体文件")
    return fb, fr


FONT_B, FONT_R = find_fonts()
pdfmetrics.registerFont(TTFont("NatureBold", FONT_B))
pdfmetrics.registerFont(TTFont("NatureReg",  FONT_R))


def hex2rgb_01(h):
    h = h.lstrip("#")
    return tuple(int(h[i:i+2], 16) / 255.0 for i in (0, 2, 4))


def load_panel(name):
    stem = os.path.splitext(name)[0]
    for pdir in SEARCH_DIRS:
        pdf_path = os.path.join(pdir, stem + ".pdf")
        if os.path.exists(pdf_path):
            reader = PdfReader(pdf_path)
            page   = reader.pages[0]
            box    = page.cropbox
            return ("pdf", reader, page, float(box.left), float(box.bottom), float(box.width), float(box.height))
    for pdir in SEARCH_DIRS:
        png_path = os.path.join(pdir, stem + ".png")
        if os.path.exists(png_path):
            with Image.open(png_path) as im:
                pw_px, ph_px = im.size
            return ("png", None, png_path, 0.0, 0.0, pw_px * PX2PT, ph_px * PX2PT)
    raise FileNotFoundError(f"在 {SEARCH_DIRS} 中均未找到子图: {stem}.pdf / .png")


def export_png_preview(pdf_path, png_path, dpi=300):
    try:
        import fitz
        doc = fitz.open(pdf_path)
        doc[0].get_pixmap(dpi=dpi, alpha=False).save(png_path)
        return True
    except Exception:
        pass
    if shutil.which("pdftoppm"):
        stem = os.path.splitext(png_path)[0]
        subprocess.run(["pdftoppm", "-png", "-r", str(dpi), "-singlefile", pdf_path, stem], check=False)
        return os.path.exists(png_path)
    return False


def compose_rows(rows, out_stem):
    os.makedirs(OUT_DIR, exist_ok=True)
    CW           = W - 2 * MARGIN
    loaded_rows  = []
    row_heights  = []
    keep_readers = []

    for row in rows:
        n_cols  = len(row)
        avail_w = CW - CARD_GAP * (n_cols - 1)
        widths  = [int(avail_w * r[0]) for r in row[:-1]]
        widths.append(avail_w - sum(widths))

        infos = [load_panel(r[4]) for r in row]
        keep_readers.extend(inf[1] for inf in infos if inf[1] is not None)

        max_inner_h = max(
            int(round(sh * (cw - 2 * BOX_PAD) / sw))
            for (_, _, _, _, _, sw, sh), cw in zip(infos, widths)
        )
        card_h = BOX_PAD * 2 + TITLE_H + max_inner_h
        row_heights.append(card_h)
        loaded_rows.append(list(zip(widths, infos, row)))

    H = MARGIN * 2 + sum(row_heights) + CARD_GAP * (len(rows) - 1)
    W_pt, H_pt = W * PX2PT, H * PX2PT

    bg_buf = io.BytesIO()
    c = rl_canvas.Canvas(bg_buf, pagesize=(W_pt, H_pt))
    c.setFillColorRGB(1, 1, 1)
    c.rect(0, 0, W_pt, H_pt, stroke=0, fill=1)

    placements = []
    y_px = MARGIN
    for items, card_h_px in zip(loaded_rows, row_heights):
        x_px = MARGIN
        for cw_px, info, (_, tag, title, tint, _) in items:
            x0       = x_px * PX2PT
            w_pt     = cw_px * PX2PT
            h_pt     = card_h_px * PX2PT
            y_bottom = H_pt - (y_px + card_h_px) * PX2PT
            rad      = RADIUS * PX2PT

            r, g, b   = hex2rgb_01(tint)
            a         = 26.0 / 255.0
            col_left  = Color((1 - a) + a * r, (1 - a) + a * g, (1 - a) + a * b)
            col_right = Color(1, 1, 1)

            c.saveState()
            p = c.beginPath()
            p.roundRect(x0, y_bottom, w_pt, h_pt, rad)
            c.clipPath(p, stroke=0, fill=0)
            c.linearGradient(x0, y_bottom, x0 + w_pt, y_bottom, (col_left, col_right))
            c.restoreState()

            pad         = BOX_PAD * PX2PT
            title_h     = TITLE_H * PX2PT
            inner_w     = w_pt - 2 * pad
            inner_h     = h_pt - 2 * pad
            y_title_top = y_bottom + h_pt - pad

            tag_fs = 36 * PX2PT
            c.setFillColorRGB(0, 0, 0)
            c.setFont("NatureBold", tag_fs)
            c.drawString(x0 + pad, y_title_top - 32 * PX2PT, tag)
            tag_w = pdfmetrics.stringWidth(tag, "NatureBold", tag_fs)

            fs_px = 30
            while fs_px > 18 and pdfmetrics.stringWidth(title, "NatureReg", fs_px * PX2PT) > inner_w - tag_w - 26 * PX2PT:
                fs_px -= 2
            c.setFillColorRGB(0x1A / 255.0, 0x1A / 255.0, 0x1A / 255.0)
            c.setFont("NatureReg", fs_px * PX2PT)
            c.drawString(x0 + pad + tag_w + 16 * PX2PT, y_title_top - 30 * PX2PT, title)

            c.setStrokeColorRGB(0xCC / 255.0, 0xCC / 255.0, 0xCC / 255.0)
            c.setLineWidth(2 * PX2PT)
            c.roundRect(x0, y_bottom, w_pt, h_pt, rad, stroke=1, fill=0)

            kind, _, obj, sx0, sy0, sw, sh = info
            box_h = inner_h - title_h
            scale = min(inner_w / sw, box_h / sh)
            pw, ph = sw * scale, sh * scale
            px = x0 + pad + (inner_w - pw) / 2.0
            py = y_bottom + pad + (box_h - ph) / 2.0
            if kind == "png":
                c.drawImage(ImageReader(obj), px, py, width=pw, height=ph, mask="auto")
            else:
                placements.append((obj, sx0, sy0, scale, px, py, pw, ph))

            x_px += cw_px + CARD_GAP
        y_px += card_h_px + CARD_GAP

    c.save()
    bg_buf.seek(0)
    bg_reader   = PdfReader(bg_buf)
    writer      = PdfWriter()
    writer_page = writer.add_page(bg_reader.pages[0])

    for sub_page, sx0, sy0, scale, px, py, pw, ph in placements:
        tx  = px - sx0 * scale
        ty  = py - sy0 * scale
        ctm = Transformation().scale(scale, scale).translate(tx, ty)
        if hasattr(writer_page, "merge_transformed_page"):
            writer_page.merge_transformed_page(sub_page, ctm)
        else:
            sub_page.add_transformation(ctm)
            sub_page.trimbox = RectangleObject((px, py, px + pw, py + ph))
            writer_page.merge_page(sub_page)

    out_pdf = os.path.join(OUT_DIR, f"{out_stem}.pdf")
    out_png = os.path.join(OUT_DIR, f"{out_stem}.png")
    with open(out_pdf, "wb") as f:
        writer.write(f)

    png_ok = export_png_preview(out_pdf, out_png, dpi=DPI)
    print(f"Saved {out_stem}: {W} x {H} px ({W_pt:.1f} x {H_pt:.1f} pt)" + (" + PNG" if png_ok else ""))


# ---------- Fig. 1: 细菌群落分布 ----------
compose_rows([
    [
        (0.48, "a", "Bacterial phylum composition",             "#D6CCF8", "Fig1a_phylum.pdf"),
        (0.52, "b", "Differential bacterial classes (KW + BH)", "#B8C694", "Fig1b_diff.pdf"),
    ],
    [
        (0.48, "c", "Bacterial alpha diversity (Shannon)",      "#B8C694", "Fig1c_shannon.pdf"),
        (0.52, "d", "Bacterial beta diversity (PCoA)",          "#D6CCF8", "Fig1d_pcoa.pdf"),
    ]
], "Fig1_Bacteria_community")

# ---------- Fig. 2: 真菌群落分布 ----------
compose_rows([
    [
        (0.48, "a", "Fungal phylum composition",                "#D6CCF8", "Fig2a_phylum.pdf"),
        (0.52, "b", "Differential fungal classes (KW + BH)",    "#B8C694", "Fig2b_diff.pdf"),
    ],
    [
        (0.48, "c", "Fungal alpha diversity (Shannon)",         "#B8C694", "Fig2c_shannon.pdf"),
        (0.52, "d", "Fungal beta diversity (PCoA)",             "#D6CCF8", "Fig2d_pcoa.pdf"),
    ]
], "Fig2_Fungi_community")

# ---------- Fig. 3: 群落稳定性 AVD 与多样性耦合 ----------
compose_rows([
    [(1.00, "a", "Community stability (AVD) between bacteria and fungi", "#D6CCF8", "Fig3a_AVD_violin.pdf")],
    [(1.00, "b", "Bacterial AVD versus Shannon diversity",               "#B8C694", "Fig3b_AVD_vs_BactShannon.pdf")],
    [(1.00, "c", "Fungal AVD versus Shannon diversity",                  "#D6CCF8", "Fig3c_AVD_vs_FungiShannon.pdf")],
], "Fig3_AVD_stability")

# ---------- Fig. 4: 内生菌群与银杏叶代谢物关联 ----------
compose_rows([
    [
        (1.00, "a", "Endophytic bacteria–fungi correlation (Spearman + Holm)", "#D6CCF8", "Fig4a_Bact_Fungi_heatmap.pdf"),
    ],
    [
        (0.50, "b", "Endophytic bacteria × leaf metabolites",                  "#B8C694", "Fig4b_Bact_Metab_heatmap.pdf"),
        (0.50, "c", "Endophytic fungi × leaf metabolites",                     "#D6CCF8", "Fig4c_Fungi_Metab_heatmap.pdf"),
    ]
], "Fig4_Microbe_Metabolite_corr")

# ---------- Fig. 5: 细菌 FAPROTAX 与真菌 FungalTraits 功能预测 ----------
compose_rows([
    [(1.00, "a", "Bacterial functional prediction (FAPROTAX)",   "#D6CCF8", "Fig5a_FAPROTAX.pdf")],
    [(1.00, "b", "Fungal functional prediction (FungalTraits)",  "#B8C694", "Fig5b_FungalTraits.pdf")],
], "Fig5_Function_prediction")
