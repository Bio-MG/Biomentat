#!/usr/bin/env python3
"""
tools/compose_live_visuals.py — Compose V2 (2x2 live strip) and V3 (demo GIF).

Usage:
  python tools/compose_live_visuals.py \
      --panel-a path/to/a.png \
      --panel-b path/to/b.png \
      --panel-c path/to/c.png \
      --panel-d path/to/d.png
"""

import argparse
import os
import shutil
from PIL import Image, ImageDraw, ImageFont


def load_font(size: int, bold: bool = False):
    candidates = [
        "C:/Windows/Fonts/segoeuib.ttf" if bold else "C:/Windows/Fonts/segoeui.ttf",
        "C:/Windows/Fonts/arialbd.ttf" if bold else "C:/Windows/Fonts/arial.ttf",
        "C:/Windows/Fonts/calibrib.ttf" if bold else "C:/Windows/Fonts/calibri.ttf",
    ]
    for path in candidates:
        if os.path.exists(path):
            try:
                return ImageFont.truetype(path, size)
            except OSError:
                pass
    return ImageFont.load_default()


def fit_cover_or_contain(img: Image.Image, target_w: int, target_h: int, bg=(255, 255, 255)) -> Image.Image:
    """Resize preserving aspect ratio and pad cleanly onto target canvas."""
    img = img.convert("RGB")
    src_w, src_h = img.size
    scale = min(target_w / src_w, target_h / src_h)
    new_w = max(1, int(round(src_w * scale)))
    new_h = max(1, int(round(src_h * scale)))
    resized = img.resize((new_w, new_h), Image.Resampling.LANCZOS)
    canvas = Image.new("RGB", (target_w, target_h), bg)
    off_x = (target_w - new_w) // 2
    off_y = (target_h - new_h) // 2
    canvas.paste(resized, (off_x, off_y))
    return canvas


def build_v2_strip(panel_paths: list[str], labels: list[str], out_png: str, copy_github: str):
    navy = (15, 23, 42)
    teal = (13, 148, 136)
    bg = (241, 245, 249)
    border = (203, 213, 225)
    white = (255, 255, 255)
    muted = (203, 213, 225)

    canvas_w = 2400
    banner_h = 112
    pad = 28
    gap = 24
    header_h = 44
    cell_w = (canvas_w - 2 * pad - gap) // 2
    cell_img_h = int(round(cell_w * 9 / 16))
    cell_h = header_h + cell_img_h
    canvas_h = banner_h + pad + 2 * cell_h + gap + pad + 38

    canvas = Image.new("RGB", (canvas_w, canvas_h), bg)
    draw = ImageDraw.Draw(canvas)

    # Top banner
    draw.rectangle([0, 0, canvas_w, banner_h], fill=navy)
    draw.rectangle([0, banner_h - 6, canvas_w, banner_h], fill=teal)

    f_title = load_font(36, bold=True)
    f_sub = load_font(20, bold=False)
    f_panel = load_font(20, bold=True)
    f_foot = load_font(16, bold=False)

    draw.text((pad, 20), "Biomentat v1.7.0 — Live Application Interface (Offline-Strict Built-in Demos)",
              fill=white, font=f_title)
    draw.text((pad, 69), "R 4.6.2  ·  Bioconductor 3.24  ·  Seurat 6.0.1  ·  BPCells  ·  WebGL2  ·  Zero mandatory cloud calls",
              fill=muted, font=f_sub)

    positions = [
        (pad, banner_h + pad),
        (pad + cell_w + gap, banner_h + pad),
        (pad, banner_h + pad + cell_h + gap),
        (pad + cell_w + gap, banner_h + pad + cell_h + gap),
    ]

    for (x, y), path, label in zip(positions, panel_paths, labels):
        draw.rectangle([x - 2, y - 2, x + cell_w + 2, y + cell_h + 2], fill=border)
        draw.rectangle([x, y, x + cell_w, y + header_h], fill=navy)
        draw.rectangle([x, y + header_h - 3, x + cell_w, y + header_h], fill=teal)
        draw.text((x + 14, y + 10), label, fill=white, font=f_panel)
        img = Image.open(path)
        fitted = fit_cover_or_contain(img, cell_w, cell_img_h, bg=white)
        canvas.paste(fitted, (x, y + header_h))

    draw.text((pad, canvas_h - 28),
              "Composed reproducibly by tools/compose_live_visuals.py  ·  github.com/Bio-MG/Biomentat",
              fill=(100, 116, 139), font=f_foot)

    os.makedirs(os.path.dirname(out_png), exist_ok=True)
    canvas.save(out_png, format="PNG", optimize=True)
    os.makedirs(os.path.dirname(copy_github), exist_ok=True)
    shutil.copy2(out_png, copy_github)
    kb = os.path.getsize(out_png) / 1024
    print(f"[OK] V2 strip: {out_png} ({canvas_w}x{canvas_h}, {kb:.1f} KB)")


def build_v3_gif(arch_png: str, panel_paths: list[str], out_gif: str):
    frame_w, frame_h = 1200, 750
    bar_h = 62
    img_h = frame_h - bar_h
    navy = (15, 23, 42)
    teal = (13, 148, 136)
    white = (255, 255, 255)
    muted = (148, 163, 184)

    f_cap = load_font(22, bold=True)
    f_step = load_font(18, bold=False)

    slides = [
        (arch_png, "Biomentat v1.7.0 — 4-Layer Offline-Strict Multi-Omics Architecture"),
        (panel_paths[0], "Cross-Omics Hub — Concordance, Study Cart, Multi-Block & Drug Repurposing"),
        (panel_paths[1], "Bulk RNA-seq — Interactive WebGL2 Volcano Plot (GSE164073 Demo)"),
        (panel_paths[2], "Single-Cell Transcriptomics — Interactive UMAP & Clusters (GSE96583 Demo)"),
        (panel_paths[3], "Spatial Transcriptomics — Visium Tissue Map (stxBrain Demo)"),
    ]

    frames = []
    total = len(slides)
    for idx, (path, caption) in enumerate(slides, start=1):
        img = Image.open(path)
        canvas = Image.new("RGB", (frame_w, frame_h), (248, 250, 252))
        fitted = fit_cover_or_contain(img, frame_w, img_h, bg=(248, 250, 252))
        canvas.paste(fitted, (0, 0))
        draw = ImageDraw.Draw(canvas)
        draw.rectangle([0, img_h, frame_w, frame_h], fill=navy)
        draw.rectangle([0, img_h, frame_w, img_h + 4], fill=teal)
        draw.text((22, img_h + 19), caption, fill=white, font=f_cap)

        # Progress dots + step counter on right
        label_txt = f"{idx}/{total}"
        draw.text((frame_w - 58, img_h + 21), label_txt, fill=muted, font=f_step)
        dot_x0 = frame_w - 170
        dot_y = img_h + 31
        for di in range(1, total + 1):
            cx = dot_x0 + (di - 1) * 20
            col = teal if di == idx else (71, 85, 105)
            draw.ellipse([cx - 5, dot_y - 5, cx + 5, dot_y + 5], fill=col)

        # Quantize to 256 adaptive palette for compact GIF
        q = canvas.quantize(colors=256, method=Image.Quantize.MEDIANCUT)
        frames.append(q)

    os.makedirs(os.path.dirname(out_gif), exist_ok=True)
    frames[0].save(
        out_gif,
        format="GIF",
        save_all=True,
        append_images=frames[1:],
        duration=2500,
        loop=0,
        optimize=True,
    )
    mb = os.path.getsize(out_gif) / (1024 * 1024)
    print(f"[OK] V3 GIF: {out_gif} ({frame_w}x{frame_h}, {total} frames, {mb:.2f} MB)")
    if mb >= 8.0:
        raise RuntimeError(f"GIF exceeds 8 MB limit ({mb:.2f} MB)")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--panel-a", required=True)
    parser.add_argument("--panel-b", required=True)
    parser.add_argument("--panel-c", required=True)
    parser.add_argument("--panel-d", required=True)
    parser.add_argument("--arch", default="paper/figures/fig1_architecture.png")
    parser.add_argument("--out-v2", default="paper/figures/fig2_live_app_strip.png")
    parser.add_argument("--out-v2-gh", default=".github/assets/biomentat_live_strip.png")
    parser.add_argument("--out-v3", default=".github/assets/biomentat_demo.gif")
    args = parser.parse_args()

    panels = [args.panel_a, args.panel_b, args.panel_c, args.panel_d]
    for p in panels + [args.arch]:
        if not os.path.exists(p):
            raise FileNotFoundError(f"Missing input image: {p}")

    labels = [
        "(a) Cross-Omics Hub (Wave 2 IA Reform)",
        "(b) Bulk RNA-seq — Interactive WebGL2 Volcano (GSE164073 Demo)",
        "(c) Single-Cell Transcriptomics — Interactive UMAP (GSE96583 Demo)",
        "(d) Spatial Transcriptomics — Visium Tissue Map (stxBrain Demo)",
    ]

    build_v2_strip(panels, labels, args.out_v2, args.out_v2_gh)
    build_v3_gif(args.arch, panels, args.out_v3)


if __name__ == "__main__":
    main()
