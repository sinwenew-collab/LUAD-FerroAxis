"""
Unified Q1 Publication Plotting Theme for Python (LUAD_FerroAxis).
Pure white canvas, no outer box, no top/right spines, no gridlines,
editable PDF fonttype=42, colorblind-safe high-contrast dual-axis palette.
"""

import os
import matplotlib.pyplot as plt

PAL_AXIS = {"Defense": "#B83A2D", "Vulnerability": "#2364AA"}
PAL_RISK = {"Low": "#2364AA", "High": "#B83A2D"}
PAL_TISSUE = {"Normal": "#2364AA", "Tumor": "#B83A2D", "LN_Met": "#6A3D9A"}
PAL_RESP = {"Responder": "#2A9D8F", "Non-Responder": "#B83A2D"}
PAL_ECOTYPE = ["#B83A2D", "#2364AA", "#2A9D8F", "#D9822B", "#6A3D9A", "#2D3142"]
PAL_ACCENT = ["#2364AA", "#B83A2D", "#2A9D8F", "#D9822B", "#6A3D9A", "#2D3142"]


def format_stars(p):
    if p is None or p != p:
        return ""
    if p < 0.001:
        return "***"
    if p < 0.01:
        return "**"
    if p < 0.05:
        return "*"
    return "ns"


def format_pval(p):
    if p is None or p != p:
        return "NA"
    if p < 1e-4:
        return f"{p:.1e}"
    return f"{p:.4f}"


def apply_pub_theme(base_size=13):
    plt.rcParams.update({
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.weight": "bold",
        "axes.labelweight": "bold",
        "axes.titleweight": "bold",
        "axes.titlesize": base_size + 2,
        "axes.labelsize": base_size + 1,
        "xtick.labelsize": base_size - 1,
        "ytick.labelsize": base_size - 1,
        "legend.fontsize": base_size - 1.5,
        "legend.title_fontsize": base_size - 0.5,
        "figure.facecolor": "#FFFFFF",
        "axes.facecolor": "#FFFFFF",
        "savefig.facecolor": "#FFFFFF",
        "axes.edgecolor": "#111111",
        "axes.linewidth": 0.85,
        "xtick.major.width": 0.8,
        "ytick.major.width": 0.8,
        "xtick.major.size": 4.5,
        "ytick.major.size": 4.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": False,
        "lines.linewidth": 1.4,
    })


def style_axes_pub(ax):
    ax.set_facecolor("#FFFFFF")
    ax.grid(False)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_linewidth(0.85)
    ax.spines["bottom"].set_linewidth(0.85)
    ax.spines["left"].set_color("#111111")
    ax.spines["bottom"].set_color("#111111")
    for lbl in ax.get_xticklabels() + ax.get_yticklabels():
        lbl.set_fontweight("bold")
        lbl.set_color("#111111")
    return ax


def save_pub_fig(fig, filename_base, out_dir, dpi=300):
    os.makedirs(out_dir, exist_ok=True)
    pdf_path = os.path.join(out_dir, f"{filename_base}.pdf")
    png_path = os.path.join(out_dir, f"{filename_base}.png")
    fig.savefig(pdf_path, format="pdf", bbox_inches="tight", facecolor="#FFFFFF")
    fig.savefig(png_path, format="png", dpi=dpi, bbox_inches="tight", facecolor="#FFFFFF")
    print(f"Saved: {os.path.join(out_dir, filename_base)} (.pdf & .png)")
