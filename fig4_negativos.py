#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Figure 4 - the explanations that do not hold.

Five panels, each ruling out one alternative account of the dark fraction:
a) mobile-element adjacency against a within-contig permutation
b) share of dark genes inside candidate ICE regions
c) runs of consecutive dark genes, observed against expected
d) within-genome family size, dark against annotated
e) GC3 of dark genes with a homologue, against annotated

Usage:
    python3 fig4_negativos.py [tabelas/] [out.pdf]
"""

import csv
import os
import random
import sys

INK = "#1a1a1a"
CINZA = "#9a9a9a"
LARANJA = "#d1600a"
AZUL = "#2a6ebb"
VERDE = "#4a9d5f"

DIR = sys.argv[1] if len(sys.argv) > 1 else "tabelas"
OUT = sys.argv[2] if len(sys.argv) > 2 else "figuras/fig4_negativos.pdf"


def fim(msg=""):
    if msg:
        print(msg)
    print("=== fig4_negativos.py terminou ===")
    sys.exit(0)


def le(nome):
    c = os.path.join(DIR, nome)
    if not os.path.exists(c):
        print("nao encontrei %s" % c)
        return None
    with open(c, encoding="utf-8", errors="replace") as fh:
        linhas = list(csv.DictReader(fh, delimiter="\t"))
    print("%-26s %3d linhas" % (nome, len(linhas)))
    return linhas or None


def col(linhas, *nomes):
    for alvo in nomes:
        for c in linhas[0]:
            if (c or "").strip().lower() == alvo.strip().lower():
                return c
    return None


def num(v):
    try:
        f = float(v)
    except (TypeError, ValueError):
        return None
    return f if f == f else None


def par(linhas, cx, cy):
    """Pares (x, y) de duas colunas, descartando o que nao for numero."""
    out = []
    for r in linhas:
        x, y = num(r.get(cx)), num(r.get(cy))
        if x is not None and y is not None:
            out.append((x, y))
    return out


def mediana(v):
    v = sorted(v)
    n = len(v)
    if not n:
        return None
    return v[n // 2] if n % 2 else (v[n // 2 - 1] + v[n // 2]) / 2.0


adj = le("mge_adjacency.tsv")
ice = le("ice_ice.tsv")
runs = le("dark_dark_runs.tsv")
sig = le("dark_dark_signal.tsv")
real = le("dark_dark_reality.tsv")
if not all((adj, ice, runs, sig, real)):
    fim("falta ao menos uma tabela; nenhum painel foi desenhado")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

plt.rcParams.update({
    "font.size": 8, "axes.labelsize": 8.5, "xtick.labelsize": 7.5,
    "ytick.labelsize": 7.5, "legend.fontsize": 7.5,
    "axes.edgecolor": INK, "axes.linewidth": 0.8,
    "xtick.direction": "out", "ytick.direction": "out",
    "pdf.fonttype": 42, "ps.fonttype": 42,
})

fig, eixos = plt.subplots(2, 3, figsize=(7.2, 4.9))
(a, b, c), (d, e, vazio) = eixos
vazio.axis("off")
random.seed(7)


def diagonal(ax, pts, rotx, roty, cor):
    """Dispersao com a linha de igualdade; usada nos paineis c, d, e."""
    if not pts:
        ax.text(0.5, 0.5, "sem dado", transform=ax.transAxes, ha="center",
                va="center", color=CINZA, fontsize=8)
        return
    lo = min(min(x for x, _ in pts), min(y for _, y in pts))
    hi = max(max(x for x, _ in pts), max(y for _, y in pts))
    folga = (hi - lo) * 0.08 or 0.1
    lo, hi = lo - folga, hi + folga
    ax.plot([lo, hi], [lo, hi], color=CINZA, lw=0.9, ls=(0, (4, 3)), zorder=1)
    ax.scatter([x for x, _ in pts], [y for _, y in pts], s=16, facecolor=cor,
               edgecolor="white", lw=0.4, zorder=3)
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    ax.set_aspect("equal")
    ax.set_xlabel(rotx)
    ax.set_ylabel(roty)


# ---- a) adjacencia de elementos moveis -----------------------------------
c_w = col(adj, "Window")
c_z = col(adj, "Z")
janelas = []
for r in adj:
    w, z = (r.get(c_w) or "").strip(), num(r.get(c_z))
    if w and z is not None:
        janelas.append((w, z))
ordem_w = sorted({w for w, _ in janelas}, key=lambda v: num(v) if num(v) else v)
print("painel a: janelas %s" % ", ".join(ordem_w))
a.axhspan(-2, 2, color=CINZA, alpha=0.15, zorder=0, lw=0)
a.axhline(0, color=CINZA, lw=0.8, zorder=1)
for i, w in enumerate(ordem_w):
    zs = [z for ww, z in janelas if ww == w]
    xs = [i + random.uniform(-0.1, 0.1) for _ in zs]
    a.scatter(xs, zs, s=14, facecolor=LARANJA, edgecolor="white", lw=0.4,
              alpha=0.85, zorder=3)
    m = mediana(zs)
    a.plot([i - 0.22, i + 0.22], [m, m], color=INK, lw=1.8, zorder=4,
           solid_capstyle="butt")
a.set_xticks(range(len(ordem_w)))
a.set_xticklabels(ordem_w)
a.set_xlabel("window (genes)")
a.set_ylabel("z against permutation")
a.set_xlim(-0.5, len(ordem_w) - 0.5)

# ---- b) genes dark dentro de regioes ICE ---------------------------------
c_mb = col(ice, "Mb")
c_pd = col(ice, "Pct_dark_in")
pts_b = par(ice, c_mb, c_pd)
b.scatter([x for x, _ in pts_b], [y for _, y in pts_b], s=16,
          facecolor=AZUL, edgecolor="white", lw=0.4, zorder=3)
b.set_xlabel("genome size (Mb)")
b.set_ylabel("dark genes inside ICE regions (%)")
b.set_ylim(bottom=0)
b.margins(x=0.08)
if pts_b:
    print("painel b: mediana %.2f%%, maximo %.2f%%" % (
        mediana([y for _, y in pts_b]), max(y for _, y in pts_b)))

# ---- c) corridas de genes dark -------------------------------------------
c_ro = col(runs, "Runs_ge5")
c_re = col(runs, "Expected_runs_ge5")
diagonal(c, par(runs, c_re, c_ro), "expected runs of 5 or more",
         "observed runs of 5 or more", VERDE)

# ---- d) paralogia ---------------------------------------------------------
d_a = col(sig, "anot pct>=2")
d_e = col(sig, "escuro pct>=2")
diagonal(d, par(sig, d_a, d_e), "annotated families with 2+ copies (%)",
         "dark families with 2+ copies (%)", LARANJA)

# ---- e) GC3 ---------------------------------------------------------------
e_a = col(real, "GC3 anot")
e_h = col(real, "GC3 hom")
diagonal(e, par(real, e_a, e_h), "GC3, annotated genes",
         "GC3, dark genes with a homologue", AZUL)

for eixo, letra in zip((a, b, c, d, e), ("a)", "b)", "c)", "d)", "e)")):
    for lado in ("top", "right"):
        eixo.spines[lado].set_visible(False)
    eixo.text(-0.26, 1.06, letra, transform=eixo.transAxes, fontsize=10,
              fontweight="bold", va="bottom", ha="left")

fig.tight_layout(w_pad=2.2, h_pad=2.0)
os.makedirs(os.path.dirname(OUT) or ".", exist_ok=True)
fig.savefig(OUT, bbox_inches="tight")
plt.close(fig)
print("escrito: %s" % OUT)
fim()
