#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Figure 5 - selection on dark genes, by class and by breadth.

a) paired comparison per genome pair: dN/dS of annotated genes against
   dN/dS of dark genes, with the line of equality. Points above the line
   are pairs where dark genes evolve faster.
b) dN/dS by breadth band (narrow / mid / wide), annotated and dark side by
   side, one point per pair with the median marked.

Usage:
    python3 fig5_dnds.py <dnds_classes_pares.tsv> <dnds_largura_pares.tsv> \
            [out.pdf] [--min-ds 0.005]

--min-ds descarta as duplas em que qualquer das duas classes tem dS abaixo do
piso. Com dS perto de zero o quociente nao e estimavel: a variancia explode e
o omega das duas classes sobe junto em direcao a 1, comprimindo a razao. O
corte nao muda a conclusao -- e so por isso que ele e defensavel.
"""

import csv
import os
import sys

INK = "#1a1a1a"
CINZA = "#9a9a9a"
LARANJA = "#d1600a"
AZUL = "#2a6ebb"
GENERO_COR = {}
PALETA = ["#d1600a", "#2a6ebb", "#4a9d5f", "#8e5ba6", "#c2426b", "#7a7a7a"]

FAIXAS = ("narrow", "mid", "wide")


def fim(msg=""):
    if msg:
        print(msg)
    print("=== fig5_dnds.py terminou ===")
    sys.exit(0)


def le(caminho):
    if not os.path.exists(caminho):
        fim("nao encontrei: %s" % caminho)
    with open(caminho, encoding="utf-8", errors="replace") as fh:
        linhas = list(csv.DictReader(fh, delimiter="\t"))
    if not linhas:
        fim("tabela vazia: %s" % caminho)
    return linhas


def col(linhas, nome):
    """Nome exato da coluna, ignorando caixa e espacos nas bordas."""
    alvo = nome.strip().lower()
    for c in linhas[0]:
        if (c or "").strip().lower() == alvo:
            return c
    return None


def num(v):
    try:
        f = float(v)
    except (TypeError, ValueError):
        return None
    return f if f == f else None


argv = list(sys.argv[1:])
MIN_DS = 0.0
if "--min-ds" in argv:
    _i = argv.index("--min-ds")
    try:
        MIN_DS = float(argv[_i + 1])
    except (IndexError, ValueError):
        fim("--min-ds pede um numero, por exemplo --min-ds 0.005")
    argv = argv[:_i] + argv[_i + 2:]

CLS = argv[0] if len(argv) > 0 else "dnds_classes_pares.tsv"
LRG = argv[1] if len(argv) > 1 else "dnds_largura_pares.tsv"
OUT = argv[2] if len(argv) > 2 else "figuras/fig5_dnds.pdf"
if MIN_DS > 0:
    print("piso de dS: %.4f em ambas as classes (estimabilidade do quociente)"
          % MIN_DS)

classes = le(CLS)
largura = le(LRG)

c_an = col(classes, "annotated dN/dS")
c_dk = col(classes, "dark dN/dS")
c_gen = col(classes, "Genus")
if not c_an or not c_dk:
    print("colunas de dN/dS nao encontradas em %s" % CLS)
    print("presentes: %s" % ", ".join(classes[0]))
    fim()

c_ads = col(classes, "annotated dS")
c_dds = col(classes, "dark dS")
if MIN_DS > 0 and not (c_ads and c_dds):
    fim("--min-ds pede as colunas 'annotated dS' e 'dark dS' em %s" % CLS)

pares, cortados = [], 0
for r in classes:
    a, d = num(r[c_an]), num(r[c_dk])
    if a is None or d is None or a <= 0 or d <= 0:
        continue
    if MIN_DS > 0:
        sa, sd = num(r[c_ads]), num(r[c_dds])
        if sa is None or sd is None or min(sa, sd) < MIN_DS:
            cortados += 1
            continue
    pares.append((a, d, (r.get(c_gen) or "?").strip()))
if cortados:
    print("painel a: %d duplas abaixo do piso de dS" % cortados)

if not pares:
    fim("nenhum par com dN/dS nas duas classes em %s" % CLS)

acima = sum(1 for a, d, _ in pares if d > a)
generos = sorted({g for _, _, g in pares})
for i, g in enumerate(generos):
    GENERO_COR[g] = PALETA[i % len(PALETA)]

print("painel a: %d pares utilizaveis de %d linhas" % (len(pares), len(classes)))
print("          dark > annotated em %d (%.0f%%)" % (acima, 100.0 * acima / len(pares)))
print("          generos: %s" % ", ".join(generos))

# painel b
dados_b = {}
for faixa in FAIXAS:
    c_sa = col(largura, "%s annotated dS" % faixa)
    c_sd = col(largura, "%s dark dS" % faixa)
    for cls, rot in (("annotated", "annotated"), ("dark", "dark")):
        c = col(largura, "%s %s dN/dS" % (faixa, cls))
        vals = []
        if c:
            for r in largura:
                v = num(r[c])
                if v is None or v <= 0:
                    continue
                if MIN_DS > 0 and c_sa and c_sd:
                    sa, sd = num(r[c_sa]), num(r[c_sd])
                    if sa is None or sd is None or min(sa, sd) < MIN_DS:
                        continue
                vals.append(v)
        dados_b[(faixa, rot)] = vals
    print("painel b: %-6s annotated n=%-3d  dark n=%-3d" % (
        faixa, len(dados_b[(faixa, "annotated")]), len(dados_b[(faixa, "dark")])))

if not any(dados_b.values()):
    print("nenhuma coluna de faixa encontrada em %s" % LRG)
    print("presentes: %s" % ", ".join(largura[0]))
    fim()

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

plt.rcParams.update({
    "font.size": 8, "axes.labelsize": 9, "xtick.labelsize": 8,
    "ytick.labelsize": 8, "legend.fontsize": 8,
    "axes.edgecolor": INK, "axes.linewidth": 0.8,
    "xtick.direction": "out", "ytick.direction": "out",
    "pdf.fonttype": 42, "ps.fonttype": 42,
})

fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 3.5))

# ---- a) anotado contra dark, por par -------------------------------------
lim = max(max(x for x, _, _ in pares), max(y for _, y, _ in pares)) * 1.08
a.plot([0, lim], [0, lim], color=CINZA, lw=0.9, ls=(0, (4, 3)), zorder=1)
for g in generos:
    xs = [x for x, _, gg in pares if gg == g]
    ys = [y for _, y, gg in pares if gg == g]
    a.scatter(xs, ys, s=26, facecolor=GENERO_COR[g], edgecolor="white",
              lw=0.5, zorder=3, label=g)
a.set_xlim(0, lim)
a.set_ylim(0, lim)
a.set_aspect("equal")
a.set_xlabel("dN/dS, annotated genes")
a.set_ylabel("dN/dS, dark genes")
a.spines["top"].set_visible(False)
a.spines["right"].set_visible(False)
a.legend(loc="lower right", frameon=False, handletextpad=0.3,
         borderaxespad=0.2, labelspacing=0.3)

# ---- b) por faixa de largura ---------------------------------------------
import random
random.seed(5)
pos, rotulos = [], []
for i, faixa in enumerate(FAIXAS):
    for j, (cls, cor, face) in enumerate((("annotated", AZUL, "white"),
                                          ("dark", LARANJA, LARANJA))):
        x0 = i * 1.0 + (j - 0.5) * 0.3
        vals = dados_b[(faixa, cls)]
        if not vals:
            continue
        xs = [x0 + random.uniform(-0.055, 0.055) for _ in vals]
        b.scatter(xs, vals, s=16, facecolor=face, edgecolor=cor, lw=0.9,
                  alpha=0.75, zorder=3)
        vs = sorted(vals)
        n = len(vs)
        med = vs[n // 2] if n % 2 else (vs[n // 2 - 1] + vs[n // 2]) / 2
        b.plot([x0 - 0.12, x0 + 0.12], [med, med], color=cor, lw=2.0, zorder=4,
               solid_capstyle="butt")
    pos.append(i * 1.0)
    rotulos.append(faixa)

b.set_xticks(pos)
b.set_xticklabels(rotulos)
b.set_xlabel("breadth of the gene cluster")
b.set_ylabel("dN/dS")
_vmax = max(v for vals in dados_b.values() if vals for v in vals)
b.set_ylim(0, _vmax * 1.32)
b.margins(x=0.12)
b.spines["top"].set_visible(False)
b.spines["right"].set_visible(False)
b.legend(handles=[
    Line2D([], [], color=AZUL, marker="o", ls="none", ms=5,
           markerfacecolor="white", label="annotated"),
    Line2D([], [], color=LARANJA, marker="o", ls="none", ms=5,
           markerfacecolor=LARANJA, label="dark")],
    loc="upper left", frameon=False, handletextpad=0.3, borderaxespad=0.2,
    labelspacing=0.3)

for eixo, letra in ((a, "a)"), (b, "b)")):
    eixo.text(-0.17, 1.04, letra, transform=eixo.transAxes, fontsize=10,
              fontweight="bold", va="bottom", ha="left")

fig.tight_layout()
os.makedirs(os.path.dirname(OUT) or ".", exist_ok=True)
fig.savefig(OUT, bbox_inches="tight")
plt.close(fig)
print("escrito: %s" % OUT)
fim()
