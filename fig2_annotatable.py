#!/usr/bin/env python3
"""
fig2_annotatable.py -- Figura 2: a fracao anotavel cai com o tamanho do genoma.

Quatro paineis:
  a) fracao anotavel contra tamanho, 169 genomas, cor por classe do GTDB
  b) a mesma fracao contra fragmentacao, mostrando que nao e artefato de montagem
  c) GC3 por classe de gene contra o GC do contig, mostrando que os genes
     escuros tem sinal de codificacao
  d) contrastes filogeneticamente independentes, com o contraste profundo da
     ordem marcado sobre a reta ajustada so no contexto

Saida em PDF. Todo o texto da figura em ingles.

Uso:
    python3 fig2_annotatable.py <phylum_phylum.tsv> <phylum_contrasts.tsv> \\
            <dark_dark_reality.tsv> <saida.pdf>
"""
import csv
import math
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

INK = "#1b1f23"
CINZA = "#9aa0a6"
FOCO = "#1f6feb"        # a ordem
OUTRO = "#c76a00"

le = lambda c: [{k: (v or "").strip() for k, v in r.items()}
                for r in csv.DictReader(open(c, encoding="utf-8"), delimiter="\t")]
num = lambda v: float(v) if v not in ("", None) else None


def estilo():
    plt.rcParams.update({
        "font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9,
        "legend.fontsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.linewidth": 0.8, "xtick.direction": "out", "ytick.direction": "out",
        "legend.frameon": False, "axes.titlelocation": "left",
        "axes.titleweight": "normal", "savefig.dpi": 400,
        "savefig.bbox": "tight", "pdf.fonttype": 42, "ps.fonttype": 42,
        "figure.autolayout": False})


def letra(ax, t):
    ax.text(-0.17, 1.03, t, transform=ax.transAxes, fontsize=10,
            fontweight="bold", va="bottom", ha="left")


def reta(xs, ys):
    n = len(xs); mx = sum(xs) / n; my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    syy = sum((y - my) ** 2 for y in ys)
    b = sxy / sxx
    return b, my - b * mx, (sxy / math.sqrt(sxx * syy) if sxx and syy else 0)


def main():
    if len(sys.argv) < 5:
        sys.exit(__doc__)
    f_phy, f_con, f_real, saida = sys.argv[1:5]
    estilo()

    phy = [r for r in le(f_phy) if num(r["Mb"]) and num(r["Fraction"])]
    real = le(f_real)
    con = le(f_con) if f_con != "-" else []
    print(f">> {len(phy)} genomas, {len(real)} com GC3, {len(con)} contrastes")

    fig, axes = plt.subplots(2, 2, figsize=(7.2, 6.0))
    (a, b), (c, d) = axes

    # ---- a) fracao contra tamanho ----
    ordem_set = lambda r: r["Set"].lower() not in ("contexto", "context")
    def cor_de(r):
        if ordem_set(r):
            return FOCO
        return OUTRO if r["Class"] == "Vulcanimicrobiia" else CINZA
    for cor, rot, sel in ((CINZA, "other classes", lambda r: cor_de(r) == CINZA),
                          (OUTRO, "Vulcanimicrobiia", lambda r: cor_de(r) == OUTRO),
                          (FOCO, "Xenobiales", lambda r: cor_de(r) == FOCO)):
        v = [r for r in phy if sel(r)]
        if v:
            a.scatter([math.log10(num(r["Mb"])) for r in v],
                      [num(r["Fraction"]) for r in v],
                      s=14, lw=0, alpha=0.75, color=cor, label=rot, zorder=3)
    xs = [math.log10(num(r["Mb"])) for r in phy]
    ys = [num(r["Fraction"]) for r in phy]
    m, q, r_ = reta(xs, ys)
    xx = [min(xs), max(xs)]
    a.plot(xx, [m * x + q for x in xx], color=INK, lw=1.2, zorder=4)
    a.set_xlabel("genome size (Mb)")
    a.set_ylabel("CDS with a KO assigned")
    a.set_xticks([math.log10(v) for v in (2, 3, 5, 7, 10)])
    a.set_xticklabels(["2", "3", "5", "7", "10"])
    a.margins(0.05)
    a.text(0.97, 0.95, f"slope {m:+.2f} per decade\nr = {r_:+.2f}, n = {len(xs)}",
           transform=a.transAxes, ha="right", va="top", fontsize=8, color=INK)
    h, l = a.get_legend_handles_labels()
    ordem_leg = ["Xenobiales", "Vulcanimicrobiia", "other classes"]
    par = sorted(zip(l, h), key=lambda t: ordem_leg.index(t[0]))
    a.legend([x[1] for x in par], [x[0] for x in par],
             loc="lower left", handletextpad=0.3, borderpad=0.2, markerscale=1.3)
    letra(a, "a)")

    # ---- b) contra fragmentacao ----
    v = [r for r in phy if num(r["Contigs"]) and num(r["Contigs"]) > 0]
    xb = [math.log10(num(r["Contigs"]) / num(r["Mb"])) for r in v]
    yb = [num(r["Fraction"]) for r in v]
    b.scatter(xb, yb, s=14, lw=0, alpha=0.75,
              color=[cor_de(r) for r in v], zorder=3)
    mb_, qb, rb = reta(xb, yb)
    xxb = [min(xb), max(xb)]
    b.plot(xxb, [mb_ * x + qb for x in xxb], color=INK, lw=1.2, ls="--", zorder=4)
    b.set_xlabel("contigs per Mb (log scale)")
    b.set_ylabel("CDS with a KO assigned")
    b.margins(0.05)
    y0, y1 = b.get_ylim()
    b.set_ylim(y0, y1 + 0.22 * (y1 - y0))
    b.text(0.97, 0.99, f"slope {mb_:+.3f}\nr = {rb:+.2f}", transform=b.transAxes,
           ha="right", va="top", fontsize=8, color=INK)
    letra(b, "b)")

    # ---- c) GC3 ----
    gc = [r for r in real if num(r.get("GC contig")) and num(r.get("GC3 anot"))]
    xg = [num(r["GC contig"]) for r in gc]
    for col, cor, rot in (("GC3 anot", INK, "annotated"),
                          ("GC3 hom", FOCO, "dark, with homologue"),
                          ("GC3 sing", OUTRO, "dark, singleton")):
        yy = [num(r.get(col)) for r in gc]
        pares = [(x, y) for x, y in zip(xg, yy) if y is not None]
        c.scatter([p[0] for p in pares], [p[1] for p in pares],
                  s=12, lw=0, alpha=0.8, color=cor, label=rot, zorder=3)
    lim = [min(xg) - 0.03, max(xg) + 0.03]
    c.plot(lim, lim, color=CINZA, lw=0.9, ls=":", zorder=2,
           label="GC3 = contig GC")
    c.set_xlabel("contig GC")
    c.set_ylabel("median GC3")
    c.margins(0.05)
    c.legend(loc="upper left", handletextpad=0.3, borderpad=0.2)
    letra(c, "c)")

    # ---- d) contrastes ----
    if con:
        ctx = [(num(r["dx"]), num(r["dy"])) for r in con if r["group"] == "context"]
        orm = [(num(r["dx"]), num(r["dy"])) for r in con
               if r["group"] in ("order", "deep")]
        dp = [(num(r["dx"]), num(r["dy"])) for r in con if r["group"] == "deep"]
        d.axhline(0, color=CINZA, lw=0.6, zorder=1)
        d.axvline(0, color=CINZA, lw=0.6, zorder=1)
        d.scatter([p[0] for p in ctx], [p[1] for p in ctx], s=13, lw=0,
                  alpha=0.65, color=CINZA, label="context, within phylum", zorder=3)
        d.scatter([p[0] for p in orm], [p[1] for p in orm], s=16, lw=0,
                  alpha=0.85, color=FOCO, label="within Xenobiales", zorder=4)
        if ctx:
            sxx = sum(x * x for x, _ in ctx)
            bb = sum(x * y for x, y in ctx) / sxx
            xr = [min(p[0] for p in ctx + orm), max(p[0] for p in ctx + orm)]
            d.plot(xr, [bb * x for x in xr], color=INK, lw=1.2, zorder=5)
            d.text(0.03, 0.97, f"fitted on context only\nslope {bb:+.3f}",
                   transform=d.transAxes, fontsize=8, color=INK, va="top")
        d.set_xlabel("contrast in log10 genome size")
        d.set_ylabel("contrast in annotatable fraction")
        d.margins(0.08)
        d.legend(loc="lower left", handletextpad=0.3, borderpad=0.2)
    letra(d, "d)")

    fig.subplots_adjust(left=0.10, right=0.985, top=0.965, bottom=0.085,
                        wspace=0.30, hspace=0.33)
    fig.savefig(saida)
    plt.close(fig)
    print(f">> escrito {saida}")
    print("---- FIM ----")


if __name__ == "__main__":
    main()
