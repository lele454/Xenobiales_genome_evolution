#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""33_fig5_escuros.py -- Figura 5: arquitetura dos genes sem anotacao

Tres paineis, substituindo os cinco de resultado nulo da figura antiga:

  a) corridas observadas contra esperadas por permutacao, uma por genoma, com
     a linha de identidade. O deficit e o achado: os genes escuros agrupam-se
     MENOS que o acaso, nao mais.
  b) razao observado sobre esperado contra tamanho do genoma. A mediana e a
     magnitude do deficit; a inclinacao diz se ele depende do tamanho.
  c) enriquecimento de flanco de ilha: os KOs com maior z contra o nulo de
     permutacao, com o limiar de Bonferroni calculado do numero de KOs
     testados. Este e o achado positivo da secao 8.

Entradas: as saidas do 18_vizinhanca.py.
  <prefixo>_vizinhanca.tsv  e  <prefixo>_flancos.tsv

Uso:
    python3 33_fig5_escuros.py <prefixo das tabelas> <prefixo da figura>
            [--topo 18] [--largura 7.2]
"""

import csv
import io
import math
import os
import sys

import matplotlib
import matplotlib.ticker
matplotlib.use("Agg")
import matplotlib.pyplot as plt

LARANJA = "#d1622b"
AZUL = "#3b7dd8"
CINZA = "#9a9a9a"


def fim(msg=""):
    if msg:
        print(msg)
    print("=== 33_fig5_escuros.py terminou ===")
    sys.exit(0)


def num(s):
    try:
        return float(str(s).replace("+", ""))
    except (TypeError, ValueError):
        return None


def le(cam):
    if not os.path.exists(cam):
        return None
    b = open(cam, encoding="utf-8", errors="replace").read()
    if not b.strip():
        return None
    sep = "\t" if "\t" in b.splitlines()[0] else ","
    return list(csv.DictReader(io.StringIO(b), delimiter=sep))


def campo(L, alvo):
    for k, v in L.items():
        if k and k.strip().lower() == alvo.strip().lower():
            return (v or "").strip()
    return ""


def simbolo(nome, ko):
    """'pncC; nicotinamide-nucleotide amidase' -> 'pncC'.

    Sem ponto e virgula o KEGG nao deu simbolo: usa-se o proprio KO, que e
    inequivoco, em vez de um pedaco truncado da descricao, que pode repetir.
    """
    if ";" in (nome or ""):
        n = nome.split(";")[0].strip()
        if n and len(n) <= 22:
            return n
    return ko or (nome or "?")[:22]


def main():
    argv = sys.argv[1:]

    def opt(n, p):
        if n in argv:
            i = argv.index(n)
            if len(argv) > i + 1:
                v = argv[i + 1]
                del argv[i:i + 2]
                return v
        return p

    TOPO = int(opt("--topo", "18"))
    LARG = float(opt("--largura", "7.2"))
    args = [a for a in argv if not a.startswith("--")]
    if len(args) < 2:
        sys.exit(__doc__)
    pin, pout = args[0], args[1]

    viz = le(pin + "_vizinhanca.tsv")
    fla = le(pin + "_flancos.tsv")
    if viz is None:
        fim("!! nao achei %s_vizinhanca.tsv" % pin)
    if fla is None:
        fim("!! nao achei %s_flancos.tsv" % pin)

    G = []
    for L in viz:
        o, e = num(campo(L, "Observed runs")), num(campo(L, "Expected runs"))
        mb, z = num(campo(L, "Size Mb")), num(campo(L, "z"))
        if o is None or e is None or not e:
            continue
        G.append({"o": o, "e": e, "mb": mb, "z": z, "r": o / e})
    if len(G) < 10:
        fim("!! so %d genomas em %s_vizinhanca.tsv" % (len(G), pin))
    rs = sorted(g["r"] for g in G)
    med = rs[len(rs) // 2]
    nz = sum(1 for g in G if g["z"] is not None and g["z"] < -2)
    print(">> %d genomas; razao mediana %.3f (de %.3f a %.3f); %d com z < -2"
          % (len(G), med, rs[0], rs[-1], nz))

    K = []
    for L in fla:
        z = num(campo(L, "z (permutation)"))
        if z is None:
            continue
        K.append({"ko": campo(L, "KO"), "nome": campo(L, "Name"), "z": z,
                  "n": num(campo(L, "Genomes")) or 0})
    if len(K) < 20:
        fim("!! so %d KOs em %s_flancos.tsv" % (len(K), pin))
    # limiar de Bonferroni a partir do numero de KOs efetivamente testados
    alvo = 0.05 / len(K)
    lo, hi = 0.0, 12.0
    for _ in range(200):
        mid = (lo + hi) / 2.0
        if math.erfc(mid / math.sqrt(2.0)) > alvo:
            lo = mid
        else:
            hi = mid
    ZB = (lo + hi) / 2.0
    K.sort(key=lambda d: -d["z"])
    sob = sum(1 for d in K if d["z"] > ZB)
    print("   %d KOs testados; limiar de Bonferroni |z| > %.2f; %d acima"
          % (len(K), ZB, sob))

    plt.rcParams.update({
        "font.size": 8, "axes.labelsize": 8, "xtick.labelsize": 7,
        "ytick.labelsize": 7, "legend.fontsize": 7,
        "axes.spines.top": False, "axes.spines.right": False,
        "xtick.direction": "out", "ytick.direction": "out",
        "legend.frameon": False, "pdf.fonttype": 42, "ps.fonttype": 42,
        "savefig.bbox": "tight", "figure.dpi": 400})

    nk = min(TOPO, len(K))
    h_cima, h_baixo = 2.3, max(1.8, 0.19 * nk)
    alt = h_cima + h_baixo + 0.9
    fig = plt.figure(figsize=(LARG, alt))
    gs = fig.add_gridspec(2, 2, height_ratios=[h_cima, h_baixo],
                          hspace=0.55, wspace=0.30)
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, :])

    def letra(ax, t, dx=-0.15, dy=1.03):
        ax.text(dx, dy, t, transform=ax.transAxes, fontsize=9,
                fontweight="bold", va="bottom", ha="left")

    # ---- a) observado contra esperado
    lim = max(max(g["o"] for g in G), max(g["e"] for g in G)) * 1.06
    ax_a.plot([0, lim], [0, lim], color="0.6", ls="--", lw=0.9, zorder=1)
    ax_a.scatter([g["e"] for g in G], [g["o"] for g in G], s=12,
                 color=LARANJA, alpha=0.65, linewidths=0, zorder=2)
    ax_a.set_xlim(0, lim)
    ax_a.set_ylim(0, lim)
    ax_a.set_xlabel("expected runs (permutation)")
    ax_a.set_ylabel("observed runs")
    ax_a.set_aspect("equal", adjustable="box")
    letra(ax_a, "a)", dx=-0.22)

    # ---- b) razao contra tamanho
    comMb = [g for g in G if g["mb"]]
    if comMb:
        ax_b.axhline(1.0, color="0.6", ls="--", lw=0.9, zorder=1)
        ax_b.axhline(med, color=LARANJA, lw=1.1, zorder=2)
        ax_b.scatter([g["mb"] for g in comMb], [g["r"] for g in comMb], s=12,
                     color=LARANJA, alpha=0.65, linewidths=0, zorder=3)
        ax_b.set_xscale("log")
        ax_b.set_xticks([2, 3, 5, 7, 10])
        ax_b.set_xticklabels(["2", "3", "5", "7", "10"])
        ax_b.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
        ax_b.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
        ax_b.set_xlabel("genome size (Mb)")
    ax_b.set_ylabel("observed / expected runs")
    ax_b.margins(y=0.10)
    letra(ax_b, "b)", dx=-0.22)

    # ---- c) enriquecimento de flanco
    top = K[:TOPO][::-1]
    ys = list(range(len(top)))
    ax_c.barh(ys, [d["z"] for d in top], height=0.62, color=AZUL,
              alpha=0.85, linewidth=0, zorder=2)
    ax_c.axvline(ZB, color="0.35", ls="--", lw=0.9, zorder=3)
    ax_c.set_yticks(ys)
    ax_c.set_yticklabels([simbolo(d["nome"], d["ko"]) for d in top])
    ax_c.set_ylim(-0.8, len(top) - 0.2)
    ax_c.set_xlabel("z against the permutation null, flanking a dark island")
    ax_c.set_xlim(0, max(d["z"] for d in top) * 1.10)
    letra(ax_c, "c)", dx=-0.15, dy=1.01)

    arq = "%s_fig5_escuros.pdf" % pout
    fig.savefig(arq)
    plt.close(fig)
    print("\n>> escrito %s" % arq)
    print("   a) %d genomas; b) mediana %.3f marcada em laranja" % (len(G), med))
    print("   c) %d KOs no topo; tracejada no limiar de Bonferroni %.2f"
          % (len(top), ZB))
    print("   figura de %.1f x %.1f pol; confira no tamanho final" % (LARG, alt))
    fim()


if __name__ == "__main__":
    main()
