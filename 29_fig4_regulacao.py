#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""29_fig4_regulacao.py -- Figura 4: a regulacao acompanha o genoma

Quatro paineis, na ordem em que o argumento se constroi:

  a) expoente por classe funcional Pfam, contra o fundo de 717 familias.
     E o teste independente das familias de descoberta: elas estao excluidas.
  b) Response_reg por mil proteinas contra tamanho, nos 30 genomas. Mostra
     ao mesmo tempo o degrau entre linhagens e o gradiente dentro da expandida.
  c) correlacao de postos dentro do grupo expandido, para as 14 familias.
     14 de 14 positivas: a evidencia que nao foi criterio de selecao.
  d) fracao da mudanca que cai no ramo-tronco. As 14 ficam na faixa do fundo:
     nao houve evento unico na origem da linhagem.

Entradas, todas ja existentes:
  tabelas/classe_reg_classe_familias.tsv   (do 26)
  tabelas/clado_clado_sinalizacao.tsv      (do 25)
  tabelas/ganho_ganho_perda.tsv            (do 27)
  pfam_out/*.domtbl + os .faa + phylum_phylum.tsv  (para o painel b)

Saida: PDF.

Uso:
    python3 29_fig4_regulacao.py <prefixo> [--classes DIR/arq] [--clado arq]
            [--ganho arq] [--pfam DIR] [--faa DIR] [--sizes arq]
            [--familia Response_reg] [--fundo-mediana 0.552]
            [--excluir FAM,FAM,...]
            [--tronco-fundo 0.011,0.006,0.018] [--tronco-bm 0.007] [--ramos 48]
"""

import csv
import glob
import io
import math
import os
import re
import sys
from collections import defaultdict

import matplotlib
import matplotlib.ticker
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# Pastas de dados, configuraveis por variavel de ambiente (ver README).
# Os padroes supoem execucao a partir da raiz do projeto.
CASA = os.path.expanduser("~")
BRU = os.environ.get("BRUTICOLA_DIR", "Bruticola")
ACC = re.compile(r"GC[AF]_\d+\.\d+")
NU = re.compile(r"\d{6,}\.\d+")

LARANJA = "#d1622b"
AZUL = "#3b7dd8"
CINZA = "#9a9a9a"
CINZA_CLARO = "#d9d9d9"

RAMO = {"CAYRFU01": "expanding", "JADMJV01": "expanding",
        "QWHO01": "expanding", "JAEXNA01": "expanding",
        "Xenobium": "contracting", "CAZQPM01": "contracting",
        "JAFSXO01": "contracting", "RGIG3641": "contracting",
        "Bruticola": "contracting"}


def nucleo(x):
    m = ACC.search(x or "")
    if m:
        return m.group(0).split("_", 1)[1]
    m = NU.search(x or "")
    return m.group(0) if m else None


def fim(msg=""):
    if msg:
        print(msg)
    print("=== 29_fig4_regulacao.py terminou ===")
    sys.exit(0)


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


def num(s):
    try:
        return float(s)
    except (TypeError, ValueError):
        return None


def postos(v):
    o = sorted(range(len(v)), key=lambda i: v[i])
    r = [0.0] * len(v)
    i = 0
    while i < len(v):
        j = i
        while j + 1 < len(v) and v[o[j + 1]] == v[o[i]]:
            j += 1
        for k in range(i, j + 1):
            r[o[k]] = (i + j) / 2.0 + 1.0
        i = j + 1
    return r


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

    CLASSES = os.path.expanduser(opt("--classes", "tabelas/classe_reg_classe_familias.tsv"))
    CLADO = os.path.expanduser(opt("--clado", "tabelas/clado_clado_sinalizacao.tsv"))
    GANHO = os.path.expanduser(opt("--ganho", "tabelas/ganho_ganho_perda.tsv"))
    PFAM = os.path.expanduser(opt("--pfam", "pfam_out"))
    FAA = os.path.expanduser(opt("--faa", os.path.join(BRU, "anotacao", "faa")))
    TAB = os.path.expanduser(opt("--sizes", "tabelas/phylum_phylum.tsv"))
    FAM_B = opt("--familia", "Response_reg")
    MED_FUNDO = float(opt("--fundo-mediana", "0.552"))
    # O 26 grava TODAS as familias no TSV por familia, inclusive as que o
    # --excluir tirou da estatistica. Sem remove-las aqui, o painel a mostra
    # a mediana inflada pelas proprias familias de descoberta -- a
    # circularidade de volta, agora em forma de figura.
    EXCL = set(x.strip() for x in opt("--excluir",
        "Response_reg,HisKA,HATPase_c,Hpt,PAS,PAS_3,PAS_4,PAS_8,PAS_9,"
        "GAF,GAF_2,GGDEF,cNMP_binding,BTAD").split(",") if x.strip())
    TF = [float(x) for x in opt("--tronco-fundo", "0.011,0.006,0.018").split(",")]
    TBM = float(opt("--tronco-bm", "0.007"))
    RAMOS = int(opt("--ramos", "48"))
    argv = [a for a in argv if not a.startswith("--")]
    if not argv:
        sys.exit(__doc__)
    prefixo = argv[0]

    # ------------------------------------------------- a) classes
    lc = le(CLASSES)
    if lc is None:
        fim("!! nao achei %s" % CLASSES)
    por_classe = defaultdict(list)
    tirou = []
    for L in lc:
        cl = campo(L, "Class")
        f = campo(L, "Pfam family")
        e = num(campo(L, "Exponent (all genomes)"))
        if f in EXCL:
            tirou.append(f)
            continue
        if cl and cl != "unclassified" and e is not None:
            por_classe[cl].append(e)
    print(">> painel a: %d familias de descoberta excluidas (%s)"
          % (len(tirou), ", ".join(sorted(tirou)) if tirou else "nenhuma"))
    faltou = sorted(EXCL - set(tirou))
    if faltou:
        print("   nao estavam no arquivo: %s" % ", ".join(faltou))
    por_classe = {k: v for k, v in por_classe.items() if len(v) >= 5}
    if not por_classe:
        fim("!! nenhuma classe com 5 ou mais familias em %s" % CLASSES)
    ordem = sorted(por_classe, key=lambda k: sorted(por_classe[k])[len(por_classe[k]) // 2])
    print(">> painel a: %d classes, %d familias"
          % (len(ordem), sum(len(v) for v in por_classe.values())))

    # ------------------------------------------------- c) e d) as 14
    lcl = le(CLADO)
    if lcl is None:
        fim("!! nao achei %s" % CLADO)
    rho = {}
    for L in lcl:
        f = campo(L, "Pfam family")
        r = num(campo(L, "Spearman within expanding"))
        if f and r is not None:
            rho[f] = r
    lg = le(GANHO)
    tronco = {}
    if lg:
        for L in lg:
            f = campo(L, "Pfam family")
            t = num(campo(L, "Trunk share of change (absolute)"))
            if f and t is not None:
                tronco[f] = t
    print(">> painel c: %d familias com rho; painel d: %d com fracao de tronco"
          % (len(rho), len(tronco)))

    # ------------------------------------------------- b) do domtbl
    dados = {}
    lt = le(TAB)
    if lt:
        for L in lt:
            k = nucleo(campo(L, "Accession"))
            if not k:
                continue
            if campo(L, "Order") and "Xenobiales" not in campo(L, "Order"):
                continue
            mb, cp = num(campo(L, "Mb")), num(campo(L, "Completeness"))
            if mb and cp and mb > 0 and cp > 0:
                dados[k] = {"mb": mb * 100 / cp, "gen": campo(L, "Genus")}
    pts = []
    for c in sorted(glob.glob(os.path.join(PFAM, "*.domtbl"))):
        acc = os.path.basename(c)[:-7]
        k = nucleo(acc)
        if k not in dados:
            continue
        prot = set()
        for ln in open(c, encoding="utf-8", errors="replace"):
            if ln.startswith("#"):
                continue
            p = ln.split()
            if len(p) > 4 and p[3] == FAM_B:
                prot.add(p[0])
        cam = os.path.join(FAA, acc + ".faa")
        n = 0
        if os.path.exists(cam):
            for ln in open(cam, encoding="utf-8", errors="replace"):
                if ln.startswith(">"):
                    n += 1
        if n:
            pts.append({"mb": dados[k]["mb"], "y": 1000.0 * len(prot) / n,
                        "g": RAMO.get(dados[k]["gen"], "outro")})
    print(">> painel b: %d genomas com %s" % (len(pts), FAM_B))
    if len(pts) < 8:
        fim("!! poucos genomas para o painel b")

    # =================================================== desenho
    plt.rcParams.update({
        "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8,
        "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7,
        "axes.spines.top": False, "axes.spines.right": False,
        "xtick.direction": "out", "ytick.direction": "out",
        "legend.frameon": False, "pdf.fonttype": 42, "ps.fonttype": 42,
        "savefig.bbox": "tight", "figure.dpi": 400})

    # Tres colunas iguais embaixo, em vez de b ocupando metade e c e d um
    # quarto cada: assim c cabe com os nomes das familias no eixo y, que e o
    # que da sentido ao eixo. c e d usam a MESMA ordem de familias, entao os
    # rotulos sao escritos uma vez so e as linhas correspondem entre os dois.
    fig = plt.figure(figsize=(7.2, 6.2))
    gs = fig.add_gridspec(2, 3, height_ratios=[1.2, 1.0],
                          width_ratios=[0.98, 1.0, 0.86],
                          hspace=0.48, wspace=0.62)
    ax_a = fig.add_subplot(gs[0, :])
    ax_b = fig.add_subplot(gs[1, 0])
    ax_c = fig.add_subplot(gs[1, 1])
    ax_d = fig.add_subplot(gs[1, 2])

    def letra(ax, t, dx=-0.16, dy=1.03):
        ax.text(dx, dy, t, transform=ax.transAxes, fontsize=9,
                fontweight="bold", va="bottom", ha="left")

    # ---- a) classes
    rng = __import__("random").Random(11)
    for i, cl in enumerate(ordem):
        v = sorted(por_classe[cl])
        med = v[len(v) // 2]
        dest = cl.lower().startswith("regulation")
        cor = LARANJA if dest else (AZUL if med < MED_FUNDO * 0.6 else CINZA)
        ax_a.scatter([x for x in v],
                     [i + rng.uniform(-0.17, 0.17) for _ in v],
                     s=7, color=cor, alpha=0.45, linewidths=0, zorder=2)
        ax_a.plot([med, med], [i - 0.33, i + 0.33], color=cor, lw=2.0, zorder=3)
    ax_a.axvline(MED_FUNDO, color="0.35", ls="--", lw=0.9, zorder=1)
    ax_a.set_yticks(range(len(ordem)))
    ax_a.set_yticklabels([c[0].upper() + c[1:] for c in ordem])
    ax_a.set_ylim(-0.7, len(ordem) - 0.3)
    ax_a.set_xlabel("scaling exponent against total protein count")
    ax_a.set_xlim(left=min(-0.6, min(min(v) for v in por_classe.values()) - 0.2))
    letra(ax_a, "a)", dx=-0.30)

    # ---- b) uma familia, todos os genomas
    for g, cor, rot in (("contracting", AZUL, "contracting branch"),
                        ("expanding", LARANJA, "expanding branch")):
        xs = [p["mb"] for p in pts if p["g"] == g]
        ys = [p["y"] for p in pts if p["g"] == g]
        if xs:
            ax_b.scatter(xs, ys, s=16, color=cor, alpha=0.85,
                         linewidths=0, label=rot)
    outros = [p for p in pts if p["g"] == "outro"]
    if outros:
        ax_b.scatter([p["mb"] for p in outros], [p["y"] for p in outros],
                     s=16, color=CINZA, alpha=0.7, linewidths=0, label="other")
    ax_b.set_xscale("log")
    ax_b.set_xticks([2, 3, 5, 7, 10])
    ax_b.set_xticklabels(["2", "3", "5", "7", "10"])
    # sem isto o matplotlib desenha "4 x 10^0" sobre os ticks escolhidos
    ax_b.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    ax_b.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax_b.set_xlabel("genome size (Mb)")
    ax_b.set_ylabel("%s per 1000 proteins" % FAM_B)
    ax_b.margins(y=0.10)
    letra(ax_b, "b)")

    # ---- c) rho dentro do grupo expandido; a ordem vale tambem para d
    fams = sorted(rho, key=lambda f: rho[f])
    ax_c.axvline(0.0, color="0.35", lw=0.9, zorder=1)
    ax_c.scatter([rho[f] for f in fams], range(len(fams)),
                 s=20, color=LARANJA, alpha=0.9, linewidths=0, zorder=3)
    ax_c.set_yticks(range(len(fams)))
    ax_c.set_yticklabels(fams)
    ax_c.tick_params(axis="y", length=0)
    ax_c.set_ylim(-0.8, len(fams) - 0.2)
    ax_c.set_xlim(-0.25, 0.95)
    ax_c.set_xticks([0.0, 0.4, 0.8])
    ax_c.set_xlabel("Spearman within\nthe expanding branch")
    letra(ax_c, "c)", dx=-0.52)

    # ---- d) fracao de tronco
    if tronco:
        # mesma ordem de c: as linhas correspondem e os rotulos ja estao la
        ax_d.axvspan(TF[1], TF[2], color=CINZA_CLARO, zorder=1)
        ax_d.axvline(TF[0], color="0.35", ls="--", lw=0.9, zorder=2)
        ax_d.axvline(1.0 / RAMOS, color="0.35", ls=":", lw=0.9, zorder=2)
        yy = [i for i, f in enumerate(fams) if f in tronco]
        xx = [tronco[f] for f in fams if f in tronco]
        ax_d.scatter(xx, yy, s=20, color=LARANJA, alpha=0.9, linewidths=0,
                     zorder=3)
        # rotulos a direita: sem eles o painel nao diz o que e cada linha, e
        # a esquerda eles colidiriam com o painel c
        ax_d.set_yticks(range(len(fams)))
        ax_d.set_yticklabels(fams)
        ax_d.yaxis.tick_right()
        ax_d.tick_params(axis="y", length=0)
        # a linha do eixo acompanha os rotulos: a esquerda some, a direita
        # aparece, para que as categorias fiquem ao lado do proprio eixo
        ax_d.spines["left"].set_visible(False)
        ax_d.spines["right"].set_visible(True)
        ax_d.set_ylim(-0.8, len(fams) - 0.2)
        ax_d.set_xlim(0, max(0.035, max(tronco.values()) * 1.2))
        ax_d.set_xlabel("share of change\non the trunk branch")
    letra(ax_d, "d)", dx=-0.10)

    # legenda dos ramos no rodape: dentro do painel b ela ocupava metade dele
    from matplotlib.lines import Line2D
    marcas = [Line2D([], [], color=AZUL, marker="o", ms=4.5, lw=0,
                     label="contracting branch"),
              Line2D([], [], color=LARANJA, marker="o", ms=4.5, lw=0,
                     label="expanding branch")]
    if any(p["g"] == "outro" for p in pts):
        marcas.append(Line2D([], [], color=CINZA, marker="o", ms=4.5, lw=0,
                             label="other"))
    fig.legend(handles=marcas, loc="lower center", ncol=len(marcas),
               bbox_to_anchor=(0.5, -0.025), frameon=False,
               handletextpad=0.5, columnspacing=1.8)

    arq = "%s_fig4_regulacao.pdf" % prefixo
    fig.savefig(arq)
    larg = fig.get_size_inches()[0]
    plt.close(fig)
    print("\n>> escrito %s" % arq)
    print("   %d classes em a, %d genomas em b, %d familias em c, %d em d"
          % (len(ordem), len(pts), len(rho), len(tronco)))
    print("   referencias em d: fundo %.3f (faixa %.3f-%.3f), browniano %.3f,"
          % (TF[0], TF[1], TF[2], TBM))
    print("   ramo medio 1/%d = %.3f" % (RAMOS, 1.0 / RAMOS))
    print("   figura de %.1f pol de largura; confira no tamanho final" % larg)
    fim()


if __name__ == "__main__":
    main()
