#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""34_fig5_ripp.py -- Figura 5: os RiPP escalam, o resto do metabolismo nao

Tres paineis:

  a) numero de regioes contra tamanho do genoma, em log-log, RiPP e nao-RiPP
     separados, com as retas ajustadas e os expoentes. E o achado: +2,3 contra
     +0,9, com o ambiente fixo.
  b) razao RiPP/nao-RiPP contra tamanho, em log-log. A inclinacao desta reta
     E a diferenca de expoentes do painel a, e o teste e pareado: cada genoma
     entra uma vez so, de modo que nao cabe a objecao de que as duas retas de
     a) compartilham o mesmo eixo x. E o teste formal do achado.
  c) controle de montagem: tamanho medio de regiao contra numero de contigs.
     A fragmentacao ENCURTA regioes sem multiplica-las, e e por isso que o
     expoente por contagem e o que se reporta. Sem este painel, a primeira
     pergunta de um revisor fica sem resposta.

Entradas:
  antismash_regioes_verificadas.tsv  (do parser; uma linha por regiao)
  tabelas/phylum_phylum.tsv          (para o numero de contigs)

Uso:
    python3 34_fig5_ripp.py <regioes.tsv> <prefixo> [--sizes tabelas/phylum_phylum.tsv]
            [--habitat engineered] [--excluir 37189585.1,50486105.1,964649085.1]
            [--largura 7.2]

--habitat limita o ajuste ao conjunto de mesmo ambiente, que e o que vale;
os demais genomas aparecem em cinza, sem entrar nas retas.

--excluir tira do ajuste genomas que o rotulo de habitat agrupa mas cuja
procedencia e outra. Os tres do padrao sao, pelos metadados de BioSample,
solo enriquecido (Sao Paulo), residuo de bauxita (Brisbane) e um sem
descricao de fonte: nenhum dos tres e efluente. Eles vao para o cinza junto
com os de hospedeiro. Use --excluir none para ajustar nos treze.
"""

import csv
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
from matplotlib.lines import Line2D

LARANJA = "#d1622b"
AZUL = "#3b7dd8"
CINZA = "#9a9a9a"
ACC = re.compile(r"GC[AF]_\d+\.\d+")
NU = re.compile(r"\d{6,}\.\d+")


def nucleo(x):
    m = ACC.search(x or "")
    if m:
        return m.group(0).split("_", 1)[1]
    m = NU.search(x or "")
    return m.group(0) if m else None


def fim(msg=""):
    if msg:
        print(msg)
    print("=== 34_fig5_ripp.py terminou ===")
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


def regressao(xs, ys):
    n = len(xs)
    if n < 4:
        return None
    mx, my = sum(xs) / n, sum(ys) / n
    sxx = sum((v - mx) ** 2 for v in xs)
    if sxx <= 0:
        return None
    b = sum((xs[i] - mx) * (ys[i] - my) for i in range(n)) / sxx
    a = my - b * mx
    res = [ys[i] - (a + b * xs[i]) for i in range(n)]
    sst = sum((v - my) ** 2 for v in ys)
    s2 = sum(r * r for r in res) / (n - 2)
    se = math.sqrt(s2 / sxx) if s2 > 0 else 1e-12
    r2 = 1 - sum(r * r for r in res) / sst if sst > 0 else 0.0
    return a, b, se, r2, n


def postos(v):
    o = sorted(range(len(v)), key=lambda i: v[i])
    r = [0.0] * len(v)
    i = 0
    while i < len(v):
        j = i
        while j + 1 < len(v) and v[o[j + 1]] == v[o[i]]:
            j += 1
        for q in range(i, j + 1):
            r[o[q]] = (i + j) / 2.0 + 1.0
        i = j + 1
    return r


def spearman(a, b):
    n = len(a)
    if n < 4:
        return None
    ra, rb = postos(a), postos(b)
    ma, mb = sum(ra) / n, sum(rb) / n
    num_ = sum((ra[i] - ma) * (rb[i] - mb) for i in range(n))
    da = math.sqrt(sum((x - ma) ** 2 for x in ra))
    db = math.sqrt(sum((x - mb) ** 2 for x in rb))
    return num_ / (da * db) if da and db else None


def _betacf(a, b, x):
    """Fracao continua de Lentz para a beta incompleta (Numerical Recipes)."""
    MAXIT, EPS, FPMIN = 300, 3e-16, 1e-300
    qab, qap, qam = a + b, a + 1.0, a - 1.0
    c = 1.0
    d = 1.0 - qab * x / qap
    if abs(d) < FPMIN:
        d = FPMIN
    d = 1.0 / d
    h = d
    for m in range(1, MAXIT + 1):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        c = 1.0 + aa / c
        if abs(d) < FPMIN:
            d = FPMIN
        if abs(c) < FPMIN:
            c = FPMIN
        d = 1.0 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        c = 1.0 + aa / c
        if abs(d) < FPMIN:
            d = FPMIN
        if abs(c) < FPMIN:
            c = FPMIN
        d = 1.0 / d
        de = d * c
        h *= de
        if abs(de - 1.0) < EPS:
            break
    return h


def betai(a, b, x):
    """Beta incompleta regularizada I_x(a, b)."""
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    lb = (math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b)
          + a * math.log(x) + b * math.log1p(-x))
    bt = math.exp(lb)
    if x < (a + 1.0) / (a + b + 2.0):
        return bt * _betacf(a, b, x) / a
    return 1.0 - bt * _betacf(b, a, 1.0 - x) / b


def p_bilateral(t, df):
    """p bilateral de uma estatistica t com df graus de liberdade."""
    if df <= 0:
        return float("nan")
    return betai(df / 2.0, 0.5, float(df) / (df + t * t))


def fmt_p(p):
    """p em forma legivel: sem zero a esquerda redundante, sem notacao crua."""
    if p != p:
        return "n.d."
    if p < 0.001:
        return "< 0.001"
    return "%.3f" % p


def norm_acc(a):
    """Compara acessos ignorando o zero a esquerda, que algumas tabelas perdem."""
    return (a or "").strip().lstrip("0")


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

    TAB = os.path.expanduser(opt("--sizes", "tabelas/phylum_phylum.tsv"))
    HAB = opt("--habitat", "engineered")
    EXC = opt("--excluir", "37189585.1,50486105.1,964649085.1")
    EXCL = set() if EXC.strip().lower() in ("none", "nenhum", "") else {
        norm_acc(v) for v in EXC.split(",") if v.strip()}
    LARG = float(opt("--largura", "7.2"))
    args = [a for a in argv if not a.startswith("--")]
    if len(args) < 2:
        sys.exit(__doc__)
    reg_tsv, prefixo = args[:2]

    R = le(reg_tsv)
    if R is None:
        fim("!! nao achei %s" % reg_tsv)

    G = defaultdict(lambda: {"tot": 0, "ripp": 0, "bp": 0, "mb": None,
                             "hab": "", "ct": None})
    for L in R:
        a = nucleo(campo(L, "Accession"))
        if not a:
            continue
        g = G[a]
        g["tot"] += 1
        if campo(L, "RiPP").lower().startswith("y"):
            g["ripp"] += 1
        c = num(campo(L, "Length (bp)"))
        if c:
            g["bp"] += c
        g["mb"] = g["mb"] or num(campo(L, "Genome size (Mb)"))
        g["hab"] = g["hab"] or campo(L, "Habitat")
        g["ct"] = g.get("ct") or num(campo(L, "Contigs"))
    G = {a: v for a, v in G.items() if v["mb"]}
    if len(G) < 6:
        fim("!! so %d genomas em %s" % (len(G), reg_tsv))

    # o arquivo de regioes ja pode trazer os contigs; a tabela e so o recurso
    ct = {a: v["ct"] for a, v in G.items() if v.get("ct")}
    T = le(TAB) if len(ct) < len(G) else None
    if T:
        for L in T:
            k = nucleo(campo(L, "Accession"))
            c = num(campo(L, "Contigs"))
            if k and c:
                ct[k] = c
    print(">> %d genomas, %d regioes; %d com numero de contigs"
          % (len(G), sum(v["tot"] for v in G.values()),
             sum(1 for a in G if a in ct)))

    alvo = [a for a in G if G[a]["hab"] == HAB] if HAB else list(G)
    outros = [a for a in G if a not in alvo]
    if EXCL:
        fora = [a for a in alvo if norm_acc(a) in EXCL]
        if fora:
            alvo = [a for a in alvo if norm_acc(a) not in EXCL]
            outros = outros + fora
            print("   %d fora do ajuste por procedencia: %s"
                  % (len(fora), ", ".join(sorted(fora))))
        nao_vistos = EXCL - {norm_acc(a) for a in G}
        if nao_vistos:
            print("   aviso: --excluir cita %s, que nao esta na tabela"
                  % ", ".join(sorted(nao_vistos)))
    if len(alvo) < 5:
        print("   aviso: so %d genomas com habitat '%s'; ajustando em todos"
              % (len(alvo), HAB))
        alvo, outros = list(G), []
    print("   ajuste em %d genomas de habitat '%s'; %d em cinza"
          % (len(alvo), HAB, len(outros)))

    def ajusta(accs, chave):
        pts = [(math.log10(G[a]["mb"]), math.log10(chave(G[a])))
               for a in accs if chave(G[a]) > 0]
        if len(pts) < 4:
            return None
        return regressao([p[0] for p in pts], [p[1] for p in pts])

    f_ripp = ajusta(alvo, lambda g: g["ripp"])
    f_outro = ajusta(alvo, lambda g: g["tot"] - g["ripp"])
    if not f_ripp or not f_outro:
        fim("!! nao consegui ajustar as duas classes")
    print("   RiPP      expoente %+.2f (EP %.2f, r2 %.2f, n=%d)"
          % (f_ripp[1], f_ripp[2], f_ripp[3], f_ripp[4]))
    print("   nao-RiPP  expoente %+.2f (EP %.2f, r2 %.2f, n=%d)"
          % (f_outro[1], f_outro[2], f_outro[3], f_outro[4]))
    # Teste pareado: a inclinacao de log(RiPP/nao-RiPP) contra log(Mb) E a
    # diferenca dos dois expoentes acima, com um ponto por genoma. O Spearman
    # da fracao testa a mesma coisa com menos poder, por isso saiu do painel.
    par = [a for a in alvo
           if G[a]["ripp"] > 0 and (G[a]["tot"] - G[a]["ripp"]) > 0]
    f_raz = regressao(
        [math.log10(G[a]["mb"]) for a in par],
        [math.log10(G[a]["ripp"] / float(G[a]["tot"] - G[a]["ripp"]))
         for a in par]) if len(par) >= 4 else None
    if f_raz:
        t_raz = f_raz[1] / f_raz[2]
        p_raz = p_bilateral(t_raz, f_raz[4] - 2)
        print("   razao RiPP/nao-RiPP: delta = %+.2f (EP %.2f, t = %+.2f, "
              "p = %.4f, r2 %.2f, n=%d)"
              % (f_raz[1], f_raz[2], t_raz, p_raz, f_raz[3], f_raz[4]))
        print("   (confere com %+.2f dos expoentes separados)"
              % (f_ripp[1] - f_outro[1]))
    else:
        p_raz = float("nan")
        print("   razao RiPP/nao-RiPP: poucos genomas com as duas classes")
    fr = [100.0 * G[a]["ripp"] / G[a]["tot"] for a in alvo if G[a]["tot"]]
    mbs = [G[a]["mb"] for a in alvo if G[a]["tot"]]
    rho = spearman(fr, mbs)
    print("   (fracao de RiPP contra Mb, so para registro: rho = %+.3f)"
          % (rho if rho else float("nan")))
    # o controle vai no mesmo conjunto do ajuste: misturar habitats confunde
    # tamanho com numero de contigs e muda o valor reportado no texto
    comct = [a for a in alvo if a in ct and G[a]["tot"]]
    comct_fora = [a for a in outros if a in ct and G[a]["tot"]]
    rho2 = spearman([G[a]["bp"] / G[a]["tot"] for a in comct],
                    [ct[a] for a in comct]) if len(comct) >= 4 else None
    rho3 = spearman([float(G[a]["tot"]) for a in comct],
                    [ct[a] for a in comct]) if len(comct) >= 4 else None
    def p_spearman(r, n):
        if r is None or n < 4 or abs(r) >= 1:
            return float("nan")
        return p_bilateral(r * math.sqrt((n - 2) / (1.0 - r * r)), n - 2)
    print("   (controle calculado nos %d do ajuste, nao em todos)" % len(comct))
    print("   tamanho medio de regiao contra contigs: rho = %+.3f  p = %.4f"
          % (rho2 if rho2 else float("nan"), p_spearman(rho2, len(comct))))
    print("   numero de regioes contra contigs:       rho = %+.3f  p = %.4f"
          % (rho3 if rho3 else float("nan"), p_spearman(rho3, len(comct))))

    plt.rcParams.update({
        "font.size": 8, "axes.labelsize": 8, "xtick.labelsize": 7,
        "ytick.labelsize": 7, "legend.fontsize": 7,
        "axes.spines.top": False, "axes.spines.right": False,
        "xtick.direction": "out", "ytick.direction": "out",
        "legend.frameon": False, "pdf.fonttype": 42, "ps.fonttype": 42,
        "savefig.bbox": "tight", "figure.dpi": 400})

    fig, (ax_a, ax_b, ax_c) = plt.subplots(1, 3, figsize=(LARG, 2.75))
    fig.subplots_adjust(wspace=0.42, bottom=0.33, top=0.90)

    def letra(ax, t):
        ax.text(-0.26, 1.04, t, transform=ax.transAxes, fontsize=9,
                fontweight="bold", va="bottom", ha="left")

    def log_x(ax):
        ax.set_xscale("log")
        ax.set_xticks([2, 3, 5, 7, 10])
        ax.set_xticklabels(["2", "3", "5", "7", "10"])
        ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
        ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
        ax.set_xlabel("genome size (Mb)")

    # ---- a) as duas classes
    for accs, alfa, borda in ((outros, 0.45, True), (alvo, 0.9, False)):
        for chave, cor in ((lambda g: g["ripp"], LARANJA),
                           (lambda g: g["tot"] - g["ripp"], AZUL)):
            xs = [G[a]["mb"] for a in accs if chave(G[a]) > 0]
            ys = [chave(G[a]) for a in accs if chave(G[a]) > 0]
            if xs:
                ax_a.scatter(xs, ys, s=17, alpha=alfa, linewidths=0.6,
                             facecolors="none" if borda else cor,
                             edgecolors=cor if borda else "none", zorder=3)
    xx = [min(G[a]["mb"] for a in alvo), max(G[a]["mb"] for a in alvo)]
    for f, cor, rot in ((f_ripp, LARANJA, "RiPP"), (f_outro, AZUL, "other BGC")):
        ax_a.plot(xx, [10 ** (f[0] + f[1] * math.log10(v)) for v in xx],
                  color=cor, lw=1.3, zorder=2,
                  label="%s, exponent %+.2f" % (rot, f[1]))
    ax_a.set_yscale("log")
    ax_a.set_yticks([1, 2, 5, 10, 20])
    ax_a.set_yticklabels(["1", "2", "5", "10", "20"])
    ax_a.yaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    ax_a.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    log_x(ax_a)
    ax_a.set_ylabel("biosynthetic regions")
    letra(ax_a, "a)")

    # ---- b) razao entre as duas classes: o teste pareado
    def razao(a):
        d = G[a]["tot"] - G[a]["ripp"]
        return G[a]["ripp"] / float(d) if (d > 0 and G[a]["ripp"] > 0) else None
    for accs, alfa, borda in ((outros, 0.45, True), (alvo, 0.9, False)):
        pares = [(G[a]["mb"], razao(a)) for a in accs if razao(a)]
        if pares:
            ax_b.scatter([v[0] for v in pares], [v[1] for v in pares],
                         s=17, alpha=alfa, linewidths=0.6,
                         facecolors="none" if borda else "#6b4a8a",
                         edgecolors="#6b4a8a" if borda else "none", zorder=3)
    if f_raz:
        ax_b.plot(xx, [10 ** (f_raz[0] + f_raz[1] * math.log10(v)) for v in xx],
                  color="#6b4a8a", lw=1.3, zorder=2)
        # a reta sobe, entao o canto superior esquerdo esta vazio: o texto nao
        # cai sobre dado nenhum
        ax_b.text(0.04, 0.96,
                  "slope %+.2f\n$P$ = %s" % (f_raz[1], fmt_p(p_raz)),
                  transform=ax_b.transAxes, fontsize=7, va="top", ha="left",
                  color="#6b4a8a")
    ax_b.axhline(1.0, color="0.75", lw=0.7, ls=(0, (4, 2)), zorder=1)
    ax_b.set_yscale("log")
    ax_b.set_yticks([0.1, 0.2, 0.5, 1, 2])
    ax_b.set_yticklabels(["0.1", "0.2", "0.5", "1", "2"])
    ax_b.yaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    ax_b.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    log_x(ax_b)
    ax_b.set_ylabel("RiPP : other BGC")
    letra(ax_b, "b)")

    # ---- c) controle de montagem
    if comct:
        if comct_fora:
            ax_c.scatter([ct[a] for a in comct_fora],
                         [G[a]["bp"] / G[a]["tot"] / 1000.0 for a in comct_fora],
                         s=17, facecolors="none", edgecolors=CINZA,
                         alpha=0.6, linewidths=0.6, zorder=3)
        ax_c.scatter([ct[a] for a in comct],
                     [G[a]["bp"] / G[a]["tot"] / 1000.0 for a in comct],
                     s=17, color=CINZA, alpha=0.9, linewidths=0, zorder=3)
        ax_c.set_xscale("log")
        ax_c.set_xticks([20, 50, 100, 300, 800])
        ax_c.set_xticklabels(["20", "50", "100", "300", "800"])
        ax_c.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
        ax_c.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
        ax_c.set_xlabel("contigs")
        ax_c.set_ylabel("mean region size (kb)")
        ax_c.set_ylim(0, None)
    letra(ax_c, "c)")

    # Uma legenda so, fora dos eixos, para os tres paineis. Dentro ela cobria
    # os dados do painel a, e as marcas cheia e aberta de b e c ficavam sem
    # explicacao nenhuma.
    marcas = [
        Line2D([], [], color=LARANJA, marker="o", ms=4.5, lw=1.3,
               label="RiPP, exponent %+.2f" % f_ripp[1]),
        Line2D([], [], color=AZUL, marker="o", ms=4.5, lw=1.3,
               label="other BGC, exponent %+.2f" % f_outro[1]),
        Line2D([], [], color="#6b4a8a", marker="o", ms=4.5, lw=1.3,
               label="RiPP : other BGC (b)"),
        Line2D([], [], color="0.35", marker="o", ms=4.5, lw=0,
               label="used in the fit (n = %d)" % len(alvo)),
    ]
    if outros:
        marcas.append(Line2D([], [], marker="o", ms=4.5, lw=0,
                             markerfacecolor="none", markeredgecolor="0.35",
                             label="not fitted (n = %d)" % len(outros)))
    fig.legend(handles=marcas, loc="lower center", ncol=3,
               bbox_to_anchor=(0.5, 0.005), frameon=False,
               handletextpad=0.5, columnspacing=1.6)

    arq = "%s_fig5_ripp.pdf" % prefixo
    fig.savefig(arq)
    plt.close(fig)
    print("\n>> escrito %s" % arq)
    print("   aberto = fora do ajuste (habitat ou procedencia); cheio = dentro")
    print("   painel b: a inclinacao e a diferenca de expoentes do painel a")
    fim()


if __name__ == "__main__":
    main()
