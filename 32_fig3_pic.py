#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""32_fig3_pic.py -- Figura 3 a partir do PIC, nao do OLS

POR QUE REFAZER. As quatro versoes atuais da Figura 3 mostram expoentes de
minimos quadrados e asteriscos de |z| > 2 calculados sobre eles. O texto da
secao 3, porem, reporta os contrastes independentes, onde transducao de sinal
da z = -0,94 e NAO sobrevive. A figura afirma hoje o que a estatistica retirou:
transducao de sinal aparece com asterisco e expoente de ate 3,5.

Esta versao le a saida do 15_pic_categories.py e usa o expoente PIC por ramo,
o erro-padrao PIC e o z PIC. Figura e texto passam a dizer a mesma coisa.

A LINHA DE PROPORCIONALIDADE. Com o denominador de repertorio anotado
(--x total no 15), proporcionalidade e 1 por construcao. Com o denominador de
Mb, nao e: o proprio total escala a menos de 1, e a referencia tem de ser esse
valor, por ramo. Passe --proporcional 0.54,0.62 nesse caso. O script imprime
qual referencia usou.

Uso:
    python3 32_fig3_pic.py <pic_categories.tsv> <prefixo>
            [--proporcional 1 | --proporcional 0.54,0.62]
            [--z 2.0] [--min-n 6] [--largura 7.2] [--altura 8.0]
            [--fora "categoria,categoria"] [--tudo]

--tudo desliga as exclusoes e desenha todas as linhas do arquivo, para
conferencia.
"""

import csv
import io
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

LARANJA = "#d1622b"
AZUL = "#3b7dd8"

# Linhas da saida do 15 que nao sao categorias funcionais bacterianas. Varias
# vem com expoente exatamente zero e sem barra de erro, porque quase nenhum KO
# da ordem cai nelas. "KOs total" e a linha de CONTROLE da corrida, nao uma
# categoria: fica de fora da figura e e impressa a parte.
FORA = ("information processing in viruses", "viral protein families",
        "cellular community - eukaryotes", "chromosome", "rna family",
        "not included in regular maps", "unclassified", "enzyme families",
        "brite hierarchies", "others")
CONTROLE = ("kos total", "total kos", "all kos", "total")


def fim(msg=""):
    if msg:
        print(msg)
    print("=== 32_fig3_pic.py terminou ===")
    sys.exit(0)


def num(s):
    try:
        return float(str(s).replace("+", ""))
    except (TypeError, ValueError):
        return None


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

    PROP = opt("--proporcional", "")
    ZLIM = float(opt("--z", "2.0"))
    MIN_N = int(opt("--min-n", "6"))
    EXTRA = [x.strip().lower() for x in opt("--fora", "").split(",") if x.strip()]
    TUDO = "--tudo" in argv
    if TUDO:
        argv.remove("--tudo")
    LARG = float(opt("--largura", "7.2"))
    ALT = float(opt("--altura", "8.0"))
    args = [a for a in argv if not a.startswith("--")]
    if len(args) < 2:
        sys.exit(__doc__)
    entrada, prefixo = args[:2]

    if not os.path.exists(entrada):
        fim("!! nao achei %s" % entrada)
    b = open(entrada, encoding="utf-8", errors="replace").read()
    if not b.strip():
        fim("!! %s esta vazio" % entrada)
    sep = "\t" if "\t" in b.splitlines()[0] else ","
    linhas = list(csv.DictReader(io.StringIO(b), delimiter=sep))
    cols = list(linhas[0]) if linhas else []
    print(">> %d linhas, colunas: %s" % (len(linhas), ", ".join(cols[:6]) + " ..."))
    precisa = ["Category", "PIC exp exponent", "PIC con exponent",
               "PIC exp se", "PIC con se", "PIC z"]
    falta = [c for c in precisa if c not in cols]
    if falta:
        fim("!! faltam colunas no arquivo: %s\n   este script le a saida do "
            "15_pic_categories.py" % ", ".join(falta))

    if not PROP:
        auto = "1" if "total" in os.path.basename(entrada).lower() else ""
        if not auto:
            fim("!! o nome do arquivo nao diz qual denominador foi usado.\n"
                "   Com --x total no 15, passe --proporcional 1.\n"
                "   Com o denominador de Mb, passe --proporcional exp,con\n"
                "   (por exemplo --proporcional 0.54,0.62).")
        PROP = auto
    refs = [float(x) for x in PROP.split(",")]
    if len(refs) == 1:
        print("   referencia de proporcionalidade: %.2f, unica" % refs[0])
    else:
        print("   referencia: %.2f no ramo em expansao, %.2f no em contracao"
              % (refs[0], refs[1]))

    D = []
    ctrl = None
    tirou = {"fora": [], "degenerada": [], "poucos": []}
    for L in linhas:
        cat = (L.get("Category") or "").strip()
        e, c = num(L.get("PIC exp exponent")), num(L.get("PIC con exponent"))
        se, sc = num(L.get("PIC exp se")), num(L.get("PIC con se"))
        z = num(L.get("PIC z"))
        ne, nc = num(L.get("PIC exp n")) or 0, num(L.get("PIC con n")) or 0
        if not cat or e is None or c is None:
            continue
        low = cat.lower()
        if low in CONTROLE:
            ctrl = {"cat": cat, "e": e, "c": c, "z": z}
            continue
        if not TUDO and (low in FORA or low in EXTRA):
            tirou["fora"].append(cat)
            continue
        # linha degenerada: sem variacao em nenhum dos dois ramos
        if not TUDO and abs(e) < 1e-9 and abs(c) < 1e-9 and \
                (se or 0) < 1e-9 and (sc or 0) < 1e-9:
            tirou["degenerada"].append(cat)
            continue
        if ne < MIN_N or nc < MIN_N:
            tirou["poucos"].append(cat)
            continue
        D.append({"cat": cat, "e": e, "c": c, "se": se or 0.0, "sc": sc or 0.0,
                  "z": z, "ast": z is not None and abs(z) > ZLIM})
    for rot, lst in (("fora: nao sao categorias bacterianas", tirou["fora"]),
                     ("degeneradas: expoente e erro zero", tirou["degenerada"]),
                     ("poucos contrastes (< %d)" % MIN_N, tirou["poucos"])):
        if lst:
            print("   %d %s: %s" % (len(lst), rot, ", ".join(sorted(lst))))
    if ctrl:
        print("   CONTROLE '%s' fora da figura: %.3f no ramo em expansao, "
              "%.3f no em contracao" % (ctrl["cat"], ctrl["e"], ctrl["c"]))
    else:
        print("   aviso: nao achei a linha de controle do total de KOs")
    if len(D) < 4:
        fim("!! so %d categorias com n >= %d nos dois ramos" % (len(D), MIN_N))
    D.sort(key=lambda d: d["e"])
    nast = sum(1 for d in D if d["ast"])
    print("   %d categorias desenhadas, %d com |z PIC| > %.1f" % (len(D), nast, ZLIM))
    print("   categorias com asterisco: %s"
          % ", ".join(d["cat"] for d in D if d["ast"]) if nast else "   nenhuma")

    plt.rcParams.update({
        "font.size": 8, "axes.labelsize": 8, "xtick.labelsize": 7,
        "ytick.labelsize": 7, "legend.fontsize": 7,
        "axes.spines.top": False, "axes.spines.right": False,
        "xtick.direction": "out", "ytick.direction": "out",
        "legend.frameon": False, "pdf.fonttype": 42, "ps.fonttype": 42,
        "savefig.bbox": "tight", "figure.dpi": 400})

    alt = max(3.0, min(ALT, 0.26 * len(D) + 1.6))
    fig, ax = plt.subplots(figsize=(LARG, alt))
    ys = list(range(len(D)))
    # linha cinza ligando os dois ramos, para que o par seja lido junto
    for i, d in enumerate(D):
        ax.plot([d["c"], d["e"]], [i, i], color="0.75", lw=0.8, zorder=1)
    ax.errorbar([d["c"] for d in D], ys, xerr=[d["sc"] for d in D], fmt="o",
                ms=4.5, mfc="white", mec=AZUL, ecolor=AZUL, elinewidth=1.0,
                capsize=2, lw=0, zorder=3, label="contracting branch")
    ax.errorbar([d["e"] for d in D], ys, xerr=[d["se"] for d in D], fmt="o",
                ms=4.5, color=LARANJA, ecolor=LARANJA, elinewidth=1.0,
                capsize=2, lw=0, zorder=3, label="expanding branch")
    if len(refs) == 1:
        ax.axvline(refs[0], color="0.4", ls="--", lw=0.9, zorder=2,
                   label="proportional (%.2f)" % refs[0])
    else:
        ax.axvline(refs[0], color=LARANJA, ls="--", lw=0.9, zorder=2,
                   label="proportional, expanding (%.2f)" % refs[0])
        ax.axvline(refs[1], color=AZUL, ls="--", lw=0.9, zorder=2,
                   label="proportional, contracting (%.2f)" % refs[1])
    ax.axvline(0.0, color="0.75", lw=0.8, zorder=1)
    ax.set_yticks(ys)
    ax.set_yticklabels([d["cat"] + ("  *" if d["ast"] else "") for d in D])
    ax.set_ylim(-0.8, len(D) - 0.2)
    ax.set_xlabel("scaling exponent (phylogenetically independent contrasts)")
    # legenda fora dos eixos, como nas outras figuras do conjunto: dentro ela
    # colide com as barras de erro das categorias de baixo
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.10 - 0.9 / alt),
              ncol=3 if len(refs) == 1 else 2)
    ax.margins(x=0.04)

    arq = "%s_fig3_pic.pdf" % prefixo
    fig.savefig(arq)
    plt.close(fig)
    print("\n>> escrito %s" % arq)
    print("   O asterisco agora marca |z PIC| > %.1f, nao o z de minimos" % ZLIM)
    print("   quadrados. Se transducao de sinal perdeu o asterisco, a figura")
    print("   passou a concordar com o texto da secao 3.")
    print("   figura de %.1f x %.1f pol; confira no tamanho final" % (LARG, alt))
    fim()


if __name__ == "__main__":
    main()
