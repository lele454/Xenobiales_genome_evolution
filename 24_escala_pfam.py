#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""24_escala_pfam.py -- quais familias de dominio crescem desproporcionalmente?

POR QUE REFAZER COM PFAM. A analise de escala por categoria KEGG so enxerga
20,7% dos genes acrescentados na expansao; 39,4% tem dominio Pfam e nenhum KO,
e sao invisiveis para ela. Ao nivel de familia Pfam a cobertura sobe para cerca
de tres quintos da expansao. E a licao dos RiPP e que a granularidade importa:
o expoente de 2,5 so apareceu ao separar RiPP do resto.

O NULO CERTO E 1, NAO 0. A pergunta nao e "esta familia correlaciona com o
tamanho" -- quase toda familia correlaciona, porque genoma maior tem mais de
tudo. A pergunta e se ela cresce MAIS RAPIDO que o genoma. Por isso o teste e
contra inclinacao 1, e o eixo x e o numero total de proteinas, nao o Mb: assim
proporcionalidade e 1 por construcao.

CONTROLES. (1) A distribuicao de expoentes de todas as familias deve centrar
perto de 1; se nao centrar, o eixo x esta errado. (2) Correcao de Benjamini-
Hochberg sobre milhares de familias. (3) Opcao --so-engineered para refazer com
habitat fixo, que e onde o resultado dos RiPP ficou mais limpo.

LIMITACAO QUE PRECISA SER ESCRITA. Os genomas nao sao independentes: varios sao
congenericos. Este script nao aplica contrastes filogeneticos. Trate o ranking
como geracao de hipotese e confirme as familias do topo com o 20_pic_codon.py
adaptado, ou declare a limitacao.

Uso:
    python3 24_escala_pfam.py <prefixo> [--pfam DIR] [--faa DIR]
            [--sizes tabelas/phylum_phylum.tsv] [--min-genomas 0.8]
            [--min-copias 20] [--so-engineered] [--lifestyle ARQ]
"""

import csv
import glob
import io
import math
import os
import re
import sys
from collections import defaultdict

# Pastas de dados, configuraveis por variavel de ambiente (ver README).
# Os padroes supoem execucao a partir da raiz do projeto.
CASA = os.path.expanduser("~")
BRU = os.environ.get("BRUTICOLA_DIR", "Bruticola")
ACC = re.compile(r"GC[AF]_\d+\.\d+")
NU = re.compile(r"\d{6,}\.\d+")


def nucleo(x):
    m = ACC.search(x or "")
    if m:
        return m.group(0).split("_", 1)[1]
    m = NU.search(x or "")
    return m.group(0) if m else None


argv = sys.argv[1:]
SO_ENG = "--so-engineered" in argv
argv = [a for a in argv if a != "--so-engineered"]


def opt(nome, padrao):
    if nome in argv:
        i = argv.index(nome)
        if len(argv) > i + 1:
            v = argv[i + 1]
            del argv[i:i + 2]
            return v
    return padrao


PFAM = os.path.expanduser(opt("--pfam", "pfam_out"))
FAA = os.path.expanduser(opt("--faa", os.path.join(BRU, "anotacao", "faa")))
TAB = os.path.expanduser(opt("--sizes", "tabelas/phylum_phylum.tsv"))
LIFE = os.path.expanduser(opt("--lifestyle",
                              os.path.join(BRU, "tamanho_iqtree_tips.tsv")))
MIN_G = float(opt("--min-genomas", "0.8"))
MIN_C = int(opt("--min-copias", "20"))
argv = [a for a in argv if not a.startswith("--")]
if not argv:
    sys.exit(__doc__)
PREFIXO = argv[0]


def fim(msg=""):
    if msg:
        print(msg)
    print("=== 24_escala_pfam.py terminou ===")
    sys.exit(0)


def ler(cam):
    b = open(cam, encoding="utf-8", errors="replace").read()
    sep = "\t" if "\t" in b.splitlines()[0] else ","
    return list(csv.DictReader(io.StringIO(b), delimiter=sep))


def campo(L, alvo):
    for k, v in L.items():
        if k and k.strip().lower() == alvo.lower():
            return (v or "").strip()
    return ""


# ------------------------------------------------------- tamanho e ambiente
info = {}
if os.path.exists(TAB):
    for L in ler(TAB):
        k = nucleo(campo(L, "Accession"))
        if not k:
            continue
        if campo(L, "Order") and "Xenobiales" not in campo(L, "Order"):
            continue
        try:
            mb = float(campo(L, "Mb")); cp = float(campo(L, "Completeness"))
        except ValueError:
            continue
        if mb > 0 and cp > 0:
            info[k] = {"mb": mb * 100 / cp, "gen": campo(L, "Genus")}
amb = {}
if os.path.exists(LIFE):
    for L in ler(LIFE):
        k = nucleo(campo(L, "Assembly accession"))
        if k:
            amb[k] = campo(L, "Lifestyle")

arqs = sorted(glob.glob(os.path.join(PFAM, "*.domtbl")))
if not arqs:
    fim("nenhum .domtbl em %s" % PFAM)

genomas = []
for c in arqs:
    acc = os.path.basename(c)[:-7]
    k = nucleo(acc)
    if k not in info:
        continue
    if SO_ENG and amb.get(k) != "engineered":
        continue
    genomas.append((acc, k, c))
if len(genomas) < 8:
    fim("so %d genomas utilizaveis; preciso de pelo menos 8" % len(genomas))
print(">> %d genomas%s" % (len(genomas), " ('engineered')" if SO_ENG else ""))
tam = [info[k]["mb"] for _, k, _ in genomas]
print("   tamanho de %.2f a %.2f Mb" % (min(tam), max(tam)))


def n_prot(acc):
    c = os.path.join(FAA, acc + ".faa")
    if not os.path.exists(c):
        return 0
    n = 0
    for ln in open(c, encoding="utf-8", errors="replace"):
        if ln.startswith(">"):
            n += 1
    return n


# ------------------------------------------- contagem por familia por genoma
# hmmsearch --domtblout: col1 = proteina, col4 = nome da familia (o HMM e a
# consulta). Conta PROTEINAS distintas por familia, nao acertos de dominio,
# senao proteina com repeticao interna pesa como varias.
cont = defaultdict(dict)
total_prot = {}
for acc, k, c in genomas:
    vistos = defaultdict(set)
    for ln in open(c, encoding="utf-8", errors="replace"):
        if ln.startswith("#"):
            continue
        p = ln.split()
        if len(p) > 4:
            vistos[p[3]].add(p[0])
    for fam, s in vistos.items():
        cont[fam][acc] = len(s)
    total_prot[acc] = n_prot(acc) or sum(len(s) for s in vistos.values())
    print("   %-18s %6d proteinas, %5d familias"
          % (acc, total_prot[acc], len(vistos)))

accs = [a for a, _, _ in genomas]
x = [math.log10(total_prot[a]) for a in accs]
mbs = {a: info[k]["mb"] for a, k, _ in genomas}
print("\n>> %d familias Pfam vistas" % len(cont))


def regressao(xs, ys):
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = sum((v - mx) ** 2 for v in xs)
    if sxx <= 0:
        return None
    b = sum((xs[i] - mx) * (ys[i] - my) for i in range(n)) / sxx
    a = my - b * mx
    res = [ys[i] - (a + b * xs[i]) for i in range(n)]
    if n <= 2:
        return None
    s2 = sum(r * r for r in res) / (n - 2)
    se = math.sqrt(s2 / sxx) if s2 > 0 else 1e-12
    sst = sum((v - my) ** 2 for v in ys)
    r2 = 1 - sum(r * r for r in res) / sst if sst > 0 else 0.0
    return b, se, r2


def t_para_p(t, df):
    """p bicaudal da t de Student, sem scipy."""
    x = df / (df + t * t)
    def betainc(a, b, x):
        if x <= 0: return 0.0
        if x >= 1: return 1.0
        lbeta = (math.lgamma(a) + math.lgamma(b) - math.lgamma(a + b))
        front = math.exp(math.log(x) * a + math.log(1 - x) * b - lbeta) / a
        f, c, d = 1.0, 1.0, 0.0
        for i in range(0, 200):
            m = i // 2
            if i == 0:
                num = 1.0
            elif i % 2 == 0:
                num = (m * (b - m) * x) / ((a + 2*m - 1) * (a + 2*m))
            else:
                num = -((a + m) * (a + b + m) * x) / ((a + 2*m) * (a + 2*m + 1))
            d = 1.0 + num * d
            if abs(d) < 1e-30: d = 1e-30
            d = 1.0 / d
            c = 1.0 + num / c
            if abs(c) < 1e-30: c = 1e-30
            f *= c * d
            if abs(1.0 - c * d) < 1e-10:
                break
        return front * (f - 1.0)
    if x < (a_ := 0.5 * df) / (a_ + 0.5 + 1):
        p = betainc(0.5 * df, 0.5, x)
    else:
        p = 1 - betainc(0.5, 0.5 * df, 1 - x)
    return max(0.0, min(1.0, p))


n_min = max(8, int(MIN_G * len(accs)))
linhas = []
for fam, d in cont.items():
    if len(d) < n_min:
        continue
    if sum(d.values()) < MIN_C:
        continue
    pares = [(x[i], d.get(accs[i], 0)) for i in range(len(accs))]
    pares = [(xv, yv) for xv, yv in pares if yv > 0]
    if len(pares) < n_min:
        continue
    r = regressao([p[0] for p in pares], [math.log10(p[1]) for p in pares])
    if r is None:
        continue
    b, se, r2 = r
    df = len(pares) - 2
    t = (b - 1.0) / se if se > 0 else 0.0
    linhas.append({"fam": fam, "b": b, "se": se, "r2": r2, "t": t,
                   "p": t_para_p(t, df), "n": len(pares),
                   "copias": sum(d.values())})

if not linhas:
    fim("nenhuma familia passou os filtros")
print(">> %d familias em >= %d genomas e >= %d copias" % (len(linhas), n_min, MIN_C))

# controle 1: a distribuicao de expoentes centra perto de 1?
bs = sorted(L["b"] for L in linhas)
med = bs[len(bs) // 2]
print("\n-- controle: expoente mediano de TODAS as familias = %.3f" % med)
print("   (tem de ficar perto de 1; se nao ficar, o eixo x esta errado)")
print("   quartis %.2f a %.2f" % (bs[len(bs) // 4], bs[3 * len(bs) // 4]))

# Benjamini-Hochberg
linhas.sort(key=lambda L: L["p"])
m = len(linhas)
qmin = 1.0
for i in range(m - 1, -1, -1):
    q = linhas[i]["p"] * m / (i + 1)
    qmin = min(qmin, q)
    linhas[i]["q"] = min(1.0, qmin)

sup = sorted([L for L in linhas if L["b"] > 1 and L["q"] < 0.05],
             key=lambda L: -L["b"])
sub = sorted([L for L in linhas if L["b"] < 1 and L["q"] < 0.05],
             key=lambda L: L["b"])
print("\n   %d familias superlineares e %d sublineares com q < 0,05"
      % (len(sup), len(sub)))

for rot, lst in (("SUPERLINEARES (crescem mais rapido que o genoma)", sup),
                 ("SUBLINEARES (crescem mais devagar)", sub)):
    print("\n-- %s --" % rot)
    print("   %-24s %7s %6s %6s %7s %7s" % ("familia", "expoente", "EP", "r2",
                                            "copias", "q"))
    for L in lst[:30]:
        print("   %-24s %+7.2f %6.2f %6.2f %7d %7.1g"
              % (L["fam"][:24], L["b"], L["se"], L["r2"], L["copias"], L["q"]))
    if len(lst) > 30:
        print("   (%d a mais no TSV)" % (len(lst) - 30))

arq = "%s_escala_pfam.tsv" % PREFIXO
with open(arq, "w", newline="", encoding="utf-8") as out:
    w = csv.writer(out, delimiter="\t")
    w.writerow(["Pfam family", "Exponent", "SE", "r2", "t vs 1", "p", "q (BH)",
                "Genomes", "Total copies"])
    for L in sorted(linhas, key=lambda L: -L["b"]):
        w.writerow([L["fam"], "%.4f" % L["b"], "%.4f" % L["se"], "%.3f" % L["r2"],
                    "%.3f" % L["t"], "%.3g" % L["p"], "%.3g" % L["q"],
                    L["n"], L["copias"]])
print("\n>> escrito %s" % arq)
print("   LEMBRE: sem correcao filogenetica. Ranking e geracao de hipotese.")
fim()
