#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""31_classes_por_mb.py -- as classes da secao 12, por mil genes E por Mb

POR QUE. Toda medida por mil genes tem no denominador uma contagem que a
fragmentacao de montagem infla: gene partido por uma quebra vira duas proteinas.
Nestes genomas o efeito foi medido e existe -- proteinas por Mb contra contigs
da rho +0,475 (p = 0,008) e comprimento mediano contra contigs da -0,631
(p = 1,8e-4). A densidade por Mb nao usa a contagem no denominador, entao as
duas lado a lado mostram quais afirmacoes da secao 12 dependem do denominador.

A SUSPEITA ESPECIFICA. A classe de transportadores ABC vai na direcao contraria
a narrativa do artigo (Bruticola tem MAIS por mil genes), o que a torna a
afirmacao mais fragil do conjunto. Se ela inverter ou encolher ao mudar de
denominador, e preciso saber antes do revisor.

Imprime tambem, por grupo, as correlacoes de posto entre contigs e cada
denominador, para que se veja de onde vem qualquer diferenca.

Uso:
    python3 31_classes_por_mb.py <tabela> <prefixo> [--kofam DIR] [--faa DIR]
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
RAMO = {"CAYRFU01": "expanding", "JADMJV01": "expanding",
        "QWHO01": "expanding", "JAEXNA01": "expanding",
        "Xenobium": "contracting", "CAZQPM01": "contracting",
        "JAFSXO01": "contracting", "RGIG3641": "contracting",
        "Bruticola": "contracting"}

CLASSES = [
 ("receptor de membrana externa", r"outermembrane recepter|outer membrane receptor|TonB"),
 ("transportador ABC",           r"transport system (permease|ATP-binding|substrate-binding)"),
 ("sistema de dois componentes", r"two-component system"),
 ("fator sigma",                 r"RNA polymerase sigma|sigma-70 factor|sigma factor"),
 ("glicosil hidrolase",          r"glycoside hydrolase|glucosidase|glucanase|"
                                 r"xylanase|chitinase|amylase|galactosidase"),
 ("peptidase e protease",        r"peptidase|protease"),
 ("quimiotaxia (MCP)",           r"methyl-accepting chemotaxis"),
 ("regulador transcricional",    r"family transcriptional regulator"),
]


def nomes_ko():
    arq = os.path.join(os.environ.get("KEGG_DIR", os.environ.get("KEGG_DIR", os.path.join(CASA, "db", "kegg"))), "ko_list.txt")
    if not os.path.exists(arq):
        try:
            os.makedirs(os.path.dirname(arq), exist_ok=True)
            import urllib.request
            urllib.request.urlretrieve("https://rest.kegg.jp/list/ko", arq)
        except Exception as e:
            fim("sem a lista de KO (%s); sem ela este script nao resolve nada"
                % type(e).__name__)
    d = {}
    for ln in open(arq, encoding="utf-8", errors="replace"):
        p = ln.rstrip("\n").split("\t")
        if len(p) > 1:
            d[p[0].replace("ko:", "")] = p[1]
    return d


def nucleo(x):
    m = ACC.search(x or "")
    if m:
        return m.group(0).split("_", 1)[1]
    m = NU.search(x or "")
    return m.group(0) if m else None


def fim(msg=""):
    if msg:
        print(msg)
    print("=== 31_classes_por_mb.py terminou ===")
    sys.exit(0)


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
    num = sum((ra[i] - ma) * (rb[i] - mb) for i in range(n))
    da = math.sqrt(sum((x - ma) ** 2 for x in ra))
    db = math.sqrt(sum((x - mb) ** 2 for x in rb))
    return num / (da * db) if da and db else None


def mann_whitney(a, c):
    na, nc = len(a), len(c)
    if na < 3 or nc < 3:
        return None
    todos = list(a) + list(c)
    r = postos(todos)
    u = sum(r[:na]) - na * (na + 1) / 2.0
    cont = defaultdict(int)
    for v in todos:
        cont[v] += 1
    n = na + nc
    tie = sum(x ** 3 - x for x in cont.values())
    s2 = (na * nc / 12.0) * ((n + 1) - tie / float(n * (n - 1)))
    return (u - na * nc / 2.0) / math.sqrt(s2) if s2 > 0 else None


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

    KOFAM = os.path.expanduser(opt("--kofam",
                                   os.path.join(BRU, "anotacao_full", "kofam")))
    FAA = os.path.expanduser(opt("--faa", os.path.join(BRU, "anotacao", "faa")))
    args = [a for a in argv if not a.startswith("--")]
    if len(args) < 2:
        sys.exit(__doc__)
    tab, prefixo = args[:2]

    b = open(tab, encoding="utf-8", errors="replace").read()
    sep = "\t" if "\t" in b.splitlines()[0] else ","

    def campo(L, alvo):
        for kk, vv in L.items():
            if kk and kk.strip().lower() == alvo.lower():
                return (vv or "").strip()
        return ""

    info = {}
    for L in csv.DictReader(io.StringIO(b), delimiter=sep):
        k = nucleo(campo(L, "Accession"))
        if not k:
            continue
        if campo(L, "Order") and "Xenobiales" not in campo(L, "Order"):
            continue
        try:
            mb = float(campo(L, "Mb"))
            cp = float(campo(L, "Completeness"))
        except ValueError:
            continue
        ct = campo(L, "Contigs")
        try:
            ct = float(ct)
        except ValueError:
            ct = None
        g = campo(L, "Genus")
        if mb > 0 and cp > 0 and g in RAMO:
            info[k] = {"mb": mb * 100 / cp, "ct": ct, "gen": g,
                       "ramo": RAMO[g]}

    # leitura do kofam, igual a do 22
    def kos_do_genoma(k):
        arqs = [x for pat in (k + "*", "GCA_" + k + "*", "GCF_" + k + "*")
                for x in glob.glob(os.path.join(KOFAM, pat)) if os.path.isfile(x)]
        if not arqs:
            return None
        cont = defaultdict(int)
        for x in arqs:
            for ln in open(x, encoding="utf-8", errors="replace"):
                if ln.startswith("*"):
                    p = ln.rstrip("\n").split("\t")
                    if len(p) > 2 and p[2].strip():
                        cont[p[2].strip()] += 1
        return cont

    def n_genes(k):
        for pat in ("GCA_" + k + ".faa", "GCF_" + k + ".faa", "*" + k + "*.faa"):
            for x in glob.glob(os.path.join(FAA, pat)):
                return sum(1 for ln in open(x, encoding="utf-8",
                                            errors="replace") if ln.startswith(">"))
        return 0

    G = []
    for k in sorted(info):
        c = kos_do_genoma(k)
        if c is None:
            continue
        n = n_genes(k)
        if not n:
            continue
        G.append({"acc": k, "cont": c, "n": n, "mb": info[k]["mb"],
                  "ct": info[k]["ct"], "ramo": info[k]["ramo"],
                  "gen": info[k]["gen"]})
    if len(G) < 10:
        fim("!! so %d genomas com kofam e .faa" % len(G))
    print(">> %d genomas" % len(G))
    for r in ("expanding", "contracting"):
        print("   %-12s %d" % (r, sum(1 for g in G if g["ramo"] == r)))

    com_ct = [g for g in G if g["ct"]]
    if len(com_ct) >= 6:
        print("\n-- de onde viria qualquer diferenca entre denominadores --")
        for r in ("expanding", "contracting"):
            s = [g for g in com_ct if g["ramo"] == r]
            if len(s) < 5:
                continue
            a = spearman([g["n"] / g["mb"] for g in s], [g["ct"] for g in s])
            print("   %-12s genes por Mb contra contigs: rho = %+.3f (n = %d)"
                  % (r, a if a is not None else float("nan"), len(s)))

    NOME = nomes_ko()
    if not NOME:
        fim("!! nao consegui a lista de nomes de KO")
    print("   %d nomes de KO" % len(NOME))

    print("\n-- classes funcionais, os dois denominadores --")
    print("   %-28s %4s %17s %17s %s"
          % ("class", "KOs", "per 1000 genes", "per Mb", "verdict"))
    print("   %-28s %4s %8s %8s %8s %8s"
          % ("", "", "exp", "contr", "exp", "contr"))
    saida = []
    for rot, pad in CLASSES:
        rx = re.compile(pad, re.I)
        kos = {k for k, v in NOME.items() if rx.search(v)}
        if not kos:
            print("   %-28s  0   (nenhum KO casou o padrao)" % rot[:28])
            continue
        v = {}
        for r in ("expanding", "contracting"):
            sub = [g for g in G if g["ramo"] == r]
            v[(r, "mil")] = sorted(1000.0 * sum(g["cont"].get(k, 0) for k in kos)
                                   / g["n"] for g in sub)
            v[(r, "mb")] = sorted(sum(g["cont"].get(k, 0) for k in kos) / g["mb"]
                                  for g in sub)

        def med(x):
            return x[len(x) // 2] if x else 0.0
        me, mc = med(v[("expanding", "mil")]), med(v[("contracting", "mil")])
        be, bc = med(v[("expanding", "mb")]), med(v[("contracting", "mb")])
        z1 = mann_whitney(v[("expanding", "mil")], v[("contracting", "mil")])
        z2 = mann_whitney(v[("expanding", "mb")], v[("contracting", "mb")])
        s1 = (1 if (z1 or 0) > 2 else (-1 if (z1 or 0) < -2 else 0))
        s2 = (1 if (z2 or 0) > 2 else (-1 if (z2 or 0) < -2 else 0))
        if s1 == s2:
            ver = "igual"
        elif s1 == 0 or s2 == 0:
            ver = "MUDA (so um dos dois e significativo)"
        else:
            ver = "INVERTE"
        print("   %-28s %4d %8.2f %8.2f %8.2f %8.2f  %s"
              % (rot[:28], len(kos), me, mc, be, bc, ver))
        print("   %-28s      z = %+5.2f          z = %+5.2f"
              % ("", z1 if z1 is not None else float("nan"),
                 z2 if z2 is not None else float("nan")))
        saida.append({"rot": rot, "nkos": len(kos), "me": me, "mc": mc,
                      "be": be, "bc": bc, "z1": z1, "z2": z2, "ver": ver})

    mudam = [s for s in saida if s["ver"] != "igual"]
    print("\n   %d de %d classes mudam de leitura ao trocar o denominador."
          % (len(mudam), len(saida)))
    for s in mudam:
        print("      %s: %s" % (s["rot"], s["ver"]))
    if not mudam:
        print("   Nenhuma afirmacao da secao 12 depende do denominador.")

    arq = "%s_classes_por_mb.tsv" % prefixo
    with open(arq, "w", newline="", encoding="utf-8") as out:
        w = csv.writer(out, delimiter="\t")
        w.writerow(["Functional class", "KOs matched",
                    "Median per 1000 genes (expanding)",
                    "Median per 1000 genes (contracting)", "Mann-Whitney z",
                    "Median per Mb (expanding)", "Median per Mb (contracting)",
                    "Mann-Whitney z (per Mb)", "Verdict"])
        for s in saida:
            g = lambda v: ("%.3f" % v) if v is not None else "NA"
            w.writerow([s["rot"], s["nkos"], "%.2f" % s["me"], "%.2f" % s["mc"],
                        g(s["z1"]), "%.2f" % s["be"], "%.2f" % s["bc"],
                        g(s["z2"]), s["ver"]])
    print("\n>> escrito %s" % arq)
    fim()


if __name__ == "__main__":
    main()
