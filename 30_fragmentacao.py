#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""30_fragmentacao.py -- a montagem fragmentada derruba a densidade por mil?

A SUSPEITA. QWHO01 tem mediana de Response_reg de 12,47 por mil proteinas,
abaixo de Xenobium (15,24) apesar de genomas bem maiores. Um dos tres genomas
do genero tem 808 contigs. Se a fragmentacao fraciona genes, ela infla a
contagem de proteinas e derruba qualquer densidade expressa por mil.

TRES DIAGNOSTICOS, do mais direto ao mais indireto:

  1. proteinas por Mb contra numero de contigs. Se a fragmentacao inflar a
     contagem, esta correlacao tem de ser POSITIVA. Nao depende do traco.
  2. comprimento mediano de proteina contra contigs. Tem de ser NEGATIVA:
     gene fracionado vira duas proteinas curtas.
  3. densidade regulatoria contra contigs, e as correlacoes parciais de
     densidade contra Mb controlando contigs e contra contigs controlando Mb.

O 1 e o 2 sao o teste do MECANISMO e nao da hipotese. Se os dois derem nulo, a
fragmentacao nao esta inflando nada nestes genomas e a posicao do QWHO01 e
biologica. Se derem o sinal previsto, o 3 diz quanto disso contamina o traco.

Uso:
    python3 30_fragmentacao.py <tabela> <prefixo> [--pfam DIR] [--faa DIR]
            [--familias A,B,C]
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
SINAL = ("Response_reg", "HisKA", "HATPase_c", "Hpt", "PAS", "PAS_3", "PAS_4",
         "PAS_8", "PAS_9", "GAF", "GAF_2", "GGDEF", "cNMP_binding", "BTAD")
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
    print("=== 30_fragmentacao.py terminou ===")
    sys.exit(0)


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


def pearson(a, b):
    n = len(a)
    if n < 4:
        return None
    ma, mb = sum(a) / n, sum(b) / n
    num = sum((a[i] - ma) * (b[i] - mb) for i in range(n))
    da = math.sqrt(sum((x - ma) ** 2 for x in a))
    db = math.sqrt(sum((x - mb) ** 2 for x in b))
    return num / (da * db) if da and db else None


def spearman(a, b):
    if len(a) < 4:
        return None
    return pearson(postos(a), postos(b))


def t_para_p(t, df):
    x = df / float(df + t * t)

    def betainc(a, b, x):
        if x <= 0:
            return 0.0
        if x >= 1:
            return 1.0
        lb = math.lgamma(a) + math.lgamma(b) - math.lgamma(a + b)
        front = math.exp(math.log(x) * a + math.log(1 - x) * b - lb) / a
        f, c, d = 1.0, 1.0, 0.0
        for i in range(200):
            m = i // 2
            if i == 0:
                num = 1.0
            elif i % 2 == 0:
                num = (m * (b - m) * x) / ((a + 2 * m - 1) * (a + 2 * m))
            else:
                num = -((a + m) * (a + b + m) * x) / ((a + 2 * m) * (a + 2 * m + 1))
            d = 1.0 + num * d
            d = 1.0 / (d if abs(d) > 1e-30 else 1e-30)
            c = 1.0 + num / (c if abs(c) > 1e-30 else 1e-30)
            f *= c * d
            if abs(1.0 - c * d) < 1e-10:
                break
        return front * (f - 1.0)
    a_ = 0.5 * df
    p = (betainc(a_, 0.5, x) if x < (a_) / (a_ + 1.5)
         else 1 - betainc(0.5, a_, 1 - x))
    return max(0.0, min(1.0, p))


def p_rho(rho, n):
    if rho is None or n < 4 or abs(rho) >= 1:
        return None
    t = rho * math.sqrt((n - 2) / (1 - rho * rho))
    return t_para_p(t, n - 2)


def parcial(a, b, c):
    """Spearman de a com b controlando c, por residuos de postos."""
    if len(a) < 5:
        return None
    ra, rb, rc = postos(a), postos(b), postos(c)

    def resid(y, x):
        n = len(y)
        mx, my = sum(x) / n, sum(y) / n
        sxx = sum((v - mx) ** 2 for v in x)
        if sxx <= 0:
            return None
        bb = sum((x[i] - mx) * (y[i] - my) for i in range(n)) / sxx
        return [y[i] - (my + bb * (x[i] - mx)) for i in range(n)]
    ea, eb = resid(ra, rc), resid(rb, rc)
    if ea is None or eb is None:
        return None
    return pearson(ea, eb)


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

    PFAM = os.path.expanduser(opt("--pfam", "pfam_out"))
    FAA = os.path.expanduser(opt("--faa", os.path.join(BRU, "anotacao", "faa")))
    FAMS = [f.strip() for f in opt("--familias", ",".join(SINAL)).split(",")
            if f.strip()]
    args = [a for a in argv if not a.startswith("--")]
    if len(args) < 2:
        sys.exit(__doc__)
    tab, prefixo = args[:2]

    b = open(tab, encoding="utf-8", errors="replace").read()
    sep = "\t" if "\t" in b.splitlines()[0] else ","

    def campo(L, alvo):
        for k, v in L.items():
            if k and k.strip().lower() == alvo.lower():
                return (v or "").strip()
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
            ct = float(campo(L, "Contigs"))
        except ValueError:
            continue
        if mb > 0 and cp > 0 and ct > 0:
            info[k] = {"mb": mb * 100 / cp, "ct": ct, "gen": campo(L, "Genus")}

    G = []
    for c in sorted(glob.glob(os.path.join(PFAM, "*.domtbl"))):
        acc = os.path.basename(c)[:-7]
        k = nucleo(acc)
        if k not in info:
            continue
        cam = os.path.join(FAA, acc + ".faa")
        if not os.path.exists(cam):
            continue
        n, comp, atual = 0, [], 0
        for ln in open(cam, encoding="utf-8", errors="replace"):
            if ln.startswith(">"):
                if atual:
                    comp.append(atual)
                atual = 0
                n += 1
            else:
                atual += len(ln.strip())
        if atual:
            comp.append(atual)
        if n < 100 or not comp:
            continue
        comp.sort()
        vistos = defaultdict(set)
        for ln in open(c, encoding="utf-8", errors="replace"):
            if ln.startswith("#"):
                continue
            p = ln.split()
            if len(p) > 4 and p[3] in FAMS:
                vistos[p[3]].add(p[0])
        G.append({"acc": k, "gen": info[k]["gen"], "mb": info[k]["mb"],
                  "ct": info[k]["ct"], "np": n,
                  "med": comp[len(comp) // 2],
                  "ppmb": n / info[k]["mb"],
                  "dens": 1000.0 * sum(len(v) for v in vistos.values()) / n,
                  "rr": 1000.0 * len(vistos.get("Response_reg", ())) / n,
                  "ramo": RAMO.get(info[k]["gen"], "outro")})
    if len(G) < 10:
        fim("!! so %d genomas utilizaveis" % len(G))
    print(">> %d genomas" % len(G))
    print("   contigs de %d a %d" % (min(g["ct"] for g in G),
                                     max(g["ct"] for g in G)))

    def bloco(rot, sub):
        n = len(sub)
        if n < 5:
            print("\n-- %s: so %d genomas, pulando --" % (rot, n))
            return
        print("\n-- %s (n = %d) --" % (rot, n))
        ct = [g["ct"] for g in sub]
        provas = [
            ("1. proteins per Mb vs contigs", [g["ppmb"] for g in sub], "+"),
            ("2. median protein length vs contigs", [g["med"] for g in sub], "-"),
            ("3. all 14 families per 1000 vs contigs", [g["dens"] for g in sub], "-"),
            ("   Response_reg per 1000 vs contigs", [g["rr"] for g in sub], "-"),
        ]
        print("   %-38s %8s %9s %s" % ("test", "rho", "p", "predicted"))
        for rot2, y, esp in provas:
            r = spearman(y, ct)
            p = p_rho(r, n)
            # rho = +-1 zera o denominador do t; o p nao e nan, e minusculo
            ps = ("%9.3g" % p) if p is not None else (
                "   <1e-15" if r is not None and abs(r) >= 1 else "        -")
            print("   %-38s %8s %s %s"
                  % (rot2, ("%+.3f" % r) if r is not None else "       -",
                     ps, esp))
        mb = [g["mb"] for g in sub]
        for rot2, y in (("all 14 per 1000", [g["dens"] for g in sub]),
                        ("Response_reg per 1000", [g["rr"] for g in sub])):
            a = parcial(y, mb, ct)
            c2 = parcial(y, ct, mb)
            print("   %-24s vs Mb | contigs  %+6.3f      vs contigs | Mb  %+6.3f"
                  % (rot2, a if a is not None else float("nan"),
                     c2 if c2 is not None else float("nan")))

    bloco("todos os genomas", G)
    bloco("so o ramo em expansao", [g for g in G if g["ramo"] == "expanding"])
    bloco("so o ramo em contracao", [g for g in G if g["ramo"] == "contracting"])

    print("\n-- por genoma, ramo em expansao, ordenado por contigs --")
    print("   %-14s %-10s %6s %6s %7s %7s %7s %7s"
          % ("accession", "genus", "Mb", "ctg", "prot", "prot/Mb", "med len", "RR/1k"))
    for g in sorted([x for x in G if x["ramo"] == "expanding"],
                    key=lambda x: -x["ct"]):
        print("   %-14s %-10s %6.2f %6d %7d %7.0f %7d %7.2f"
              % (g["acc"], g["gen"][:10], g["mb"], g["ct"], g["np"],
                 g["ppmb"], g["med"], g["rr"]))

    arq = "%s_fragmentacao.tsv" % prefixo
    with open(arq, "w", newline="", encoding="utf-8") as out:
        w = csv.writer(out, delimiter="\t")
        w.writerow(["Accession", "Genus", "Branch", "Genome size (Mb)", "Contigs",
                    "Proteins", "Proteins per Mb", "Median protein length (aa)",
                    "14 families per 1000 proteins", "Response_reg per 1000"])
        for g in sorted(G, key=lambda x: -x["ct"]):
            w.writerow([g["acc"], g["gen"], g["ramo"], "%.2f" % g["mb"],
                        int(g["ct"]), g["np"], "%.0f" % g["ppmb"], g["med"],
                        "%.2f" % g["dens"], "%.2f" % g["rr"]])
    print("\n>> escrito %s" % arq)
    print("   Leia 1 e 2 primeiro: eles testam o mecanismo, nao a hipotese.")
    fim()


if __name__ == "__main__":
    main()
