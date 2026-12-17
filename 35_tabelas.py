#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""35_tabelas.py -- Tabelas 1 a 3 do manuscrito, prontas para submissao

Tabela 1  os genomas usados, com qualidade e habitat
Tabela 2  escala por classe funcional Pfam, com os dois testes
Tabela 3  agrupamentos biossinteticos por genoma

Tudo em ingles, inclusive cabecalhos e valores de celula, e com as unidades
no cabecalho e nao repetidas em cada linha. Numeros formatados com o mesmo
numero de casas dentro de cada coluna, que e o que a revisao cobra.

Imprime um resumo do que entrou em cada tabela e avisa onde faltou dado, em
vez de escrever celula vazia sem explicacao.

Uso:
    python3 35_tabelas.py <prefixo de saida>
            [--sizes tabelas/phylum_phylum.tsv]
            [--lifestyle ARQ] [--classes tabelas/classe_reg_classe_pfam.tsv]
            [--antismash tabelas/antismash_regioes_verificadas.tsv]
            [--so-ordem]
"""

import csv
import io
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


def fim(msg=""):
    if msg:
        print(msg)
    print("=== 35_tabelas.py terminou ===")
    sys.exit(0)


def le(cam):
    if not cam or not os.path.exists(cam):
        return None
    b = open(cam, encoding="utf-8", errors="replace").read()
    if not b.strip():
        return None
    sep = "\t" if "\t" in b.splitlines()[0] else ","
    return list(csv.DictReader(io.StringIO(b), delimiter=sep))


def campo(L, *alvos):
    for alvo in alvos:
        for k, v in L.items():
            if k and k.strip().lower() == alvo.strip().lower():
                return (v or "").strip()
    return ""


def num(s):
    try:
        return float(str(s).replace("+", ""))
    except (TypeError, ValueError):
        return None


def fmt(v, casas=2):
    return ("%.*f" % (casas, v)) if v is not None else "NA"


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
    LIFE = os.path.expanduser(opt("--lifestyle",
                                  os.path.join(BRU, "tamanho_iqtree_tips.tsv")))
    CLA = os.path.expanduser(opt("--classes", "tabelas/classe_reg_classe_pfam.tsv"))
    AS = os.path.expanduser(opt("--antismash",
                                "tabelas/antismash_regioes_verificadas.tsv"))
    SO_ORDEM = "--so-ordem" in argv
    argv = [a for a in argv if not a.startswith("--")]
    if not argv:
        sys.exit(__doc__)
    pref = argv[0]
    os.makedirs(os.path.dirname(pref) or ".", exist_ok=True)

    # ------------------------------------------------------------ Tabela 1
    T = le(TAB)
    if T is None:
        fim("!! nao achei %s" % TAB)
    hab = {}
    L2 = le(LIFE)
    if L2:
        for L in L2:
            k = nucleo(campo(L, "Assembly accession", "Accession"))
            if k:
                hab[k] = campo(L, "Lifestyle", "Habitat")
    else:
        print("   aviso: sem %s; a coluna de habitat sai como NA"
              % os.path.basename(LIFE))

    linhas1, sem_hab = [], 0
    for L in T:
        k = nucleo(campo(L, "Accession"))
        if not k:
            continue
        ordem = campo(L, "Order")
        if SO_ORDEM and ordem and "Xenobiales" not in ordem:
            continue
        h = hab.get(k, "")
        if not h:
            sem_hab += 1
        cds = num(campo(L, "CDS"))
        fr = num(campo(L, "Fraction"))
        linhas1.append({
            "Accession": ("GCA_" + k) if not k.startswith("GC") else k,
            "Genus": campo(L, "Genus"), "Species": campo(L, "Species"),
            "Habitat": h or "NA", "Size (Mb)": fmt(num(campo(L, "Mb"))),
            "Completeness (%)": fmt(num(campo(L, "Completeness")), 1),
            "Contamination (%)": fmt(num(campo(L, "Contamination")), 1),
            "Contigs": campo(L, "Contigs") or "NA",
            "N50 (bp)": campo(L, "N50") or "NA",
            "GC (%)": fmt(num(campo(L, "GC")), 1),
            "CDS": "%d" % cds if cds else "NA",
            "CDS with a KO (%)": fmt(100.0 * fr, 1) if fr is not None else "NA"})
    linhas1.sort(key=lambda d: (d["Genus"], d["Species"], d["Accession"]))
    print(">> Tabela 1: %d genomas%s" % (len(linhas1),
                                         ", so Xenobiales" if SO_ORDEM else ""))
    if sem_hab:
        print("   %d sem habitat na tabela de estilo de vida" % sem_hab)

    # ------------------------------------------------------------ Tabela 2
    linhas2 = []
    C = le(CLA)
    if C is None:
        print("   aviso: nao achei %s; Tabela 2 nao sera escrita" % CLA)
    else:
        for L in C:
            cl = campo(L, "Class")
            if not cl or cl.lower() == "unclassified":
                continue
            linhas2.append({
                "Functional class": cl[0].upper() + cl[1:],
                "Pfam families": campo(L, "Families tested") or "NA",
                "Median exponent": fmt(num(campo(L, "Median exponent")), 3),
                "z vs all other families":
                    fmt(num(campo(L, "Mann-Whitney z (vs all)",
                                  "Mann-Whitney z")), 2),
                "p (Bonferroni)":
                    campo(L, "p (Bonferroni, vs all)", "p (Bonferroni)") or "NA",
                "z vs characterized only":
                    fmt(num(campo(L, "Mann-Whitney z (vs characterized)")), 2),
                "p (Bonferroni), characterized":
                    campo(L, "p (Bonferroni, vs characterized)") or "NA"})
        linhas2.sort(key=lambda d: -(num(d["Median exponent"]) or -9))
        print(">> Tabela 2: %d classes funcionais" % len(linhas2))

    # ------------------------------------------------------------ Tabela 3
    linhas3 = []
    A = le(AS)
    if A is None:
        print("   aviso: nao achei %s; Tabela 3 nao sera escrita" % AS)
    else:
        ct = {}
        for L in T:
            k = nucleo(campo(L, "Accession"))
            c = num(campo(L, "Contigs"))
            if k and c:
                ct[k] = int(c)
        G = defaultdict(lambda: {"tot": 0, "ripp": 0, "bp": 0.0,
                                 "mb": None, "hab": "", "prod": defaultdict(int)})
        for L in A:
            k = nucleo(campo(L, "Accession"))
            if not k:
                continue
            g = G[k]
            g["tot"] += 1
            if campo(L, "RiPP").lower().startswith("y"):
                g["ripp"] += 1
            g["bp"] += num(campo(L, "Length (bp)")) or 0.0
            g["mb"] = g["mb"] or num(campo(L, "Genome size (Mb)"))
            g["hab"] = g["hab"] or campo(L, "Habitat")
            for p in campo(L, "Products").split(";"):
                if p.strip():
                    g["prod"][p.strip()] += 1
        for k in sorted(G, key=lambda k: -(G[k]["mb"] or 0)):
            g = G[k]
            pc = 100.0 * g["bp"] / (g["mb"] * 1e6) if g["mb"] else None
            top = sorted(g["prod"].items(), key=lambda kv: (-kv[1], kv[0]))[:3]
            linhas3.append({
                "Accession": "GCA_" + k, "Habitat": g["hab"] or "NA",
                "Size (Mb)": fmt(g["mb"]), "Contigs": ct.get(k, "NA"),
                "Regions": g["tot"], "RiPP regions": g["ripp"],
                "Other regions": g["tot"] - g["ripp"],
                "Total region length (kb)": fmt(g["bp"] / 1000.0, 1),
                "Percent of genome": fmt(pc, 2),
                "Mean region length (kb)":
                    fmt(g["bp"] / g["tot"] / 1000.0, 1) if g["tot"] else "NA",
                "Most frequent products":
                    "; ".join("%s (%d)" % (p, n) for p, n in top)})
        print(">> Tabela 3: %d genomas com antiSMASH" % len(linhas3))
        falta = [k for k in G if k not in ct]
        if falta:
            print("   %d sem numero de contigs: %s" % (len(falta), ", ".join(falta)))

    # ------------------------------------------------------------- escrita
    def grava(nome, linhas, titulo):
        if not linhas:
            return
        arq = "%s_%s.tsv" % (pref, nome)
        with open(arq, "w", newline="", encoding="utf-8") as out:
            w = csv.DictWriter(out, fieldnames=list(linhas[0]), delimiter="\t",
                               lineterminator="\n")
            w.writeheader()
            w.writerows(linhas)
        print("   escrito %s  (%s)" % (arq, titulo))

    print()
    grava("tabela1_genomes", linhas1, "Table 1. Genomes analysed")
    grava("tabela2_classes", linhas2, "Table 2. Scaling by functional class")
    grava("tabela3_bgc", linhas3, "Table 3. Biosynthetic gene cluster content")
    print("\n   Legendas sugeridas, para o manuscrito:")
    print("   Table 1. Genomes analysed, with assembly quality and habitat.")
    print("   Table 2. Scaling exponent of Pfam domain families by functional")
    print("            class, against total protein count. The families used to")
    print("            identify the signalling result are excluded.")
    print("   Table 3. Biosynthetic gene cluster content per genome, from")
    print("            antiSMASH 8.0.4 output files.")
    fim()


if __name__ == "__main__":
    main()
