#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""14_marker_kos.py -- KOs marcadores, por genoma, no mesmo conjunto do 13.

POR QUE. As afirmacoes do texto sobre respiracao, nucleotideos e biossintese
vieram de duas bases diferentes: os modulos usaram os genomas filtrados por
qualidade e as checagens de KO individual usaram todos. Denominador misturado
num paragrafo de Resultados e erro de revisao garantido. Este script refaz as
checagens sobre o conjunto filtrado, com o ramo em expansao ao lado para o
contraste, e grava a tabela para o suplementar.

CONTROLES. O primeiro bloco e de genes essenciais em qualquer bacteria viavel.
Se eles nao vierem perto de 100% nos dois grupos, a anotacao esta falhando e
nenhuma ausencia abaixo significa coisa alguma.

Uso:
    python3 14_marker_kos.py <kofam_hits_full.tsv> <conjunto.tsv> \\
            <qualidade_gtdb.tsv> <prefixo_saida> [--min-compl 90] [--max-cont 5]
"""

import csv
import re
import sys
from collections import defaultdict

RAMO = {"CAYRFU01": "expanding", "JADMJV01": "expanding",
        "QWHO01": "expanding", "JAEXNA01": "expanding",
        "Xenobium": "contracting", "CAZQPM01": "contracting",
        "JAFSXO01": "contracting", "RGIG3641": "contracting",
        "Bruticola": "contracting"}
INTESTINAL = {"JAFSXO01", "Bruticola", "RGIG3641"}

MARCADORES = [
    ("essential controls", [
        ("K00939", "adk", "adenylate kinase"),
        ("K03043", "rpoB", "RNA polymerase beta"),
        ("K02470", "gyrB", "DNA gyrase B"),
        ("K02111", "atpA", "F-type ATPase alpha"),
        ("K02112", "atpD", "F-type ATPase beta"),
    ]),
    ("respiratory chain", [
        ("K00334", "nuoB", "NADH dehydrogenase I subunit B"),
        ("K00336", "nuoD", "NADH dehydrogenase I subunit D"),
        ("K00239", "sdhA", "succinate dehydrogenase flavoprotein"),
        ("K02274", "coxA", "cytochrome c oxidase subunit I"),
        ("K00425", "cydA", "cytochrome bd ubiquinol oxidase I"),
    ]),
    ("quinone and heme", [
        ("K03179", "ubiA", "4-hydroxybenzoate polyprenyltransferase"),
        ("K02548", "menA", "dihydroxynaphthoate polyprenyltransferase"),
        ("K01698", "hemB", "porphobilinogen synthase"),
        ("K01599", "hemE", "uroporphyrinogen decarboxylase"),
    ]),
    ("ribonucleotide reductase", [
        ("K00525", "nrdA", "class I large subunit"),
        ("K00526", "nrdB", "class I small subunit"),
        ("K21636", "nrdD", "class III, anaerobic"),
    ]),
    ("nucleotide de novo", [
        ("K00764", "purF", "amidophosphoribosyltransferase"),
        ("K01933", "purM", "phosphoribosylformylglycinamidine cyclo-ligase"),
        ("K00602", "purH", "AICAR transformylase"),
        ("K00609", "pyrB", "aspartate carbamoyltransferase"),
        ("K01465", "pyrC", "dihydroorotase"),
    ]),
    ("nucleotide salvage", [
        ("K00760", "hpt", "hypoxanthine phosphoribosyltransferase"),
        ("K00759", "apt", "adenine phosphoribosyltransferase"),
        ("K03783", "deoD", "purine-nucleoside phosphorylase"),
        ("K00761", "upp", "uracil phosphoribosyltransferase"),
        ("K00876", "udk", "uridine kinase"),
        ("K00857", "tdk", "thymidine kinase"),
    ]),
    ("biosynthesis retained", [
        ("K00800", "aroA", "EPSP synthase, shikimate pathway"),
        ("K00058", "serA", "3-phosphoglycerate dehydrogenase"),
        ("K01738", "cysK", "cysteine synthase"),
        ("K01586", "lysA", "diaminopimelate decarboxylase"),
    ]),
]

chave = lambda a: (a or "").strip().rstrip("\r").split("_", 1)[-1]


def main():
    argv = sys.argv[1:]
    min_compl, max_cont = 90.0, 5.0
    for flag in ("--min-compl", "--max-cont"):
        if flag in argv:
            i = argv.index(flag)
            v = float(argv[i + 1])
            if flag == "--min-compl":
                min_compl = v
            else:
                max_cont = v
            argv = argv[:i] + argv[i + 2:]
    args = [a for a in argv if not a.startswith("--")]
    if len(args) < 4:
        sys.exit(__doc__)
    hits_tsv, conj_tsv, qual_tsv, prefixo = args[:4]

    with open(hits_tsv, encoding="utf-8", errors="replace") as fh:
        cab = fh.readline().rstrip("\n\r").split("\t")
        prim = fh.readline().rstrip("\n\r").split("\t")
    i_ko = next((i for i, v in enumerate(prim) if re.fullmatch(r"K\d{5}", v.strip())), None)
    i_ac = next((i for i, v in enumerate(prim) if re.search(r"GC[AF]_\d+\.\d+", v)), None)
    if i_ko is None or i_ac is None:
        sys.exit("!! colunas nao detectadas\n   %s\n   %s" % (cab, prim))
    dist = defaultdict(set)
    with open(hits_tsv, encoding="utf-8", errors="replace") as fh:
        fh.readline()
        for ln in fh:
            p = ln.rstrip("\n\r").split("\t")
            if len(p) <= max(i_ko, i_ac):
                continue
            m = re.search(r"GC[AF]_\d+\.\d+", p[i_ac])
            k = p[i_ko].strip()
            if m and re.fullmatch(r"K\d{5}", k):
                dist[chave(m.group(0))].add(k)

    qual = {}
    for ln in open(qual_tsv, encoding="utf-8", errors="replace"):
        p = ln.rstrip("\n\r").split("\t")
        if len(p) >= 3:
            try:
                qual[chave(p[0])] = (float(p[1]), float(p[2]))
            except ValueError:
                pass

    exp_g, gut_g, outros = [], [], []
    with open(conj_tsv, encoding="utf-8", errors="replace") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            k = chave(r.get("Assembly accession"))
            g = (r.get("Genus") or "").strip()
            if g not in RAMO or k not in qual or k not in dist:
                continue
            c, t = qual[k]
            if c < min_compl or t > max_cont:
                continue
            if RAMO[g] == "expanding":
                exp_g.append(k)
            elif g in INTESTINAL:
                gut_g.append(k)
            else:
                outros.append(k)

    print(">> conjunto, completude >= %.0f%% e contaminacao <= %.0f%%"
          % (min_compl, max_cont))
    print("   ramo em expansao: %d genomas" % len(exp_g))
    print("   clado intestinal: %d genomas" % len(gut_g))
    print("   demais do ramo em contracao (Xenobium, CAZQPM01): %d" % len(outros))
    if not exp_g or not gut_g:
        sys.exit("!! um dos grupos ficou vazio")

    linhas = []
    for grupo, itens in MARCADORES:
        print("\n==== %s ====" % grupo)
        print("%-8s %-7s %-44s %9s %9s" % ("KO", "gene", "produto", "expande", "intestinal"))
        for ko, gene, prod in itens:
            ne = sum(1 for k in exp_g if ko in dist[k])
            ng = sum(1 for k in gut_g if ko in dist[k])
            print("%-8s %-7s %-44s %4d/%-4d %4d/%-4d" % (
                ko, gene, prod[:44], ne, len(exp_g), ng, len(gut_g)))
            linhas.append({
                "Group": grupo, "KO": ko, "Gene": gene, "Product": prod,
                "Genomes expanding": "%d/%d" % (ne, len(exp_g)),
                "Genomes gut clade": "%d/%d" % (ng, len(gut_g)),
                "Pct expanding": "%.0f" % (100.0 * ne / len(exp_g)),
                "Pct gut clade": "%.0f" % (100.0 * ng / len(gut_g)),
            })

    saida = "%s_markers.tsv" % prefixo
    with open(saida, "w", newline="", encoding="utf-8") as out:
        w = csv.DictWriter(out, fieldnames=list(linhas[0]), delimiter="\t",
                           lineterminator="\n")
        w.writeheader(); w.writerows(linhas)
    print("\n>> escrito %s" % saida)

    ctrl = [L for L in linhas if L["Group"] == "essential controls"]
    pior = min(float(L["Pct gut clade"]) for L in ctrl)
    print("\n==== leitura ====")
    print("   menor controle essencial no clado intestinal: %.0f%%" % pior)
    if pior < 85:
        print("   !! abaixo de 85%: a anotacao esta falhando nesses genomas e")
        print("      nenhuma ausencia das outras secoes pode ser interpretada.")
    else:
        print("   acima de 85%: a anotacao recupera o que existe, entao as")
        print("      ausencias das outras secoes sao do conteudo genico.")
    print("---- FIM ----")


if __name__ == "__main__":
    main()
