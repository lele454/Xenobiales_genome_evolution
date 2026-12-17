#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""12_pathway_loss.py -- quais vias o clado intestinal perdeu, via a via.

POR QUE ESTE SCRIPT EXISTE. Os expoentes por categoria dizem que cofatores e
vitaminas encolhem mais rapido que o genoma no ramo que contrai (expoente 1,16
contra um total de ~0,62). Isso e um padrao, nao um mecanismo. Para o argumento
ecologico e preciso nome proprio: QUAL via foi perdida, e portanto de que o
organismo passou a depender. "Perdeu biossintese de biotina" e uma previsao
testavel sobre dependencia de hospedeiro; "expoente 1,16" nao e.

COMO LE. Para cada via do KEGG, conta os KOs distintos presentes por genoma e
toma a mediana do genero. Compara o ramo que expande com o que contrai. Vias
com queda grande nas subcategorias de aminoacidos e de cofatores e vitaminas
sao as candidatas a auxotrofia.

CUIDADO COM COMPLETUDE. Genoma incompleto perde KO por amostragem, nao por
evolucao. So entram genomas acima do limiar de completude, como no 02.

LIMITE. A cobertura de KOs de uma via no KEGG vem de muitos organismos, entao
nenhuma bacteria tem 100% de via nenhuma. O numero absoluto nao significa nada;
o que significa e a COMPARACAO entre os generos.

Uso:
    python3 12_pathway_loss.py <kofam_hits_full.tsv> <ko00001.keg> \\
            <conjunto.tsv> <qualidade_gtdb.tsv> <prefixo_saida> \\
            [--min-compl 90] [--max-cont 5]
"""

import csv
import re
import sys
from collections import defaultdict
from statistics import median

RAMO = {"CAYRFU01": "expanding", "JADMJV01": "expanding",
        "QWHO01": "expanding", "JAEXNA01": "expanding",
        "Xenobium": "contracting", "CAZQPM01": "contracting",
        "JAFSXO01": "contracting", "RGIG3641": "contracting",
        "Bruticola": "contracting"}

# o clado intestinal propriamente dito, dentro do ramo que contrai
INTESTINAL = {"JAFSXO01", "Bruticola", "RGIG3641"}

# subcategorias B do KEGG que geram auxotrofia quando perdidas
FOCO = {"09105": "amino acid", "09106": "other amino acids",
        "09108": "cofactors and vitamins"}

chave = lambda a: (a or "").strip().rstrip("\r").split("_", 1)[-1]


def le_tsv(c):
    with open(c, encoding="utf-8", errors="replace") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            yield {k: (v or "").strip().rstrip("\r") for k, v in r.items()}


def carrega_vias(caminho):
    """C do ko00001.keg -> (codigo, nome, subcategoria B) -> conjunto de KOs."""
    vias, nomes, sub = defaultdict(set), {}, {}
    a = b = c = None
    for ln in open(caminho, encoding="utf-8", errors="replace"):
        if not ln or ln[0] not in "ABCD":
            continue
        corpo = ln[1:].strip().lstrip("<b>").rstrip("</b>").strip()
        m = re.match(r"(\d{5})\s+(.*)", corpo)
        if ln[0] == "A":
            a, b, c = (m.group(1) if m else None), None, None
        elif ln[0] == "B":
            b, c = (m.group(1) if m else None), None
        elif ln[0] == "C":
            c = m.group(1) if m else None
            if c:
                nomes[c] = re.sub(r"\s*\[PATH:.*\]$", "", m.group(2)).strip()
                sub[c] = b
        elif ln[0] == "D" and c and a == "09100":
            mk = re.match(r"(K\d{5})", corpo)
            if mk:
                vias[c].add(mk.group(1))
    print("   KEGG: %d vias de metabolismo" % len(vias))
    return vias, nomes, sub


def carrega_hits(caminho):
    with open(caminho, encoding="utf-8", errors="replace") as fh:
        cab = fh.readline().rstrip("\n\r").split("\t")
        prim = fh.readline().rstrip("\n\r").split("\t")
    i_ko = next((i for i, v in enumerate(prim) if re.fullmatch(r"K\d{5}", v.strip())), None)
    i_ac = next((i for i, v in enumerate(prim) if re.search(r"GC[AF]_\d+\.\d+", v)), None)
    if i_ko is None or i_ac is None:
        sys.exit("!! colunas nao detectadas\n   cabecalho: %s\n   linha: %s" % (cab, prim))
    dist = defaultdict(set)
    with open(caminho, encoding="utf-8", errors="replace") as fh:
        fh.readline()
        for ln in fh:
            p = ln.rstrip("\n\r").split("\t")
            if len(p) <= max(i_ko, i_ac):
                continue
            m = re.search(r"GC[AF]_\d+\.\d+", p[i_ac])
            k = p[i_ko].strip()
            if m and re.fullmatch(r"K\d{5}", k):
                dist[chave(m.group(0))].add(k)
    print("   anotacao: %d genomas" % len(dist))
    return dist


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
    if len(args) < 5:
        sys.exit(__doc__)
    hits_tsv, keg, conj_tsv, qual_tsv, prefixo = args[:5]

    print(">> KEGG");    vias, nomes, sub = carrega_vias(keg)
    print(">> anotacao"); dist = carrega_hits(hits_tsv)

    conj = {chave(r["Assembly accession"]): r for r in le_tsv(conj_tsv)}
    qual = {}
    for ln in open(qual_tsv, encoding="utf-8", errors="replace"):
        p = ln.rstrip("\n\r").split("\t")
        if len(p) >= 3:
            try:
                qual[chave(p[0])] = (float(p[1]), float(p[2]))
            except ValueError:
                pass

    sel = []
    for k, r in conj.items():
        g = r.get("Genus", "").strip()
        if g not in RAMO or k not in qual or k not in dist:
            continue
        c, t = qual[k]
        if c >= min_compl and t <= max_cont:
            sel.append((k, g, RAMO[g]))
    print("\n>> %d genomas acima de %.0f%% de completude" % (len(sel), min_compl))
    for ramo in ("expanding", "contracting"):
        gg = sorted({g for _, g, r_ in sel if r_ == ramo})
        print("   %-12s n=%2d  %s" % (ramo, sum(1 for _, _, r_ in sel if r_ == ramo),
                                      ", ".join(gg)))
    if not sel:
        sys.exit("!! nenhum genoma selecionado")

    # KOs por via, por genoma -> mediana por genero e por ramo
    por_genero = defaultdict(list)
    for k, g, r_ in sel:
        por_genero[g].append(k)

    linhas = []
    for c in sorted(vias):
        kos = vias[c]
        if len(kos) < 4:
            continue
        med_g = {}
        for g, membros in por_genero.items():
            med_g[g] = median([len(dist[k] & kos) for k in membros])
        exp = [med_g[g] for g in med_g if RAMO[g] == "expanding"]
        con = [med_g[g] for g in med_g if RAMO[g] == "contracting"]
        gut = [med_g[g] for g in med_g if g in INTESTINAL]
        if not exp or not con:
            continue
        m_exp, m_con, m_gut = median(exp), median(con), median(gut) if gut else None
        linhas.append({
            "Pathway": c, "Name": nomes.get(c, "?"),
            "Subcategory": FOCO.get(sub.get(c), sub.get(c) or "?"),
            "KOs in KEGG": len(kos),
            "Median expanding": m_exp, "Median contracting": m_con,
            "Median gut clade": m_gut if m_gut is not None else "",
            "Ratio gut/expanding": ("%.3f" % (m_gut / m_exp)) if m_gut is not None and m_exp else "",
            "Loss": (m_exp - m_gut) if m_gut is not None else "",
            **{"Median %s" % g: med_g[g] for g in sorted(med_g)},
        })

    campos = list(linhas[0])
    saida = "%s_pathways.tsv" % prefixo
    with open(saida, "w", newline="", encoding="utf-8") as out:
        w = csv.DictWriter(out, fieldnames=campos, delimiter="\t", lineterminator="\n")
        w.writeheader(); w.writerows(linhas)
    print(">> escrito %s (%d vias)" % (saida, len(linhas)))

    def perda(L):
        try:
            return -float(L["Loss"])
        except (ValueError, TypeError):
            return 0.0

    print("\n==== maiores perdas no clado intestinal ====")
    print("%-42s %-20s %6s %6s %6s" % ("via", "subcategoria", "exp", "gut", "razao"))
    for L in sorted(linhas, key=perda)[:20]:
        print("%-42s %-20s %6.1f %6.1f %6s" % (
            L["Name"][:42], str(L["Subcategory"])[:20],
            L["Median expanding"], L["Median gut clade"] or 0,
            L["Ratio gut/expanding"] or "-"))

    print("\n==== candidatas a auxotrofia ====")
    print("   vias de aminoacido ou cofator com menos de 40% do que o ramo")
    print("   que expande tem, e pelo menos 3 KOs de diferenca")
    print("%-46s %-20s %6s %6s" % ("via", "subcategoria", "exp", "gut"))
    n_aux = 0
    for L in sorted(linhas, key=perda):
        if str(L["Subcategory"]) not in FOCO.values():
            continue
        try:
            raz = float(L["Ratio gut/expanding"])
            dif = float(L["Loss"])
        except (ValueError, TypeError):
            continue
        if raz < 0.40 and dif >= 3:
            n_aux += 1
            print("%-46s %-20s %6.1f %6.1f" % (
                L["Name"][:46], L["Subcategory"], L["Median expanding"],
                L["Median gut clade"]))
    if not n_aux:
        print("   (nenhuma via passou no criterio)")

    print("\n==== leitura ====")
    print("   Uma via quase ausente no clado intestinal e presente nos genomas")
    print("   grandes e uma previsao de dependencia: o organismo passou a obter")
    print("   o produto do hospedeiro ou da comunidade. Isso se escreve com nome")
    print("   proprio no texto e e o que liga o eixo genomico ao ecologico.")
    print("   Confira as candidatas no KEGG antes de afirmar: via incompleta no")
    print("   KEGG e via com rota alternativa dao o mesmo numero baixo.")
    print("---- FIM ----")


if __name__ == "__main__":
    main()
