#!/usr/bin/env python3
"""
09_ice_regions.py -- quanto da expansao cabe em regioes candidatas a elemento
integrativo.

O 08 mostrou associacao: maquinaria de conjugacao e integrase escalam acima do
genoma, e genes escuros ficam mais perto de elementos moveis que os anotados.
Associacao nao diz quanto. Este script delimita as regioes e mede.

COMO A REGIAO E DEFINIDA. Marcadores de elemento movel no mesmo contig que
estejam a no maximo W genes um do outro formam um agrupamento (ligacao
simples). O agrupamento vira regiao candidata se tiver pelo menos dois
marcadores E pelo menos um de integrase, recombinase ou conjugacao -- uma
transposase isolada e uma insercao, nao um elemento integrativo. A regiao se
estende W genes para cada lado, ate o fim do contig.

O QUE DECIDE. Se as regioes concentrarem os genes escuros e, retirando-as, a
queda da fracao anotavel com o tamanho sumir, a expansao e explicada por
elemento integrativo. Se a queda persistir quase igual, as regioes sao rastro
de um mecanismo que entregou uma minoria dos genes.

Uso:
    python3 09_ice_regions.py <ko_list> <pasta_kofam> <todos.faa> <pasta_faa> \\
            <conjunto.tsv> <qualidade.tsv> <tips.tsv> <prefixo_saida> \\
            [--janela 10] [--min-compl 90] [--max-cont 5]
"""
import csv
import glob
import math
import os
import re
import sys
from collections import defaultdict
from statistics import median

EXP = {"CAYRFU01", "JADMJV01", "QWHO01", "JAEXNA01"}
CON = {"Xenobium", "CAZQPM01", "JAFSXO01", "RGIG3641", "Bruticola"}
CATEGORIAS = [
    ("transposase",   r"\btransposase\b|\bIS\d+\s+family|insertion sequence"),
    ("integrase",     r"\bintegrase\b"),
    ("recombinase",   r"site-specific recombinase|\bresolvase\b|\brecombinase\b"),
    ("conjugation",   r"\brelaxase\b|conjugal transfer|conjugative|\btra[A-Z]\b|"
                      r"type IV secretion.*conjug|mobilization protein"),
    ("phage",         r"\bphage\b|\bprophage\b|\bcapsid\b|\bterminase\b|"
                      r"\bportal protein\b|\bbaseplate\b"),
]
NUCLEO = {"integrase", "recombinase", "conjugation", "phage"}

chave = lambda a: (a or "").strip().rstrip("\r").split("_", 1)[-1]
le = lambda c: [{k: (v or "").strip().rstrip("\r") for k, v in r.items()}
                for r in csv.DictReader(open(c, encoding="utf-8", errors="replace"),
                                        delimiter="\t")]
acc_em = lambda s: (lambda m: chave(m.group(0)) if m else None)(
    re.search(r"GC[AF]_\d+\.\d+", s))


def ajusta(par):
    xs = [math.log10(x) for x, _ in par]; ys = [y for _, y in par]
    n = len(xs); mx = sum(xs) / n; my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs); syy = sum((y - my) ** 2 for y in ys)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    if sxx == 0 or syy == 0:
        return 0.0, 0.0, n
    return sxy / sxx, sxy / math.sqrt(sxx * syy), n


def main():
    argv = list(sys.argv[1:])
    W, min_compl, max_cont = 10, 90.0, 5.0
    for flag in ("--janela", "--min-compl", "--max-cont"):
        if flag in argv:
            i = argv.index(flag); v = float(argv[i + 1])
            if flag == "--janela":
                W = int(v)
            elif flag == "--min-compl":
                min_compl = v
            else:
                max_cont = v
            argv = argv[:i] + argv[i + 2:]
    args = [a for a in argv if not a.startswith("--")]
    if len(args) < 8:
        sys.exit(__doc__)
    kolist, kofam_dir, faa_f, faa_dir, conj_f, qual_f, tips_f, prefixo = args[:8]

    ko_cat = {}
    with open(kolist, encoding="utf-8", errors="replace") as fh:
        fh.readline()
        for ln in fh:
            p = ln.rstrip("\n\r").split("\t")
            if len(p) < 2:
                continue
            for nome, pad in CATEGORIAS:
                if re.search(pad, p[-1], re.I):
                    ko_cat.setdefault(p[0].strip(), nome)
                    break
    print(f">> {len(ko_cat)} KOs de elemento movel")

    conj = {chave(r["Assembly accession"]): r for r in le(conj_f)}
    qual = {}
    for ln in open(qual_f, encoding="utf-8", errors="replace"):
        p = ln.rstrip("\n\r").split("\t")
        if len(p) >= 3:
            try:
                qual[chave(p[0])] = (float(p[1]), float(p[2]))
            except ValueError:
                pass
    tam = {}
    for r in le(tips_f):
        c = next((c for c in r if "corrected size" in c.lower()), None)
        if c and r.get("Assembly accession"):
            try:
                tam[chave(r["Assembly accession"])] = float(r[c])
            except ValueError:
                pass
    sel = {k for k, r in conj.items()
           if r.get("Genus", "").strip() in EXP | CON and k in qual
           and qual[k][0] >= min_compl and qual[k][1] <= max_cont and k in tam}

    nu = {}
    for ln in open(faa_f, encoding="utf-8", errors="replace"):
        if not ln.startswith(">"):
            continue
        pid = ln[1:].split()[0]
        a = acc_em(ln)
        if a:
            b = pid
            i = b.find(a)
            if i >= 0:
                b = b[i + len(a):].lstrip("|_:.@#/ ")
            nu[(a, b)] = pid

    com_ko, cat_de = set(), {}
    for arq in sorted(glob.glob(os.path.join(kofam_dir, "*.tsv"))):
        a = acc_em(os.path.basename(arq))
        if a is None or a not in sel:
            continue
        for ln in open(arq, encoding="utf-8", errors="replace"):
            if not ln.startswith("*"):
                continue
            p = ln[1:].split()
            if len(p) < 2:
                continue
            pid = nu.get((a, p[0]))
            if pid:
                com_ko.add(pid)
                if p[1] in ko_cat:
                    cat_de[pid] = ko_cat[p[1]]

    genes = defaultdict(list)       # (acc, contig) -> [(idx, pid, ini, fim)]
    for arq in sorted(glob.glob(os.path.join(faa_dir, "*.faa"))):
        a = acc_em(os.path.basename(arq))
        if a is None or a not in sel:
            continue
        for ln in open(arq, encoding="utf-8", errors="replace"):
            if not ln.startswith(">"):
                continue
            campos = ln[1:].split("#")
            gene = campos[0].split()[0]
            pid = nu.get((a, gene))
            m = re.match(r"(.*)_(\d+)$", gene)
            if not pid or not m or len(campos) < 3:
                continue
            try:
                genes[(a, m.group(1))].append((int(m.group(2)), pid,
                                               int(campos[1]), int(campos[2])))
            except ValueError:
                pass
    for v in genes.values():
        v.sort()
    print(f"   {len(genes)} contigs, {len(sel)} genomas\n")

    print(f"==== regioes candidatas (janela {W} genes) ====")
    print(f"{'genero':11s} {'Mb':>5} {'reg':>4} {'kb':>6} {'%gen':>5} "
          f"{'%escuros':>8} {'enriq':>6} {'anot dentro':>11} {'anot fora':>9}")
    linhas = []
    for k in sorted(sel, key=lambda x: -tam[x]):
        dentro = set()
        nreg = 0
        kb = 0.0
        for (a, c), v in genes.items():
            if a != k:
                continue
            marc = [(i, cat_de[p]) for i, (_, p, _, _) in enumerate(v)
                    if cat_de.get(p)]
            if len(marc) < 2:
                continue
            grupo = [marc[0]]
            for m in marc[1:]:
                if m[0] - grupo[-1][0] <= W:
                    grupo.append(m)
                else:
                    if len(grupo) >= 2 and any(c2 in NUCLEO for _, c2 in grupo):
                        nreg += 1
                        a0, a1 = max(0, grupo[0][0] - W), min(len(v) - 1, grupo[-1][0] + W)
                        kb += (v[a1][3] - v[a0][2]) / 1000.0
                        dentro.update(p for _, p, _, _ in v[a0:a1 + 1])
                    grupo = [m]
            if len(grupo) >= 2 and any(c2 in NUCLEO for _, c2 in grupo):
                nreg += 1
                a0, a1 = max(0, grupo[0][0] - W), min(len(v) - 1, grupo[-1][0] + W)
                kb += (v[a1][3] - v[a0][2]) / 1000.0
                dentro.update(p for _, p, _, _ in v[a0:a1 + 1])
        todos = [p for (a, c), v in genes.items() if a == k for _, p, _, _ in v]
        escuros = [p for p in todos if p not in com_ko]
        if not todos:
            continue
        pg = 100 * len(dentro) / len(todos)
        pe = 100 * sum(1 for p in escuros if p in dentro) / max(len(escuros), 1)
        a_dentro = [p for p in dentro if p in com_ko]
        fora = [p for p in todos if p not in dentro]
        fa_in = len(a_dentro) / max(len(dentro), 1)
        fa_out = sum(1 for p in fora if p in com_ko) / max(len(fora), 1)
        print(f"{conj[k]['Genus'][:11]:11s} {tam[k]:5.2f} {nreg:4d} {kb:6.0f} "
              f"{pg:5.1f} {pe:8.1f} {pe/pg if pg else 0:6.2f} "
              f"{fa_in:11.3f} {fa_out:9.3f}")
        linhas.append(dict(Accession=k, Genus=conj[k]["Genus"], Mb=round(tam[k], 2),
                           Regions=nreg, Region_kb=round(kb, 1),
                           Pct_genes_in=round(pg, 2), Pct_dark_in=round(pe, 2),
                           Enrichment=round(pe / pg, 2) if pg else "",
                           Annotatable_in=round(fa_in, 3),
                           Annotatable_out=round(fa_out, 3),
                           Genes=len(todos), Dark=len(escuros)))

    print("\n==== a queda da fracao anotavel sobrevive a retirada das regioes? ====")
    for nome, f in (("todos os genes        ", lambda L: (L["Genes"] - L["Dark"]) / L["Genes"]),
                    ("fora das regioes      ", lambda L: L["Annotatable_out"])):
        b, r, n = ajusta([(L["Mb"], f(L)) for L in linhas])
        print(f"   {nome} inclinacao {b:+.3f}/decada   r = {r:+.3f}   n = {n}")
    b, r, n = ajusta([(L["Mb"], L["Pct_dark_in"] / 100) for L in linhas])
    print(f"   escuros dentro de regiao  inclinacao {b:+.3f}/decada   r = {r:+.3f}")
    tot_in = sum(L["Pct_dark_in"] / 100 * L["Dark"] for L in linhas)
    tot = sum(L["Dark"] for L in linhas)
    print(f"\n   no conjunto todo, {100*tot_in/tot:.1f}% dos genes escuros caem "
          f"em regiao candidata")

    with open(f"{prefixo}_ice.tsv", "w", newline="", encoding="utf-8") as out:
        w = csv.DictWriter(out, fieldnames=list(linhas[0]), delimiter="\t",
                           lineterminator="\n")
        w.writeheader(); w.writerows(linhas)
    print(f">> escrito {prefixo}_ice.tsv")
    print("---- FIM ----")


if __name__ == "__main__":
    main()
