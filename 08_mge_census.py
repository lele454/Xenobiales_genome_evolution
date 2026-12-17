#!/usr/bin/env python3
"""
08_mge_census.py -- elementos moveis na ordem, e sua relacao com os genes
escuros.

A HIPOTESE: ambiente poluido favorece conjugacao, transposicao e infeccao, e o
genoma grande seria o resultado disso. Tres coisas ja pesam contra -- GC3 dos
escuros igual ao dos anotados, dispersao compativel com o acaso, e ausencia de
familias parologas. Faltam duas, e sao estas.

1. CENSO. Conta, por genoma, os marcadores de elemento movel: transposase,
   integrase, recombinase de sitio especifico, relaxase e maquinaria de
   conjugacao, genes estruturais de fago, e sistemas de defesa (restricao-
   modificacao, CRISPR, toxina-antitoxina), que sobem quando a pressao de DNA
   exogeno sobe. Se elemento movel explicasse a expansao, essas contagens
   deveriam escalar com o tamanho mais rapido que o genoma.

2. ADJACENCIA. Para cada gene escuro, a distancia em genes ate o marcador de
   elemento movel mais proximo no mesmo contig, comparada com a mesma
   distancia para os genes anotados. Insercao mediada por transposon deixa o
   gene inserido perto do elemento; se escuros e anotados estiverem
   igualmente distantes, nao ha associacao.

NENHUM NUMERO DE KO ESCRITO A MAO: cada categoria e uma expressao sobre a
definicao do KO no ko_list, e o script imprime o que capturou antes de contar.

Uso:
    python3 08_mge_census.py <ko_list> <pasta_kofam> <todos.faa> \\
            <pasta_faa> <conjunto.tsv> <qualidade.tsv> <tips.tsv> \\
            <prefixo_saida> [--min-compl 90] [--max-cont 5] [--janela 10]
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
    ("phage",         r"\bphage\b|\bprophage\b|\bcapsid\b|\btail (?:fib|shaft|tape)|"
                      r"\bterminase\b|\bportal protein\b|\bbaseplate\b"),
    ("restriction",   r"restriction enzyme|restriction endonuclease|"
                      r"\bmodification methylase\b|type I[IVS]* restriction"),
    ("CRISPR",        r"\bCRISPR\b|\bcas\d\b|CRISPR-associated"),
    ("toxin-antitoxin", r"toxin-antitoxin|\bantitoxin\b"),
]

chave = lambda a: (a or "").strip().rstrip("\r").split("_", 1)[-1]
le = lambda c: [{k: (v or "").strip().rstrip("\r") for k, v in r.items()}
                for r in csv.DictReader(open(c, encoding="utf-8", errors="replace"),
                                        delimiter="\t")]
acc_em = lambda s: (lambda m: chave(m.group(0)) if m else None)(
    re.search(r"GC[AF]_\d+\.\d+", s))


def ajusta(par):
    xs = [math.log10(x) for x, _ in par if x > 0]
    ys = [math.log10(max(y, 0.5)) for x, y in par if x > 0]
    n = len(xs)
    mx, my = sum(xs) / n, sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs); syy = sum((y - my) ** 2 for y in ys)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    if sxx == 0 or syy == 0:
        return 0.0, 0.0, n
    return sxy / sxx, sxy / math.sqrt(sxx * syy), n


def main():
    argv = list(sys.argv[1:])
    min_compl, max_cont, janela = 90.0, 5.0, 10
    for flag in ("--min-compl", "--max-cont", "--janela"):
        if flag in argv:
            i = argv.index(flag); v = float(argv[i + 1])
            if flag == "--min-compl":
                min_compl = v
            elif flag == "--max-cont":
                max_cont = v
            else:
                janela = int(v)
            argv = argv[:i] + argv[i + 2:]
    args = [a for a in argv if not a.startswith("--")]
    if len(args) < 8:
        sys.exit(__doc__)
    kolist, kofam_dir, faa_f, faa_dir, conj_f, qual_f, tips_f, prefixo = args[:8]

    # ---- KOs de cada categoria, pela definicao ----
    ko_cat = {}
    capturados = defaultdict(list)
    with open(kolist, encoding="utf-8", errors="replace") as fh:
        cab = fh.readline()
        for ln in fh:
            p = ln.rstrip("\n\r").split("\t")
            if len(p) < 2:
                continue
            ko, defi = p[0].strip(), p[-1]
            for nome, pad in CATEGORIAS:
                if re.search(pad, defi, re.I):
                    ko_cat.setdefault(ko, nome)
                    capturados[nome].append(f"{ko} {defi[:54]}")
                    break
    print(">> KOs capturados por categoria")
    for nome, _ in CATEGORIAS:
        v = capturados[nome]
        print(f"   {nome:17s} {len(v):4d}   ex.: {v[0] if v else '-'}")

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
    print(f"\n>> {len(sel)} genomas")

    acc_de, nu = {}, {}
    for ln in open(faa_f, encoding="utf-8", errors="replace"):
        if not ln.startswith(">"):
            continue
        pid = ln[1:].split()[0]
        a = acc_em(ln)
        acc_de[pid] = a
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

    # ---- ordem dos genes no contig ----
    ordem = defaultdict(list)
    for arq in sorted(glob.glob(os.path.join(faa_dir, "*.faa"))):
        a = acc_em(os.path.basename(arq))
        if a is None or a not in sel:
            continue
        for ln in open(arq, encoding="utf-8", errors="replace"):
            if not ln.startswith(">"):
                continue
            gene = ln[1:].split()[0]
            pid = nu.get((a, gene))
            m = re.match(r"(.*)_(\d+)$", gene)
            if pid and m:
                ordem[(a, m.group(1))].append((int(m.group(2)), pid))
    for v in ordem.values():
        v.sort()
    print(f"   {len(ordem)} contigs com ordem de genes")

    print("\n==== 1. censo de elementos moveis e defesa (KOs distintos) ====")
    nomes = [n for n, _ in CATEGORIAS]
    print(f"{'genero':11s} {'Mb':>5} " + " ".join(f"{n[:9]:>9}" for n in nomes) + f" {'MGE/Mb':>7}")
    linhas = []
    for k in sorted(sel, key=lambda x: -tam[x]):
        ps = [p for p, a in acc_de.items() if a == k]
        cont = defaultdict(int)
        for p in ps:
            c = cat_de.get(p)
            if c:
                cont[c] += 1
        mge = sum(cont[n] for n in ("transposase", "integrase", "recombinase",
                                    "conjugation", "phage"))
        print(f"{conj[k]['Genus'][:11]:11s} {tam[k]:5.2f} "
              + " ".join(f"{cont[n]:9d}" for n in nomes)
              + f" {mge/tam[k]:7.1f}")
        L = dict(Accession=k, Genus=conj[k]["Genus"], Mb=round(tam[k], 2),
                 MGE_total=mge, MGE_per_Mb=round(mge / tam[k], 2))
        L.update({n: cont[n] for n in nomes})
        linhas.append(L)

    print("\n   escala com o tamanho (log-log; expoente 1 = acompanha o genoma):")
    for n in nomes + ["MGE_total"]:
        b, r, nn = ajusta([(L["Mb"], L[n]) for L in linhas])
        print(f"      {n:17s} expoente {b:+.2f}   r = {r:+.2f}")

    print(f"\n==== 2. distancia ate o elemento movel mais proximo "
          f"(janela {janela} genes) ====")
    print(f"{'genero':11s} {'Mb':>5} {'anot <j':>8} {'escuro <j':>10} "
          f"{'anot med':>9} {'escuro med':>11}")
    MGE = {"transposase", "integrase", "recombinase", "conjugation", "phage"}
    for L in linhas:
        k = L["Accession"]
        perto = {"anot": [], "escuro": []}
        for (a, c), v in ordem.items():
            if a != k:
                continue
            idx_mge = [i for i, (_, p) in enumerate(v) if cat_de.get(p) in MGE]
            if not idx_mge:
                continue
            for i, (_, p) in enumerate(v):
                if cat_de.get(p) in MGE:
                    continue
                d = min(abs(i - j) for j in idx_mge)
                perto["anot" if p in com_ko else "escuro"].append(d)
        if not perto["anot"] or not perto["escuro"]:
            print(f"{L['Genus'][:11]:11s} {L['Mb']:5.2f}   (sem elemento movel "
                  f"em contig com genes)")
            continue
        fa = 100 * sum(1 for d in perto["anot"] if d <= janela) / len(perto["anot"])
        fe = 100 * sum(1 for d in perto["escuro"] if d <= janela) / len(perto["escuro"])
        L["pct annotated near MGE"] = round(fa, 1)
        L["pct dark near MGE"] = round(fe, 1)
        print(f"{L['Genus'][:11]:11s} {L['Mb']:5.2f} {fa:7.1f}% {fe:9.1f}% "
              f"{median(perto['anot']):9.0f} {median(perto['escuro']):11.0f}")

    campos = sorted({c for L in linhas for c in L}, key=lambda c: (c != "Accession", c))
    with open(f"{prefixo}_mge.tsv", "w", newline="", encoding="utf-8") as out:
        w = csv.DictWriter(out, fieldnames=campos, delimiter="\t",
                           lineterminator="\n", restval="")
        w.writeheader(); w.writerows(linhas)
    print(f"\n>> escrito {prefixo}_mge.tsv")
    print("\n   Expoente acima de 1 em transposase ou fago seria elemento movel")
    print("   acompanhando a expansao. Escuros mais perto de MGE que os anotados")
    print("   seria insercao mediada por transposon. Sem nenhum dos dois, a")
    print("   hipotese de elemento movel nao explica o espaco escuro.")
    print("---- FIM ----")


if __name__ == "__main__":
    main()
