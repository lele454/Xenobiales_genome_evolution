#!/usr/bin/env python3
"""
07_dark_signal.py -- quao escuros sao os genes escuros, e como estao arranjados
em familias.

DUAS PERGUNTAS, ambas respondidas com arquivos que ja existem.

1. SINAL ABAIXO DO LIMIAR. "Sem KO" quer dizer que nenhum acerto passou o
   limiar do KOfam, nao que nao haja acerto. Os detail-tsv guardam tambem os
   acertos que ficaram abaixo. Um gene cujo melhor acerto chega a 80% do
   limiar e membro divergente de familia conhecida; um sem acerto nenhum e
   escuro de verdade. A diferenca entre as duas leituras e grande: a primeira
   e lacuna de limiar, a segunda e espaco genico desconhecido.

2. PARALOGIA. Se os genomas grandes expandem por duplicacao in situ, os genes
   escuros deles devem estar em familias maiores DENTRO do proprio genoma. Se
   estiverem em familias de copia unica, a expansao e aquisicao de genes
   distintos. O agrupamento da ordem ja tem a resposta: quantos membros de
   cada grupo vem do mesmo genoma.

Uso:
    python3 07_dark_signal.py <todos.faa> <clu_cluster.tsv> <pasta_kofam> \\
            <conjunto.tsv> <qualidade.tsv> <tips.tsv> <prefixo_saida> \\
            [--min-compl 90] [--max-cont 5]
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

chave = lambda a: (a or "").strip().rstrip("\r").split("_", 1)[-1]
le = lambda c: [{k: (v or "").strip().rstrip("\r") for k, v in r.items()}
                for r in csv.DictReader(open(c, encoding="utf-8", errors="replace"),
                                        delimiter="\t")]
acc_em = lambda s: (lambda m: chave(m.group(0)) if m else None)(
    re.search(r"GC[AF]_\d+\.\d+", s))


def main():
    argv = list(sys.argv[1:])
    min_compl, max_cont = 90.0, 5.0
    for flag in ("--min-compl", "--max-cont"):
        if flag in argv:
            i = argv.index(flag)
            if flag == "--min-compl":
                min_compl = float(argv[i + 1])
            else:
                max_cont = float(argv[i + 1])
            argv = argv[:i] + argv[i + 2:]
    args = [a for a in argv if not a.startswith("--")]
    if len(args) < 7:
        sys.exit(__doc__)
    faa_f, clu_f, kofam_dir, conj_f, qual_f, tips_f, prefixo = args[:7]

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
           and qual[k][0] >= min_compl and qual[k][1] <= max_cont}
    print(f">> {len(sel)} genomas no padrao")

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
    print(f"   {len(acc_de)} proteinas")

    # ---- melhor razao score/limiar por proteina, marcada ou nao ----
    com_ko, razao = set(), {}
    sem_linha = 0
    for arq in sorted(glob.glob(os.path.join(kofam_dir, "*.tsv"))):
        a = acc_em(os.path.basename(arq))
        if a is None or a not in sel:
            continue
        for ln in open(arq, encoding="utf-8", errors="replace"):
            if ln.startswith("#") or not ln.strip():
                continue
            marcado = ln.startswith("*")
            p = (ln[1:] if marcado else ln).split()
            if len(p) < 4:
                continue
            gene, ko, thr, sc = p[0], p[1], p[2], p[3]
            pid = nu.get((a, gene))
            if pid is None:
                sem_linha += 1
                continue
            if marcado:
                com_ko.add(pid)
            try:
                t, s = float(thr), float(sc)
            except ValueError:
                continue
            if t > 0:
                razao[pid] = max(razao.get(pid, 0.0), s / t)
    print(f"   {len(com_ko)} proteinas acima do limiar, "
          f"{len(razao)} com algum acerto, {sem_linha} linhas sem casar")

    tam_clu, de_quem = {}, {}
    for ln in open(clu_f, encoding="utf-8", errors="replace"):
        p = ln.rstrip("\n\r").split("\t")
        if len(p) >= 2:
            de_quem[p[1]] = p[0]
            tam_clu[p[0]] = tam_clu.get(p[0], 0) + 1

    # paralogos por genoma dentro de cada grupo
    no_genoma = defaultdict(lambda: defaultdict(int))
    for p, rep in de_quem.items():
        a = acc_de.get(p)
        if a:
            no_genoma[rep][a] += 1

    print("\n==== 1. sinal abaixo do limiar, entre os genes sem KO ====")
    print(f"{'genero':11s} {'Mb':>5} {'sem KO':>7} | {'nenhum':>7} {'<50%':>6} "
          f"{'50-80%':>7} {'80-100%':>8} | {'razao med':>9}")
    linhas = []
    for k in sorted(sel, key=lambda x: -tam.get(x, 0)):
        ps = [p for p, a in acc_de.items() if a == k]
        escuros = [p for p in ps if p not in com_ko]
        if not escuros:
            continue
        faixa = defaultdict(int)
        rs = []
        for p in escuros:
            r = razao.get(p)
            if r is None:
                faixa["nenhum"] += 1
            else:
                rs.append(r)
                faixa["<50" if r < 0.5 else "50-80" if r < 0.8 else "80-100"] += 1
        n = len(escuros)
        print(f"{conj[k]['Genus'][:11]:11s} {tam.get(k,0):5.2f} {n:7d} | "
              f"{100*faixa['nenhum']/n:6.1f}% {100*faixa['<50']/n:5.1f}% "
              f"{100*faixa['50-80']/n:6.1f}% {100*faixa['80-100']/n:7.1f}% | "
              f"{median(rs) if rs else 0:9.2f}")
        linhas.append(dict(Accession=k, Genus=conj[k]["Genus"], Mb=round(tam.get(k, 0), 2),
                           No_KO=n, No_hit=faixa["nenhum"], Hit_lt50=faixa["<50"],
                           Hit_50_80=faixa["50-80"], Hit_80_100=faixa["80-100"],
                           Median_ratio=round(median(rs), 3) if rs else ""))

    print("\n==== 2. tamanho da familia dentro do proprio genoma ====")
    print(f"{'genero':11s} {'Mb':>5} | {'anot: med':>9} {'>=2':>6} {'>=5':>6} "
          f"{'max':>4} | {'escuro: med':>11} {'>=2':>6} {'>=5':>6} {'max':>4}")
    for L in linhas:
        k = L["Accession"]
        ps = [p for p, a in acc_de.items() if a == k]
        res = {}
        for nome, lst in (("anot", [p for p in ps if p in com_ko]),
                          ("escuro", [p for p in ps if p not in com_ko])):
            fam = [no_genoma[de_quem[p]][k] if p in de_quem else 1 for p in lst]
            if not fam:
                res[nome] = (0, 0, 0, 0)
                continue
            res[nome] = (median(fam),
                         100 * sum(1 for x in fam if x >= 2) / len(fam),
                         100 * sum(1 for x in fam if x >= 5) / len(fam),
                         max(fam))
            L[f"{nome} median family"] = median(fam)
            L[f"{nome} pct>=2"] = round(res[nome][1], 1)
            L[f"{nome} pct>=5"] = round(res[nome][2], 1)
            L[f"{nome} max family"] = max(fam)
        a_, e_ = res["anot"], res["escuro"]
        print(f"{L['Genus'][:11]:11s} {L['Mb']:5.2f} | {a_[0]:9.1f} {a_[1]:5.1f}% "
              f"{a_[2]:5.1f}% {a_[3]:4d} | {e_[0]:11.1f} {e_[1]:5.1f}% "
              f"{e_[2]:5.1f}% {e_[3]:4d}")

    def ajusta(par):
        xs = [math.log10(x) for x, _ in par]; ys = [y for _, y in par]
        n = len(xs); mx = sum(xs)/n; my = sum(ys)/n
        sxx = sum((x-mx)**2 for x in xs); syy = sum((y-my)**2 for y in ys)
        sxy = sum((x-mx)*(y-my) for x, y in zip(xs, ys))
        return sxy/sxx, (sxy/math.sqrt(sxx*syy) if sxx and syy else 0), n
    for nome, campo in (("escuros sem acerto nenhum   ",
                         lambda L: L["No_hit"]/max(L["No_KO"], 1)),
                        ("escuros em familia >=2      ",
                         lambda L: L.get("escuro pct>=2", 0)/100),
                        ("anotados em familia >=2     ",
                         lambda L: L.get("anot pct>=2", 0)/100)):
        par = [(L["Mb"], campo(L)) for L in linhas if L["Mb"]]
        b, r, n = ajusta(par)
        print(f"\n   {nome} contra tamanho: inclinacao {b:+.3f}/decada, r = {r:+.3f}")

    campos = sorted({c for L in linhas for c in L}, key=lambda c: (c != "Accession", c))
    with open(f"{prefixo}_dark_signal.tsv", "w", newline="", encoding="utf-8") as out:
        w = csv.DictWriter(out, fieldnames=campos, delimiter="\t",
                           lineterminator="\n", restval="")
        w.writeheader(); w.writerows(linhas)
    print(f"\n>> escrito {prefixo}_dark_signal.tsv")
    print("---- FIM ----")


if __name__ == "__main__":
    main()
