#!/usr/bin/env python3
"""
10_mge_adjacency.py -- genes escuros estao perto de elementos moveis? Com
controle de comprimento de contig.

O QUE ESTE SCRIPT CONSERTA. O script 08 mediu "fracao de genes a W genes ou
menos de um marcador de elemento movel" e comparou escuros com anotados. A
metrica satura: num contig de quinze genes, tudo esta a dez genes de tudo, e
genomas mais fragmentados dao valores altos por construcao. Os 84% e 74% que
aquele script reportou para alguns genomas sao quase certamente isso. Nenhuma
frase sobre adjacencia deve sair daqueles numeros.

O CONSERTO. Permutacao dentro do contig: as posicoes dos marcadores de elemento
movel ficam fixas, e os rotulos escuro/anotado sao embaralhados entre os demais
genes do MESMO contig. Isso preserva comprimento do contig, numero e posicao dos
marcadores e a proporcao de escuros daquele genoma; o unico grau de liberdade
que resta e a associacao espacial. O resultado e observado contra esperado, com
z da propria distribuicao de permutacao.

Contigs informativos: pelo menos um marcador, pelo menos 2W+2 genes, e pelo
menos um gene de cada classe. O script relata quanto do genoma entrou no teste.

Uso:
    python3 10_mge_adjacency.py <ko_list> <pasta_kofam> <todos.faa> <pasta_faa> \\
            <conjunto.tsv> <qualidade.tsv> <tips.tsv> <prefixo_saida> \\
            [--janelas 5,10,20] [--perm 500] [--min-compl 90] [--max-cont 5]
"""
import csv
import glob
import math
import os
import random
import re
import sys
from collections import defaultdict
from statistics import mean, pstdev

EXP = {"CAYRFU01", "JADMJV01", "QWHO01", "JAEXNA01"}
CON = {"Xenobium", "CAZQPM01", "JAFSXO01", "RGIG3641", "Bruticola"}
CATEGORIAS = [
    ("transposase", r"\btransposase\b|\bIS\d+\s+family|insertion sequence"),
    ("integrase",   r"\bintegrase\b"),
    ("recombinase", r"site-specific recombinase|\bresolvase\b|\brecombinase\b"),
    ("conjugation", r"\brelaxase\b|conjugal transfer|conjugative|\btra[A-Z]\b|"
                    r"type IV secretion.*conjug|mobilization protein"),
    ("phage",       r"\bphage\b|\bprophage\b|\bcapsid\b|\bterminase\b|"
                    r"\bportal protein\b|\bbaseplate\b"),
]

chave = lambda a: (a or "").strip().rstrip("\r").split("_", 1)[-1]
le = lambda c: [{k: (v or "").strip().rstrip("\r") for k, v in r.items()}
                for r in csv.DictReader(open(c, encoding="utf-8", errors="replace"),
                                        delimiter="\t")]
acc_em = lambda s: (lambda m: chave(m.group(0)) if m else None)(
    re.search(r"GC[AF]_\d+\.\d+", s))


def perto(v_mge, n, W):
    """Indices a W ou menos de algum marcador."""
    marc = sorted(v_mge)
    out = set()
    for m in marc:
        for i in range(max(0, m - W), min(n, m + W + 1)):
            out.add(i)
    return out


def main():
    argv = list(sys.argv[1:])
    janelas, nperm, min_compl, max_cont = [5, 10, 20], 500, 90.0, 5.0
    for flag in ("--janelas", "--perm", "--min-compl", "--max-cont"):
        if flag in argv:
            i = argv.index(flag); v = argv[i + 1]
            if flag == "--janelas":
                janelas = [int(x) for x in v.split(",")]
            elif flag == "--perm":
                nperm = int(v)
            elif flag == "--min-compl":
                min_compl = float(v)
            else:
                max_cont = float(v)
            argv = argv[:i] + argv[i + 2:]
    args = [a for a in argv if not a.startswith("--")]
    if len(args) < 8:
        sys.exit(__doc__)
    kolist, kofam_dir, faa_f, faa_dir, conj_f, qual_f, tips_f, prefixo = args[:8]

    ko_cat = {}
    for ln in open(kolist, encoding="utf-8", errors="replace"):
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

    com_ko, eh_mge = set(), set()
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
                    eh_mge.add(pid)

    contigs = defaultdict(list)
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
                contigs[(a, m.group(1))].append((int(m.group(2)), pid))
    for v in contigs.values():
        v.sort()
    print(f"   {len(contigs)} contigs, {len(sel)} genomas")

    rnd = random.Random(20261215)
    linhas = []
    for W in janelas:
        print(f"\n==== janela {W} genes ====")
        print(f"{'genero':11s} {'Mb':>5} {'ctg':>4} {'genes':>6} {'%gen':>5} "
              f"{'obs':>6} {'esp':>6} {'razao':>6} {'z':>7}")
        for k in sorted(sel, key=lambda x: -tam[x]):
            obs = esp_soma = 0
            usados = tot = 0
            amostras = [0] * nperm
            nctg = 0
            for (a, c), v in contigs.items():
                if a != k:
                    continue
                n = len(v)
                tot += n
                idx_mge = [i for i, (_, p) in enumerate(v) if p in eh_mge]
                if not idx_mge or n < 2 * W + 2:
                    continue
                outros = [i for i in range(n) if i not in set(idx_mge)]
                rot = [v[i][1] not in com_ko for i in outros]     # True = escuro
                if not any(rot) or all(rot):
                    continue
                nctg += 1
                usados += n
                viz = perto(idx_mge, n, W)
                marca = [i in viz for i in outros]
                obs += sum(1 for r_, m_ in zip(rot, marca) if r_ and m_)
                baralho = list(rot)
                for t in range(nperm):
                    rnd.shuffle(baralho)
                    amostras[t] += sum(1 for r_, m_ in zip(baralho, marca) if r_ and m_)
            if nctg == 0:
                print(f"{conj[k]['Genus'][:11]:11s} {tam[k]:5.2f}    0   "
                      f"(nenhum contig informativo)")
                continue
            mu, sd = mean(amostras), pstdev(amostras)
            z = (obs - mu) / sd if sd > 0 else 0.0
            print(f"{conj[k]['Genus'][:11]:11s} {tam[k]:5.2f} {nctg:4d} {usados:6d} "
                  f"{100*usados/max(tot,1):5.1f} {obs:6d} {mu:6.1f} "
                  f"{obs/mu if mu else 0:6.2f} {z:+7.2f}")
            linhas.append(dict(Accession=k, Genus=conj[k]["Genus"], Mb=round(tam[k], 2),
                               Window=W, Contigs=nctg, Genes_used=usados,
                               Pct_genome=round(100 * usados / max(tot, 1), 1),
                               Observed=obs, Expected=round(mu, 1),
                               Ratio=round(obs / mu, 3) if mu else "",
                               Z=round(z, 2)))

    with open(f"{prefixo}_adjacency.tsv", "w", newline="", encoding="utf-8") as out:
        w = csv.DictWriter(out, fieldnames=list(linhas[0]), delimiter="\t",
                           lineterminator="\n")
        w.writeheader(); w.writerows(linhas)
    print(f"\n>> escrito {prefixo}_adjacency.tsv")

    for W in janelas:
        sub = [L for L in linhas if L["Window"] == W]
        if not sub:
            continue
        zs = [L["Z"] for L in sub]
        pos = sum(1 for z in zs if z > 2)
        neg = sum(1 for z in zs if z < -2)
        print(f"   janela {W:2d}: n = {len(sub):2d} genomas, z mediano "
              f"{sorted(zs)[len(zs)//2]:+.2f}, {pos} com z > 2, {neg} com z < -2")
    print("\n   Razao acima de 1 com z acima de 2 e enriquecimento real de genes")
    print("   escuros na vizinhanca de elemento movel. Razao perto de 1 significa")
    print("   que o padrao do script 08 era comprimento de contig.")
    print("---- FIM ----")


if __name__ == "__main__":
    main()
