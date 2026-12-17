#!/usr/bin/env python3
"""
05_dark_genes.py -- o que sao os genes sem KO dos genomas grandes.

CONTEXTO. A fracao de CDS com KO atribuido cai de 0,45 em Bruticola para 0,28
em CAYRFU01, r = -0,97, e fragmentacao nao explica. Em CAYRFU01 isso e mais de
6.000 genes sem atribuicao. Este script pergunta tres coisas sobre eles, sem
anotacao nova, so com o agrupamento de ortologos da ordem que ja existe.

  1. AMBIENTE POR GENOMA. Tamanho contra a evidencia de habitat, genoma a
     genoma, porque a mediana de genero esconde variacao.

  2. LARGURA FILOGENETICA. Cada gene sem KO esta num agrupamento de ortologos.
     O agrupamento e exclusivo daquele genoma, restrito ao genero, ou atravessa
     a ordem? Gene escuro compartilhado pela ordem inteira e familia antiga que
     o KEGG nao cobre; gene escuro exclusivo de um genoma e aquisicao recente
     ou artefato de chamada de gene. As duas leituras levam a artigos
     diferentes, e a proporcao decide qual.

  3. ARRANJO. Genes sem KO estao agrupados ao longo do contig ou espalhados?
     Ilha aponta aquisicao em bloco; dispersao aponta expansao de familias in
     situ. O teste compara o comprimento das corridas de genes sem KO
     consecutivos com o esperado sob a mesma proporcao distribuida ao acaso,
     por permutacao dentro de cada contig.

Uso:
    python3 05_dark_genes.py <clu_cluster.tsv> <todos.faa> <pasta_kofam> \\
            <conjunto.tsv> <qualidade.tsv> <tips.tsv> <habitat_table.tsv> \\
            <prefixo_saida> [--min-compl 90] [--max-cont 5] [--perm 200]
"""
import csv
import os
import random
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
    min_compl, max_cont, nperm = 90.0, 5.0, 200
    for flag in ("--min-compl", "--max-cont", "--perm"):
        if flag in argv:
            i = argv.index(flag); v = float(argv[i + 1])
            if flag == "--min-compl":
                min_compl = v
            elif flag == "--max-cont":
                max_cont = v
            else:
                nperm = int(v)
            argv = argv[:i] + argv[i + 2:]
    args = [a for a in argv if not a.startswith("--")]
    if len(args) < 8:
        sys.exit(__doc__)
    clu_f, faa_f, kofam_dir, conj_f, qual_f, tips_f, hab_f, prefixo = args[:8]

    conj = {chave(r["Assembly accession"]): r for r in le(conj_f)}
    hab = {chave(r["Assembly accession"]): r for r in le(hab_f)}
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
    print(f">> {len(sel)} genomas no padrao de qualidade")

    # ---------- 1. ambiente por genoma ----------
    print("\n==== 1. tamanho e ambiente, genoma a genoma ====")
    linhas = sorted(((tam.get(k, float(conj[k].get("Genome size (Mb)") or 0)), k)
                     for k in sel), reverse=True)
    print(f"{'Mb':>6}  {'genero':12s} {'estado':11s} evidencia")
    for mb, k in linhas:
        h = hab.get(k, {})
        print(f"{mb:6.2f}  {conj[k]['Genus'][:12]:12s} "
              f"{h.get('Habitat state', '-')[:11]:11s} "
              f"{h.get('Evidence', '-')[:58]}")

    # ---------- proteinas, KO e agrupamento ----------
    print("\n>> lendo proteinas")
    prot_acc, prot_ord, nu = {}, {}, {}
    n_faa = 0
    for ln in open(faa_f, encoding="utf-8", errors="replace"):
        if not ln.startswith(">"):
            continue
        n_faa += 1
        pid = ln[1:].split()[0]
        a = acc_em(ln)
        if a is None:
            continue
        prot_acc[pid] = a
        bruto = pid
        i = bruto.find(a)
        if i >= 0:
            bruto = bruto[i + len(a):].lstrip("|_:.@#/ ")
        nu[(a, bruto)] = pid
        m = re.match(r"(.*)_(\d+)$", pid)
        if m:
            prot_ord[pid] = (m.group(1), int(m.group(2)))
    print(f"   {n_faa} cabecalhos, {len(prot_acc)} com acesso reconhecido")
    if not prot_acc:
        sys.exit("!! nenhum cabecalho traz GCA_/GCF_; o todos.faa nao foi "
                 "prefixado por genoma e este script nao consegue mapear")

    import glob
    arqs = sorted(glob.glob(os.path.join(kofam_dir, "*.tsv")))
    print(f"   {len(arqs)} arquivos em {kofam_dir}")
    if not arqs:
        sys.exit("!! nenhum .tsv na pasta de kofam")
    com_ko = set()
    nlin = casados = 0
    exemplos = []
    for arq in arqs:
        a = acc_em(os.path.basename(arq))
        if a is None:
            continue
        for ln in open(arq, encoding="utf-8", errors="replace"):
            if not ln.startswith("*"):
                continue
            p = ln.split()
            if len(p) < 3:
                continue
            gene, ko = p[1], p[2]
            nlin += 1
            pid = nu.get((a, gene))
            if pid:
                com_ko.add(pid); casados += 1
            elif len(exemplos) < 3:
                exemplos.append((os.path.basename(arq), a, gene))
    print(f"   {nlin} acertos significativos, {casados} casados com o todos.faa")
    if casados == 0:
        print("   exemplos de nome de gene que nao casaram:", exemplos)
        print("   exemplos de cabecalho do todos.faa:", list(nu)[:3])
        sys.exit("!! juncao vazia entre os detail-tsv e o todos.faa")
    kos = com_ko

    membros = defaultdict(list)
    for ln in open(clu_f, encoding="utf-8", errors="replace"):
        p = ln.rstrip("\n\r").split("\t")
        if len(p) >= 2:
            membros[p[0]].append(p[1])
    print(f"   {len(membros)} agrupamentos")

    # ---------- 2. largura filogenetica dos genes escuros ----------
    largura = {}
    for rep, ms in membros.items():
        gs = {conj[prot_acc[m]]["Genus"] for m in ms if m in prot_acc and prot_acc[m] in conj}
        accs = {prot_acc[m] for m in ms if m in prot_acc}
        largura[rep] = (len(accs), len(gs))
    de_quem = {}
    for rep, ms in membros.items():
        for m in ms:
            de_quem[m] = rep

    print("\n==== 2. genes sem KO, por largura do agrupamento ====")
    print(f"{'genero':12s} {'Mb':>5} {'prot':>6} {'sem KO':>7} {'%':>5} "
          f"| {'unico':>6} {'genero':>7} {'2+ gen':>7} {'ordem':>6}")
    saida = []
    for mb, k in linhas:
        ps = [p for p, a in prot_acc.items() if a == k]
        escuros = [p for p in ps if p not in kos]
        cls = defaultdict(int)
        for p in escuros:
            rep = de_quem.get(p)
            if rep is None:
                cls["unico"] += 1
                continue
            na, ng = largura[rep]
            cls["unico" if na == 1 else "genero" if ng == 1 else
                "ordem" if ng >= 5 else "2+ gen"] += 1
        tot = max(len(escuros), 1)
        print(f"{conj[k]['Genus'][:12]:12s} {mb:5.2f} {len(ps):6d} {len(escuros):7d} "
              f"{100*len(escuros)/max(len(ps),1):5.1f} | "
              f"{100*cls['unico']/tot:5.1f}% {100*cls['genero']/tot:6.1f}% "
              f"{100*cls['2+ gen']/tot:6.1f}% {100*cls['ordem']/tot:5.1f}%")
        saida.append(dict(Accession=k, Genus=conj[k]["Genus"], Mb=round(mb, 2),
                          Proteins=len(ps), No_KO=len(escuros),
                          Unique=cls["unico"], Genus_only=cls["genero"],
                          Two_plus_genera=cls["2+ gen"], Order_wide=cls["ordem"]))
    with open(f"{prefixo}_dark_breadth.tsv", "w", newline="", encoding="utf-8") as out:
        w = csv.DictWriter(out, fieldnames=list(saida[0]), delimiter="\t", lineterminator="\n")
        w.writeheader(); w.writerows(saida)
    print(f">> escrito {prefixo}_dark_breadth.tsv")

    # ---------- 3. arranjo ao longo do contig ----------
    print("\n==== 3. genes sem KO estao agrupados no contig? ====")
    print(f"{'genero':12s} {'Mb':>5} {'corrida med':>11} {'esperado':>9} {'razao':>6} "
          f"{'>=5 obs':>8} {'>=5 esp':>8}")
    rnd = random.Random(20261215)
    arranjo = []
    for mb, k in linhas:
        porc = defaultdict(list)
        for p, a in prot_acc.items():
            if a == k and p in prot_ord:
                c, i = prot_ord[p]
                porc[c].append((i, p not in kos))
        if not porc:
            continue
        def corridas(seqs):
            out = []
            for v in seqs:
                n = 0
                for escuro in v:
                    if escuro:
                        n += 1
                    elif n:
                        out.append(n); n = 0
                if n:
                    out.append(n)
            return out
        obs_seq = [[e for _, e in sorted(v)] for v in porc.values()]
        obs = corridas(obs_seq)
        if not obs:
            continue
        esp, esp5 = [], []
        for _ in range(nperm):
            emb = []
            for v in obs_seq:
                w = list(v); rnd.shuffle(w); emb.append(w)
            c = corridas(emb)
            esp.append(median(c) if c else 0)
            esp5.append(sum(1 for x in c if x >= 5))
        m_esp = median(esp)
        print(f"{conj[k]['Genus'][:12]:12s} {mb:5.2f} {median(obs):11.1f} "
              f"{m_esp:9.1f} {median(obs)/m_esp if m_esp else 0:6.2f} "
              f"{sum(1 for x in obs if x >= 5):8d} {median(esp5):8.1f}")
        arranjo.append(dict(Accession=k, Genus=conj[k]["Genus"], Mb=round(mb, 2),
                            Median_run=median(obs), Expected_run=round(m_esp, 2),
                            Runs_ge5=sum(1 for x in obs if x >= 5),
                            Expected_runs_ge5=round(median(esp5), 1)))
    if arranjo:
        with open(f"{prefixo}_dark_runs.tsv", "w", newline="", encoding="utf-8") as out:
            w = csv.DictWriter(out, fieldnames=list(arranjo[0]), delimiter="\t",
                               lineterminator="\n")
            w.writeheader(); w.writerows(arranjo)
        print(f">> escrito {prefixo}_dark_runs.tsv")
    print("\n   Razao acima de 1 e corridas longas em excesso: genes escuros em bloco.")
    print("   Razao perto de 1: dispersos, compativel com expansao de familias in situ.")
    print("---- FIM ----")


if __name__ == "__main__":
    main()
