#!/usr/bin/env python3
"""
06_dark_genes_real.py -- os genes sem KO sao genes, ou sobrechamada do Prodigal?

A OBJECAO. Em CAYRFU01, 73,7% das proteinas nao recebem KO, e a maioria e
restrita a linhagem e dispersa pelo cromossomo. E exatamente o que uma
chamada de gene generosa produziria: ORF espuria e curta, nao tem homologo e
nao tem o uso de codons do genoma. Sem este teste, o achado central do projeto
nao se sustenta.

TRES CLASSES, comparadas dentro de cada genoma:
    anotado          proteina com KO acima do limiar
    escuro, com homologo   sem KO, mas agrupa com proteina de outro genoma
    escuro, singleton      sem KO e sozinha no seu agrupamento

TRES TESTES:
  1. COMPRIMENTO. ORF espuria e curta. Medianas e fracao abaixo de 100 aa.
  2. COMPOSICAO DE AMINOACIDOS. Correlacao do vetor de frequencia de cada
     classe contra o dos anotados do mesmo genoma. ORF espuria tende a
     composicao destoante, puxada pelo GC do genoma e nao pela proteina.
  3. GC3, opcional com --fna. E o teste forte em genoma rico em GC: gene real
     tem terceira posicao de codon destoante do GC do contig; ORF espuria
     acompanha o fundo. Usa as coordenadas do Prodigal no cabecalho.

Uso:
    python3 06_dark_genes_real.py <todos.faa> <clu_cluster.tsv> <pasta_kofam> \\
            <conjunto.tsv> <qualidade.tsv> <tips.tsv> <prefixo_saida> \\
            [--fna <pasta_fna>] [--faa-dir <pasta_faa>] [--amostra 400] [--min-compl 90] [--max-cont 5]
"""
import csv
import glob
import math
import os
import random
import re
import sys
from collections import defaultdict
from statistics import median

EXP = {"CAYRFU01", "JADMJV01", "QWHO01", "JAEXNA01"}
CON = {"Xenobium", "CAZQPM01", "JAFSXO01", "RGIG3641", "Bruticola"}
AA = "ACDEFGHIKLMNPQRSTVWY"

chave = lambda a: (a or "").strip().rstrip("\r").split("_", 1)[-1]
le = lambda c: [{k: (v or "").strip().rstrip("\r") for k, v in r.items()}
                for r in csv.DictReader(open(c, encoding="utf-8", errors="replace"),
                                        delimiter="\t")]
acc_em = lambda s: (lambda m: chave(m.group(0)) if m else None)(
    re.search(r"GC[AF]_\d+\.\d+", s))


def pearson(a, b):
    n = len(a)
    ma, mb = sum(a) / n, sum(b) / n
    sa = sum((x - ma) ** 2 for x in a); sb = sum((y - mb) ** 2 for y in b)
    if sa == 0 or sb == 0:
        return 0.0
    return sum((x - ma) * (y - mb) for x, y in zip(a, b)) / math.sqrt(sa * sb)


def main():
    argv = list(sys.argv[1:])
    fna_dir, faa_dir, amostra, min_compl, max_cont = None, None, 400, 90.0, 5.0
    for flag in ("--fna", "--faa-dir", "--amostra", "--min-compl", "--max-cont"):
        if flag in argv:
            i = argv.index(flag); v = argv[i + 1]
            if flag == "--fna":
                fna_dir = v
            elif flag == "--faa-dir":
                faa_dir = v
            elif flag == "--amostra":
                amostra = int(v)
            elif flag == "--min-compl":
                min_compl = float(v)
            else:
                max_cont = float(v)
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

    # ---- proteinas: sequencia, acesso, id sem prefixo, coordenadas ----
    print(">> lendo proteinas")
    seq, acc_de, nu, coord = {}, {}, {}, {}
    pid = None
    buf = []
    def fecha():
        if pid is not None:
            seq[pid] = "".join(buf)
    for ln in open(faa_f, encoding="utf-8", errors="replace"):
        if ln.startswith(">"):
            fecha(); buf = []
            cab = ln[1:].rstrip("\n")
            pid = cab.split()[0]
            a = acc_em(cab)
            acc_de[pid] = a
            if a:
                bruto = pid
                i = bruto.find(a)
                if i >= 0:
                    bruto = bruto[i + len(a):].lstrip("|_:.@#/ ")
                nu[(a, bruto)] = pid
                m = re.match(r"(.*)_(\d+)$", bruto)
                if m:
                    partes = cab.split("#")
                    if len(partes) >= 4:
                        try:
                            coord[pid] = (m.group(1), int(partes[1]), int(partes[2]),
                                          int(partes[3]))
                        except ValueError:
                            pass
        else:
            buf.append(ln.strip())
    fecha()
    print(f"   {len(seq)} proteinas, {len(coord)} com coordenadas")

    if faa_dir:
        n0 = len(coord)
        for arq in sorted(glob.glob(os.path.join(faa_dir, "*.faa"))):
            a = acc_em(os.path.basename(arq))
            if a is None:
                continue
            for ln in open(arq, encoding="utf-8", errors="replace"):
                if not ln.startswith(">"):
                    continue
                campos = ln[1:].split("#")
                gene = campos[0].split()[0]
                x = nu.get((a, gene))
                if x is None or len(campos) < 4:
                    continue
                m = re.match(r"(.*)_(\d+)$", gene)
                if not m:
                    continue
                try:
                    coord[x] = (m.group(1), int(campos[1]), int(campos[2]),
                                int(campos[3]))
                except ValueError:
                    pass
        print(f"   coordenadas dos .faa por genoma: {len(coord)-n0} acrescentadas, "
              f"{len(coord)} no total")

    # ---- KO por proteina ----
    com_ko = set()
    for arq in sorted(glob.glob(os.path.join(kofam_dir, "*.tsv"))):
        a = acc_em(os.path.basename(arq))
        if a is None:
            continue
        for ln in open(arq, encoding="utf-8", errors="replace"):
            if not ln.startswith("*"):
                continue
            p = ln.split()
            if len(p) >= 3:
                x = nu.get((a, p[1]))
                if x:
                    com_ko.add(x)
    print(f"   {len(com_ko)} proteinas com KO")

    # ---- tamanho do agrupamento ----
    tam_clu, de_quem = {}, {}
    for ln in open(clu_f, encoding="utf-8", errors="replace"):
        p = ln.rstrip("\n\r").split("\t")
        if len(p) >= 2:
            de_quem[p[1]] = p[0]
            tam_clu[p[0]] = tam_clu.get(p[0], 0) + 1
    print(f"   {len(tam_clu)} agrupamentos")

    rnd = random.Random(20261215)
    saida = []
    print("\n==== comprimento (aa) e composicao, por classe ====")
    print(f"{'genero':11s} {'Mb':>5} | {'anot n':>7} {'med':>4} {'<100':>5} | "
          f"{'hom n':>7} {'med':>4} {'<100':>5} {'r_aa':>5} | "
          f"{'sing n':>7} {'med':>4} {'<100':>5} {'r_aa':>5}")
    for k in sorted(sel, key=lambda x: -tam.get(x, 0)):
        ps = [p for p, a in acc_de.items() if a == k]
        if not ps:
            continue
        cls = {"anot": [], "hom": [], "sing": []}
        for p in ps:
            if p in com_ko:
                cls["anot"].append(p)
            else:
                rep = de_quem.get(p)
                cls["sing" if (rep is None or tam_clu.get(rep, 1) < 2) else "hom"].append(p)
        def perfil(lst):
            tot = defaultdict(int); n = 0
            for p in lst:
                for ch in seq[p]:
                    if ch in AA:
                        tot[ch] += 1; n += 1
            return [tot[a] / n for a in AA] if n else [0.0] * len(AA)
        base = perfil(cls["anot"])
        linha = {"Accession": k, "Genus": conj[k]["Genus"], "Mb": round(tam.get(k, 0), 2)}
        txt = []
        for nome in ("anot", "hom", "sing"):
            lst = cls[nome]
            cmp_ = [len(seq[p]) for p in lst]
            med = median(cmp_) if cmp_ else 0
            curto = 100 * sum(1 for x in cmp_ if x < 100) / len(cmp_) if cmp_ else 0
            r = pearson(base, perfil(lst)) if lst and nome != "anot" else 1.0
            linha[f"{nome} n"] = len(lst)
            linha[f"{nome} median aa"] = med
            linha[f"{nome} pct <100aa"] = round(curto, 1)
            linha[f"{nome} aa r"] = round(r, 3)
            txt.append(f"{len(lst):7d} {med:4.0f} {curto:4.1f}%"
                       + ("" if nome == "anot" else f" {r:5.3f}"))
        print(f"{conj[k]['Genus'][:11]:11s} {tam.get(k,0):5.2f} | " + " | ".join(txt))
        saida.append(linha)

    # ---- GC3 ----
    if fna_dir:
        print("\n==== GC3, por classe (amostra de ate "
              f"{amostra} genes por classe) ====")
        print(f"{'genero':11s} {'Mb':>5} {'GC contig':>9} {'GC3 anot':>9} "
              f"{'GC3 hom':>8} {'GC3 sing':>9}")
        for L in saida:
            k = L["Accession"]
            alvo = None
            for pad in (f"*{k}*", f"*{k.replace('.', '_')}*"):
                h = glob.glob(os.path.join(fna_dir, pad + ".fna")) + \
                    glob.glob(os.path.join(fna_dir, pad + ".fa"))
                if h:
                    alvo = h[0]; break
            if not alvo:
                print(f"{L['Genus'][:11]:11s} {L['Mb']:5.2f}   (fna nao encontrado)")
                continue
            contigs, nome, parte = {}, None, []
            for ln in open(alvo, encoding="utf-8", errors="replace"):
                if ln.startswith(">"):
                    if nome:
                        contigs[nome] = "".join(parte)
                    nome = ln[1:].split()[0]; parte = []
                else:
                    parte.append(ln.strip())
            if nome:
                contigs[nome] = "".join(parte)
            ps = [p for p, a in acc_de.items() if a == k and p in coord]
            grupos = {"anot": [], "hom": [], "sing": []}
            for p in ps:
                if p in com_ko:
                    grupos["anot"].append(p)
                else:
                    rep = de_quem.get(p)
                    grupos["sing" if (rep is None or tam_clu.get(rep, 1) < 2)
                           else "hom"].append(p)
            gcs = {}
            for nome_c, lst in grupos.items():
                if len(lst) > amostra:
                    lst = rnd.sample(lst, amostra)
                g3 = []
                for p in lst:
                    c, ini, fim, strand = coord[p]
                    s = contigs.get(c)
                    if not s:
                        continue
                    nt = s[ini - 1:fim]
                    if strand == -1:
                        nt = nt[::-1].translate(str.maketrans("ACGTacgt", "TGCAtgca"))
                    ter = nt[2::3]
                    if ter:
                        g3.append(sum(1 for x in ter.upper() if x in "GC") / len(ter))
                gcs[nome_c] = median(g3) if g3 else None
            todo = "".join(contigs.values()).upper()
            gcc = sum(1 for x in todo if x in "GC") / max(len(todo), 1)
            L["GC contig"] = round(gcc, 3)
            for nome_c in ("anot", "hom", "sing"):
                L[f"GC3 {nome_c}"] = round(gcs[nome_c], 3) if gcs.get(nome_c) else ""
            f = lambda v: f"{v:9.3f}" if isinstance(v, float) else f"{'-':>9}"
            print(f"{L['Genus'][:11]:11s} {L['Mb']:5.2f} {gcc:9.3f} "
                  f"{f(gcs.get('anot'))} {f(gcs.get('hom'))[1:]} {f(gcs.get('sing'))}")

    print("\n==== fracao anotavel, com e sem os singletons ====")
    def ajusta(par):
        xs = [math.log10(x) for x, _ in par]; ys = [y for _, y in par]
        n = len(xs); mx = sum(xs)/n; my = sum(ys)/n
        sxx = sum((x-mx)**2 for x in xs); syy = sum((y-my)**2 for y in ys)
        sxy = sum((x-mx)*(y-my) for x, y in zip(xs, ys))
        return sxy/sxx, sxy/math.sqrt(sxx*syy), n
    com = [(L["Mb"], L["anot n"]/max(L["anot n"]+L["hom n"]+L["sing n"], 1))
           for L in saida if L["Mb"]]
    sem = [(L["Mb"], L["anot n"]/max(L["anot n"]+L["hom n"], 1))
           for L in saida if L["Mb"]]
    for nome, par in (("todos os genes      ", com), ("sem os singletons   ", sem)):
        b, r, n = ajusta(par)
        print(f"   {nome} inclinacao = {b:+.3f} por decada de Mb   r = {r:+.3f}   n = {n}")
    print(f"{'genero':11s} {'Mb':>5} {'com sing':>9} {'sem sing':>9}")
    for L in sorted(saida, key=lambda L: -L["Mb"]):
        t = L["anot n"]+L["hom n"]+L["sing n"]
        print(f"{L['Genus'][:11]:11s} {L['Mb']:5.2f} "
              f"{L['anot n']/max(t,1):9.3f} {L['anot n']/max(L['anot n']+L['hom n'],1):9.3f}")

    campos = sorted({c for L in saida for c in L}, key=lambda c: (c != "Accession", c))
    with open(f"{prefixo}_dark_reality.tsv", "w", newline="", encoding="utf-8") as out:
        w = csv.DictWriter(out, fieldnames=campos, delimiter="\t",
                           lineterminator="\n", restval="")
        w.writeheader(); w.writerows(saida)
    print(f"\n>> escrito {prefixo}_dark_reality.tsv")
    print("\n   Se os escuros com homologo tiverem comprimento e composicao")
    print("   proximos dos anotados, sao genes. Se os singletons forem curtos,")
    print("   com r_aa baixo e GC3 colado no GC do contig, sao ORF espuria --")
    print("   e so eles precisam sair da conta.")
    print("---- FIM ----")


if __name__ == "__main__":
    main()
