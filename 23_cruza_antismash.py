#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""23_cruza_antismash.py -- as ilhas escuras sao agrupamentos biossinteticos?

A PERGUNTA. Tres achados vinham sendo tratados como separados: a camada de
genes sem KO nem Pfam que cresce com o genoma; as ilhas de genes sem anotacao
ladeadas por fator sigma ECF e sistema de dois componentes; e as regioes RiPP,
que escalam com o quadrado do tamanho. Peptideo precursor de RiPP e curto,
quase nunca anotado, e o agrupamento e regulado por exatamente aqueles dois
flancos. Se as ilhas cairem dentro das regioes, os tres sao um so achado.

O QUE FAZ. Para cada genoma com resultado de antiSMASH:
 1. Mapeia o numero de registro do antiSMASH para o nome do contig pela ORDEM
    do arquivo .fna -- e assim que o antiSMASH numera os registros.
 2. Classifica cada gene como dentro ou fora de regiao, e dentro de regiao
    RiPP ou nao-RiPP, pelo ponto medio da CDS.
 3. Cruza com a camada de anotacao: com KO, so Pfam, nenhum dos dois.
 4. Cruza as ilhas do 18_vizinhanca.py com as regioes.

COMO LER. Se a camada 'nenhum' for enriquecida dentro das regioes, o ponto
cego de anotacao e, em parte, metabolismo secundario. Se as ilhas cairem
dentro das regioes acima do esperado pelo tamanho ocupado, os dois achados sao
o mesmo fenomeno.

Uso:
    python3 23_cruza_antismash.py <regioes.tsv> <prefixo> [--genomas DIR]
            [--faa DIR] [--kofam DIR] [--pfam DIR] [--ilhas ARQ]
"""

import csv
import glob
import io
import os
import re
import sys
from collections import defaultdict

# Pastas de dados, configuraveis por variavel de ambiente (ver README).
# Os padroes supoem execucao a partir da raiz do projeto.
CASA = os.path.expanduser("~")
BRU = os.environ.get("BRUTICOLA_DIR", "Bruticola")
CAB = re.compile(r"^(\S+)\s+#\s+(\d+)\s+#\s+(\d+)\s+#\s+(-?1)")
RIPP = re.compile(r"RiPP|RRE|microviridin|lasso|lanthi|thiopeptide|bacteriocin|"
                  r"darobactin|ranthipeptide|azole|sactipeptide|linaridin|"
                  r"cyanobactin|glycocin|head-to-tail|LAP|proteusin|"
                  r"lanthidin|epipeptide|spliceotide", re.I)

argv = sys.argv[1:]


def opt(nome, padrao):
    if nome in argv:
        i = argv.index(nome)
        if len(argv) > i + 1:
            v = argv[i + 1]
            del argv[i:i + 2]
            return v
    return padrao


GEN = os.path.expanduser(opt("--genomas", os.path.join(BRU, "genomas")))
FAA = os.path.expanduser(opt("--faa", os.path.join(BRU, "anotacao", "faa")))
KOFAM = os.path.expanduser(opt("--kofam", os.path.join(BRU, "anotacao_full", "kofam")))
PFAM = os.path.expanduser(opt("--pfam", "pfam_out"))
ILHAS = os.path.expanduser(opt("--ilhas", "tabelas/viz30_ilhas.tsv"))
argv = [a for a in argv if not a.startswith("--")]
if len(argv) < 2:
    sys.exit(__doc__)
REG_TSV, PREFIXO = argv[0], argv[1]


def fim(msg=""):
    if msg:
        print(msg)
    print("=== 23_cruza_antismash.py terminou ===")
    sys.exit(0)


def ler(cam):
    b = open(cam, encoding="utf-8", errors="replace").read()
    sep = "\t" if "\t" in b.splitlines()[0] else ","
    return list(csv.DictReader(io.StringIO(b), delimiter=sep))


def campo(L, alvo):
    for k, v in L.items():
        if k and k.strip().lower() == alvo.lower():
            return (v or "").strip()
    return ""


if not os.path.exists(REG_TSV):
    fim("nao achei %s" % REG_TSV)
regs = defaultdict(list)
for L in ler(REG_TSV):
    a = campo(L, "Accession")
    reg = campo(L, "Region")
    try:
        de, ate = int(campo(L, "From")), int(campo(L, "To"))
    except ValueError:
        continue
    try:
        rec = int(reg.split(".")[0])
    except ValueError:
        continue
    tipo = campo(L, "Type")
    regs[a].append({"reg": reg, "rec": rec, "de": de, "ate": ate, "tipo": tipo,
                    "ripp": bool(RIPP.search(tipo))})
print(">> %d genomas no arquivo de regioes" % len(regs))


def contigs_em_ordem(acc):
    """Nomes e comprimentos dos contigs na ordem do arquivo. O antiSMASH
    numera os registros por essa ordem, e e assim que 'Region 3.2' vira
    'terceiro contig do fasta'."""
    for e in (".fna", ".fa", ".fasta"):
        c = os.path.join(GEN, acc + e)
        if os.path.exists(c):
            nomes, comp, atual = [], [], 0
            for ln in open(c, encoding="utf-8", errors="replace"):
                if ln.startswith(">"):
                    if nomes:
                        comp.append(atual)
                    nomes.append(ln[1:].split()[0])
                    atual = 0
                else:
                    atual += len(ln.strip())
            if nomes:
                comp.append(atual)
            return nomes, comp
    return None


def genes_do_faa(acc):
    c = os.path.join(FAA, acc + ".faa")
    if not os.path.exists(c):
        return None
    out = []
    for ln in open(c, encoding="utf-8", errors="replace"):
        if ln.startswith(">"):
            m = CAB.match(ln[1:].rstrip("\n"))
            if m:
                ident = m.group(1)
                out.append((ident, ident.rsplit("_", 1)[0],
                            (int(m.group(2)) + int(m.group(3))) // 2))
    return out


def ko_set(acc):
    g = set()
    for pat in (acc + "*", acc.split("_", 1)[-1][:9] + "*"):
        for x in glob.glob(os.path.join(KOFAM, pat)):
            if not os.path.isfile(x):
                continue
            for ln in open(x, encoding="utf-8", errors="replace"):
                if ln.startswith("*"):
                    p = ln.rstrip("\n").split("\t")
                    if len(p) > 1 and p[1].strip():
                        g.add(p[1].strip())
    return g


def pfam_set(acc):
    c = os.path.join(PFAM, acc + ".domtbl")
    if not os.path.exists(c):
        return None
    p = set()
    for ln in open(c, encoding="utf-8", errors="replace"):
        if not ln.startswith("#"):
            x = ln.split()
            if len(x) > 3:
                p.add(x[0])
    return p


CAMADAS = ["com KO", "so Pfam", "nenhum"]
linhas, linhas_i = [], []
for acc in sorted(regs):
    r_ = contigs_em_ordem(acc)
    ordem, comps = (r_ if r_ else (None, None))
    genes = genes_do_faa(acc)
    ko, pf = ko_set(acc), pfam_set(acc)
    if ordem is None or genes is None or pf is None or not ko:
        print("   %s: falta assembleia, faa, kofam ou domtbl" % acc)
        continue
    rec2ctg = {i + 1: c for i, c in enumerate(ordem)}
    rec2len = {i + 1: n for i, n in enumerate(comps)}
    # CONFERENCIA: se o registro N do antiSMASH nao for o N-esimo contig do
    # fasta, a coordenada final de alguma regiao vai estourar o comprimento
    # daquele contig. Isso pega o erro antes de ele virar numero.
    estouros = [(r["reg"], r["ate"], rec2len.get(r["rec"], 0))
                for r in regs[acc]
                if r["ate"] > rec2len.get(r["rec"], 0)]
    if estouros:
        print("   !! %s: %d regiao(oes) com coordenada alem do fim do contig."
              % (acc, len(estouros)))
        for reg, ate, tam in estouros[:5]:
            print("      regiao %s termina em %d mas o contig tem %d"
                  % (reg, ate, tam))
        print("      A numeracao de registro do antiSMASH NAO corresponde a")
        print("      ordem deste fasta. NAO use o resultado deste genoma.")
        continue
    porctg = defaultdict(list)
    for r in regs[acc]:
        c = rec2ctg.get(r["rec"])
        if c is None:
            print("   %s: registro %d sem contig correspondente" % (acc, r["rec"]))
            continue
        porctg[c].append(r)

    cont = defaultdict(lambda: defaultdict(int))
    dentro_ids = set()
    for ident, ctg, meio in genes:
        camada = ("com KO" if ident in ko else
                  "so Pfam" if ident in pf else "nenhum")
        onde = "fora"
        for r in porctg.get(ctg, ()):
            if r["de"] <= meio <= r["ate"]:
                onde = "RiPP" if r["ripp"] else "nao-RiPP"
                dentro_ids.add(ident)
                break
        cont[onde][camada] += 1
        cont["TODOS"][camada] += 1

    n_tot = sum(cont["TODOS"].values())
    print("\n== %s  (%d genes, %d regioes, %d RiPP)"
          % (acc, n_tot, len(regs[acc]), sum(1 for r in regs[acc] if r["ripp"])))
    print("   %-10s %7s %8s %8s %8s" % ("", "genes", "com KO", "so Pfam", "nenhum"))
    for onde in ("TODOS", "fora", "RiPP", "nao-RiPP"):
        n = sum(cont[onde].values())
        if not n:
            continue
        print("   %-10s %7d %7.1f%% %7.1f%% %7.1f%%"
              % (onde, n, *[100.0 * cont[onde][c] / n for c in CAMADAS]))
        L = {"Accession": acc, "Where": onde, "Genes": n}
        for c in CAMADAS:
            L["Pct %s" % c] = "%.2f" % (100.0 * cont[onde][c] / n)
        linhas.append(L)
    base = 100.0 * cont["TODOS"]["nenhum"] / n_tot if n_tot else 0
    for onde in ("RiPP", "nao-RiPP"):
        n = sum(cont[onde].values())
        if n:
            v = 100.0 * cont[onde]["nenhum"] / n
            print("   camada 'nenhum' em %-8s %5.1f%% contra %5.1f%% no genoma"
                  "  (%.2fx)" % (onde, v, base, v / base if base else 0))

    # ---- ilhas dentro de regiao
    if os.path.exists(ILHAS):
        pos = {i: (c, m) for i, c, m in genes}
        n_ilha = n_dentro = 0
        for L in ler(ILHAS):
            if campo(L, "Accession") != acc:
                continue
            p1 = pos.get(campo(L, "First gene"))
            p2 = pos.get(campo(L, "Last gene"))
            if not p1 or not p2:
                continue
            n_ilha += 1
            meio = (p1[1] + p2[1]) // 2
            for r in porctg.get(p1[0], ()):
                if r["de"] <= meio <= r["ate"]:
                    n_dentro += 1
                    break
        if n_ilha:
            # esperado se as ilhas se distribuissem ao acaso pelo genoma
            # o esperado e a fracao de GENES que cai em regiao, nao a de
            # pares de base: ilha e contada em genes
            esp = 100.0 * len(dentro_ids) / n_tot
            obs = 100.0 * n_dentro / n_ilha
            print("   ilhas: %d de %d dentro de regiao = %.1f%%, contra %.1f%%"
                  " dos genes" % (n_dentro, n_ilha, obs, esp))
            print("   razao %.2fx -- acima de 1 significa que ilha e regiao"
                  " coincidem" % (obs / esp if esp else 0))
            linhas_i.append({"Accession": acc, "Islands": n_ilha,
                             "Islands in regions": n_dentro,
                             "Pct islands": "%.2f" % obs,
                             "Pct genes in regions": "%.2f" % esp,
                             "Ratio": "%.3f" % (obs / esp if esp else 0)})

if not linhas:
    fim("nada cruzado")
import csv as _c
for arq, dd in (("%s_camadas.tsv" % PREFIXO, linhas),
                ("%s_ilhas_regioes.tsv" % PREFIXO, linhas_i)):
    if not dd:
        continue
    with open(arq, "w", newline="", encoding="utf-8") as out:
        w = _c.DictWriter(out, fieldnames=list(dd[0].keys()), delimiter="\t")
        w.writeheader()
        for L in dd:
            w.writerow(L)
    print("\n>> escrito %s" % arq)
fim()
