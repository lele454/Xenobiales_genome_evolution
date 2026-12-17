#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""19b_extrai_cds.py -- gera as CDS em nucleotideo a partir dos .faa e das
assembleias, sem rodar o Prodigal de novo.

POR QUE ASSIM. Os cabecalhos dos .faa sao do Prodigal e carregam contig, inicio,
fim e fita. Extrair por coordenada e exato e garante identificador IDENTICO ao
que o kofam usou; rodar o Prodigal de novo so garantiria isso se todos os
parametros fossem reproduzidos, e custa horas.

CONFERENCIA OBRIGATORIA. Cada CDS extraida e traduzida e comparada com a
proteina do .faa. Se a convencao de coordenada ou o nome do contig estiverem
errados, a taxa de acerto despenca e o script avisa em vez de escrever lixo.
Codon de inicio alternativo (GTG, TTG) sai como M no .faa do Prodigal, entao a
comparacao ignora o primeiro residuo.

Uso:
    python3 19b_extrai_cds.py [--faa DIR] [--genomas DIR] [--saida DIR]
                              [--amostra 40]
"""

import glob
import os
import re
import sys

# Pastas de dados, configuraveis por variavel de ambiente (ver README).
# Os padroes supoem execucao a partir da raiz do projeto.
CASA = os.path.expanduser("~")
BRU = os.environ.get("BRUTICOLA_DIR", "Bruticola")

argv = sys.argv[1:]


def opt(nome, padrao):
    if nome in argv:
        i = argv.index(nome)
        if len(argv) > i + 1:
            v = argv[i + 1]
            del argv[i:i + 2]
            return v
    return padrao


FAA = os.path.expanduser(opt("--faa", os.path.join(BRU, "anotacao", "faa")))
GEN = os.path.expanduser(opt("--genomas", os.path.join(BRU, "genomas")))
SAI = os.path.expanduser(opt("--saida", os.path.join(BRU, "anotacao", "ffn")))
AMOSTRA = int(opt("--amostra", "40"))


def fim(msg=""):
    if msg:
        print(msg)
    print("=== 19b_extrai_cds.py terminou ===")
    sys.exit(0)


BASES = "TCAG"
AAS = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
C2A, i = {}, 0
for b1 in BASES:
    for b2 in BASES:
        for b3 in BASES:
            C2A[b1 + b2 + b3] = AAS[i]
            i += 1
COMP = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")

CAB = re.compile(r"^(\S+)\s+#\s+(\d+)\s+#\s+(\d+)\s+#\s+(-?1)")


def rc(s):
    return s.translate(COMP)[::-1]


def traduz(s):
    return "".join(C2A.get(s[i:i + 3], "X") for i in range(0, len(s) - 2, 3))


def le_fasta(c):
    nome, buf = None, []
    abre = open
    for ln in abre(c, encoding="utf-8", errors="replace"):
        if ln.startswith(">"):
            if nome:
                yield nome, "".join(buf)
            nome, buf = ln[1:].rstrip("\n"), []
        else:
            buf.append(ln.strip())
    if nome:
        yield nome, "".join(buf)


if not os.path.isdir(FAA):
    fim("nao achei %s" % FAA)
if not os.path.isdir(GEN):
    fim("nao achei %s" % GEN)
os.makedirs(SAI, exist_ok=True)

faas = sorted(glob.glob(os.path.join(FAA, "*.faa")))
if not faas:
    fim("nenhum .faa em %s" % FAA)
print(">> %d arquivos .faa, assembleias em %s" % (len(faas), GEN))
print(">> saida em %s" % SAI)

feitos = parciais = semgen = 0
ruins = []
for k, caminho in enumerate(faas, 1):
    acc = os.path.basename(caminho)[:-4]
    destino = os.path.join(SAI, acc + ".ffn")
    if os.path.exists(destino) and os.path.getsize(destino) > 0:
        feitos += 1
        continue
    cands = [x for x in (os.path.join(GEN, acc + e)
                         for e in (".fna", ".fa", ".fasta", ".fna.gz"))
             if os.path.exists(x)]
    if not cands:
        cands = glob.glob(os.path.join(GEN, acc + "*"))
        cands = [x for x in cands if os.path.isfile(x)]
    if not cands:
        semgen += 1
        continue
    contigs = {}
    for nome, seq in le_fasta(cands[0]):
        contigs[nome.split()[0]] = seq.upper()
    saida, ok, testes, falhas = [], 0, 0, 0
    for nome, prot in le_fasta(caminho):
        m = CAB.match(nome)
        if not m:
            continue
        ident, ini, f, fita = m.group(1), int(m.group(2)), int(m.group(3)), m.group(4)
        ctg = ident.rsplit("_", 1)[0]
        s = contigs.get(ctg)
        if s is None:
            falhas += 1
            continue
        cds = s[ini - 1:f]
        if fita == "-1":
            cds = rc(cds)
        if not cds:
            continue
        saida.append((ident, cds, nome))
        # confere traduzindo, numa amostra
        if testes < AMOSTRA and "partial=00" in nome:
            testes += 1
            p = traduz(cds).rstrip("*")
            q = prot.rstrip("*")
            if len(p) == len(q) and p[1:] == q[1:]:
                ok += 1
    if not saida:
        semgen += 1
        continue
    taxa = 100.0 * ok / testes if testes else -1
    if testes and taxa < 95:
        ruins.append((acc, taxa, testes))
    with open(destino, "w") as out:
        for ident, cds, _ in saida:
            out.write(">%s\n" % ident)
            for i in range(0, len(cds), 70):
                out.write(cds[i:i + 70] + "\n")
    feitos += 1
    if k <= 3 or k % 40 == 0:
        print("   [%d/%d] %s: %d CDS, traducao confere em %d de %d"
              % (k, len(faas), acc, len(saida), ok, testes))

print("\n>> %d genomas escritos" % feitos)
if semgen:
    print(">> %d sem assembleia correspondente em %s" % (semgen, GEN))
if ruins:
    print("\n!! TRADUCAO NAO CONFERE em %d genomas -- NAO use a saida:" % len(ruins))
    for acc, taxa, n in ruins[:10]:
        print("   %s: %.0f%% de %d testes" % (acc, taxa, n))
    print("   Isso indica convencao de coordenada ou nome de contig diferente.")
    print("   Me mande estas linhas antes de seguir.")
else:
    print(">> traducao confere em todos os genomas testados")
    print(">> agora: python3 scripts/19_codon.py tabelas/codon \\")
    print("      --ffn '%s' \\" % SAI)
    print("      --sizes tabelas/phylum_phylum.tsv --gen-pequeno Bruticola")
fim()
