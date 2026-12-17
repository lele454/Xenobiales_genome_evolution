#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""17_localizacao.py -- triagem de localizacao celular dos genes dark.

A HIPOTESE QUE ISTO TESTA. Se o excedente dos genomas grandes e aparato para
um ambiente complexo e instavel, uma fracao desproporcional dele deve ser de
proteina secretada ou de membrana, porque e com a superficie que se interage
com o meio. A hipotese alternativa, de acumulo quase neutro tolerado por
genoma grande, preve ausencia de qualquer vies de localizacao.

O QUE ISTO E. Uma TRIAGEM, nao uma predicao. Kyte-Doolittle em janela de 19
para helices transmembrana e o padrao n-h-c de von Heijne para peptideo-sinal.
Os dois confundem peptideo-sinal com helice transmembrana N-terminal, que e
justamente o problema que DeepSig e PSORTb resolvem. Para COMPARAR classes
dentro do mesmo genoma o vies e o mesmo nos dois lados e a comparacao vale;
para afirmar que X% das proteinas sao secretadas, nao vale. Antes de o numero
entrar no manuscrito, confirme com DeepSig ou PSORTb, que sao livres e estao
no bioconda.

CUSTO. Uma linha, biblioteca padrao, segundos. Pode rodar com o Pfam em curso.

Uso:
    python3 17_localizacao.py <prefixo_saida> [--faa DIR] [--kofam DIR]
            [--pfam DIR] [--genomas GCA_x,GCA_y]
"""

import csv
import glob
import os
import re
import sys
from collections import defaultdict

# Pastas de dados, configuraveis por variavel de ambiente (ver README).
# Os padroes supoem execucao a partir da raiz do projeto.
CASA = os.path.expanduser("~")
BRU = os.environ.get("BRUTICOLA_DIR", "Bruticola")
ACC = re.compile(r"GC[AF]_\d+\.\d+")
chave = lambda a: (a or "").strip().split("_", 1)[-1]

# Kyte-Doolittle
KD = {"A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5, "Q": -3.5,
      "E": -3.5, "G": -0.4, "H": -3.2, "I": 4.5, "L": 3.8, "K": -3.9,
      "M": 1.9, "F": 2.8, "P": -1.6, "S": -0.8, "T": -0.7, "W": -0.9,
      "Y": -1.3, "V": 4.2}
JANELA, CORTE_TM = 19, 1.6

# O confundidor a descartar: proteina curta com N-terminal hidrofobico dispara
# o padrao de von Heijne com mais facilidade, e os genes dark sao mais curtos.
# Se o enriquecimento em secretadas for so isso, ele some dentro das faixas.
FAIXAS = ((0, 100), (100, 200), (200, 350), (350, 600), (600, 10 ** 9))


def faixa_comp(n):
    for lo, hi in FAIXAS:
        if lo <= n < hi:
            return "%d-%s" % (lo, hi if hi < 10 ** 9 else "+")
    return "?"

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
KOFAM = os.path.expanduser(opt("--kofam", os.path.join(BRU, "anotacao_full", "kofam")))
PFAM = os.path.expanduser(opt("--pfam", "pfam_out"))
LISTA = opt("--genomas", "")
argv = [a for a in argv if not a.startswith("--")]
if not argv:
    sys.exit(__doc__)
PREFIXO = argv[0]


def fim(msg=""):
    if msg:
        print(msg)
    print("=== 17_localizacao.py terminou ===")
    sys.exit(0)


def tm_helices(seq):
    """Numero de janelas hidrofobicas nao sobrepostas."""
    n = len(seq)
    if n < JANELA:
        return 0
    soma = sum(KD.get(c, 0.0) for c in seq[:JANELA])
    achados, i, ultimo = 0, 0, -99
    while True:
        if soma / JANELA >= CORTE_TM and i - ultimo >= JANELA:
            achados += 1
            ultimo = i
        if i + JANELA >= n:
            break
        soma += KD.get(seq[i + JANELA], 0.0) - KD.get(seq[i], 0.0)
        i += 1
    return achados


def peptideo_sinal(seq):
    """Padrao n-h-c de von Heijne, grosseiro: carga positiva no inicio, nucleo
    hidrofobico ate a posicao 30, residuo pequeno no sitio de clivagem."""
    if len(seq) < 25:
        return False
    n_reg = seq[:6]
    if not any(c in "KR" for c in n_reg) and seq[0] != "M":
        return False
    h = 0
    for i in range(4, min(31, len(seq)) - 7):
        jan = seq[i:i + 8]
        if sum(KD.get(c, 0.0) for c in jan) / 8.0 >= 1.9:
            h = i + 8
            break
    if not h:
        return False
    sitio = seq[h:h + 8]
    return any(c in "AGSC" for c in sitio)


def classe_loc(seq):
    tm = tm_helices(seq)
    sp = peptideo_sinal(seq)
    if tm >= 2:
        return "membrane (2+ TM)"
    if sp and tm <= 1:
        return "secreted or anchored"
    if tm == 1:
        return "single TM"
    return "cytoplasmic"


def le_faa(c):
    nome, buf = None, []
    for ln in open(c, encoding="utf-8", errors="replace"):
        if ln.startswith(">"):
            if nome:
                yield nome, "".join(buf)
            nome, buf = ln[1:].split()[0], []
        else:
            buf.append(ln.strip())
    if nome:
        yield nome, "".join(buf)


def com_ko(a):
    arqs = [x for pat in (a + "*", chave(a)[:9] + "*")
            for x in glob.glob(os.path.join(KOFAM, pat)) if os.path.isfile(x)]
    if not arqs:
        return None
    g = set()
    for x in arqs:
        for ln in open(x, encoding="utf-8", errors="replace"):
            if ln.startswith("*"):
                p = ln.rstrip("\n").split("\t")
                if len(p) > 1 and p[1].strip():
                    g.add(p[1].strip())
    return g


def com_pfam(a):
    c = os.path.join(PFAM, a + ".domtbl")
    if not os.path.exists(c):
        return None
    p = set()
    for ln in open(c, encoding="utf-8", errors="replace"):
        if not ln.startswith("#"):
            x = ln.split()
            if len(x) > 3:
                p.add(x[0])
    return p


import time
if LISTA:
    alvos = [a.strip() for a in LISTA.split(",") if a.strip()]
else:
    # pula o que foi escrito nos ultimos 2 minutos: o Pfam pode estar no meio
    # daquele arquivo, e um domtbl pela metade da contagem errada.
    agora, alvos, quentes = time.time(), [], 0
    for x in sorted(glob.glob(os.path.join(PFAM, "*.domtbl"))):
        if agora - os.path.getmtime(x) < 120:
            quentes += 1
            continue
        alvos.append(os.path.basename(x)[:-7])
    if quentes:
        print("   %d arquivo(s) sendo escrito agora, deixados de fora" % quentes)
if not alvos:
    fim("nenhum genoma com .domtbl em %s" % PFAM)
print(">> %d genomas com Pfam pronto" % len(alvos))

CLASSES = ["cytoplasmic", "single TM", "membrane (2+ TM)", "secreted or anchored"]
CAMADAS = ["with KO", "Pfam only", "neither"]
linhas = []
for a in alvos:
    faa = os.path.join(FAA, a + ".faa")
    if not os.path.exists(faa):
        print("   sem .faa para %s" % a)
        continue
    ko, pf = com_ko(a), com_pfam(a)
    if ko is None or pf is None:
        print("   sem kofam ou pfam para %s" % a)
        continue
    cont = defaultdict(lambda: defaultdict(int))
    por_faixa = defaultdict(lambda: defaultdict(int))
    comp = defaultdict(list)
    for nome, seq in le_faa(faa):
        camada = ("with KO" if nome in ko else
                  "Pfam only" if nome in pf else "neither")
        cl = classe_loc(seq)
        cont[camada][cl] += 1
        comp[camada].append(len(seq))
        por_faixa[(camada, faixa_comp(len(seq)))][cl] += 1
    print("\n== %s" % a)
    print("%-22s %7s %9s %9s %9s %9s" % (
        "camada", "n", "citopl", "1 TM", "2+ TM", "secretada"))
    for camada in CAMADAS:
        n = sum(cont[camada].values())
        if not n:
            continue
        print("%-22s %7d %8.1f%% %8.1f%% %8.1f%% %8.1f%%" % (
            camada, n, *[100.0 * cont[camada][c] / n for c in CLASSES]))
        cc = sorted(comp[camada])
        med = cc[len(cc) // 2] if cc else 0
        L = {"Accession": a, "Layer": camada, "Band": "all", "Proteins": n,
             "Median length": med}
        for c in CLASSES:
            L["Pct %s" % c] = "%.2f" % (100.0 * cont[camada][c] / n)
        linhas.append(L)

    print("   comprimento mediano: %s" % ", ".join(
        "%s %d" % (k, sorted(v)[len(v) // 2]) for k, v in comp.items() if v))
    print("   -- secretadas por faixa de comprimento (aa) --")
    print("   %-14s %s" % ("camada", "".join("%12s" % f for f in
                                             [faixa_comp(lo) for lo, _ in FAIXAS])))
    for camada in CAMADAS:
        celulas = []
        for lo, _ in FAIXAS:
            f = faixa_comp(lo)
            d = por_faixa[(camada, f)]
            tot = sum(d.values())
            celulas.append("%11s" % ("%.1f%% (%d)" % (
                100.0 * d["secreted or anchored"] / tot, tot) if tot >= 20 else "-"))
            if tot:
                L = {"Accession": a, "Layer": camada, "Band": f,
                     "Proteins": tot, "Median length": ""}
                for c in CLASSES:
                    L["Pct %s" % c] = "%.2f" % (100.0 * d[c] / tot)
                linhas.append(L)
        print("   %-14s %s" % (camada, " ".join(celulas)))

if not linhas:
    fim("nada para escrever")
arq = "%s_localizacao.tsv" % PREFIXO
with open(arq, "w", newline="", encoding="utf-8") as out:
    w = csv.DictWriter(out, fieldnames=list(linhas[0]), delimiter="\t",
                       lineterminator="\n")
    w.writeheader(); w.writerows(linhas)
print("\n>> escrito %s" % arq)
print("\n==== leitura ====")
print("   Compare a camada 'neither' com a 'with KO' DENTRO de cada genoma.")
print("   Enriquecimento em secretada e em 2+ TM apoia a hipotese de aparato")
print("   de interacao com o meio. Distribuicao igual a dos anotados, ou")
print("   excesso de citoplasmatica, aponta para acumulo sem funcao.")
print("   Depois compare o mesmo contraste entre o genoma grande e o reduzido.")
print("   Lembre que isto e triagem: confirme com DeepSig ou PSORTb antes de")
print("   qualquer numero ir para o manuscrito.")
print("")
print("   O QUE DECIDE: a tabela por faixa de comprimento. Se dentro de cada")
print("   faixa a camada 'neither' continuar acima da 'with KO' em secretadas,")
print("   o enriquecimento e real. Se as linhas se igualarem dentro das faixas,")
print("   ele era so o fato de os genes dark serem mais curtos.")
fim()
