#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""pfam_piloto.py -- Pfam-A nos genes dark: piloto em tres genomas.

PERGUNTA. Os genes sem KO atribuido tem dominio Pfam? E a taxa difere entre
genoma grande e reduzido? O contraste com os genes anotados e o controle: sem
ele, uma taxa de 35% nos dark nao significa nada, porque pode ser a taxa normal
do Pfam neste filo.

POR QUE PILOTO. O Pfam-A inteiro contra um proteoma leva de tres a oito minutos
com 12 nucleos; os 196 genomas levariam horas. Tres genomas nos extremos e no
meio do gradiente ja dizem se vale a pena.

CUIDADOS. Um genoma por vez, com teto de memoria, e retomavel: o que ja tem
saida e pulado. hmmsearch le o .hmm direto, sem hmmpress, o que poupa ~2 GB.

Uso:
    python3 pfam_piloto.py [--db ~/db/pfam] [--threads 10] [--genomas N]
"""

import glob
import os
import re
import subprocess
import sys
import time

URL = "https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/Pfam-A.hmm.gz"
# Pastas de dados, configuraveis por variavel de ambiente (ver README).
# Os padroes supoem execucao a partir da raiz do projeto.
CASA = os.path.expanduser("~")
BRU = os.environ.get("BRUTICOLA_DIR", "Bruticola")
TAB = "tabelas/phylum_phylum.tsv"
GENEROS = ["CAYRFU01", "Xenobium", "Bruticola"]

argv = sys.argv[1:]


def opcao(nome, padrao):
    if nome in argv:
        i = argv.index(nome)
        if len(argv) > i + 1:
            return argv[i + 1]
    return padrao


DB = os.path.expanduser(opcao("--db", os.environ.get("PFAM_DIR", os.path.join(CASA, "db", "pfam"))))
THREADS = int(opcao("--threads", "10"))
N_GEN = int(opcao("--genomas", "0"))
HMM = os.path.join(DB, "Pfam-A.hmm")
SAIDA = "pfam_out"


def fim(msg=""):
    if msg:
        print(msg)
    print("=== pfam_piloto.py terminou ===")
    sys.exit(0)


def corre(cmd, **kw):
    kw.setdefault("shell", isinstance(cmd, str))
    return subprocess.run(cmd, **kw)


# ---------------------------------------------------------------- 1. banco
os.makedirs(DB, exist_ok=True)
if os.path.exists(HMM) and os.path.getsize(HMM) > 500 * 10 ** 6:
    print("Pfam-A ja esta em %s (%.1f GB)" % (HMM, os.path.getsize(HMM) / 1e9))
else:
    gz = HMM + ".gz"

    def integro():
        """Um .gz truncado passa despercebido e so quebra la na frente."""
        if not os.path.exists(gz):
            return False
        return corre('gzip -t "%s"' % gz, stderr=subprocess.DEVNULL).returncode == 0

    tentativas = 0
    while not integro():
        tentativas += 1
        if tentativas > 3:
            fim("!! o download nao completou em 3 tentativas.\n"
                "   O parcial esta em %s e nao foi apagado: rode de novo mais\n"
                "   tarde, ou baixe por ftp:// ou rsync:// do mesmo servidor." % gz)
        if os.path.exists(gz):
            print(">> retomando o download de %.0f MB ja baixados (tentativa %d)"
                  % (os.path.getsize(gz) / 1e6, tentativas))
        else:
            print(">> baixando Pfam-A (~350 MB), tentativa %d" % tentativas)
        tem_wget = corre("command -v wget",
                         stdout=subprocess.DEVNULL).returncode == 0
        baixador = ('wget -c --tries=20 --waitretry=20 --retry-connrefused '
                    '--read-timeout=60 -O "%s" %s' % (gz, URL) if tem_wget
                    else 'curl -L -C - --retry 20 --retry-delay 20 '
                         '--retry-connrefused -o "%s" %s' % (gz, URL))
        corre(baixador)
        if not integro():
            print("   ainda incompleto; o parcial fica para a proxima tentativa")
            time.sleep(20)
    print(">> arquivo integro; descomprimindo")
    if corre("gunzip -c %s > %s" % (gz, HMM), shell=True).returncode != 0:
        fim("!! gunzip falhou")
    os.remove(gz)
    print("   %s (%.1f GB); o .gz foi apagado" % (HMM, os.path.getsize(HMM) / 1e9))

n_perfis = 0
with open(HMM, encoding="utf-8", errors="replace") as fh:
    for ln in fh:
        if ln.startswith("NAME"):
            n_perfis += 1
print("   %d perfis no banco" % n_perfis)

# ---------------------------------------------------------------- 2. genomas
if not os.path.exists(TAB):
    fim("nao encontrei %s (rode de dentro da pasta do projeto)" % TAB)

import csv
with open(TAB, encoding="utf-8", errors="replace") as fh:
    linhas = list(csv.DictReader(fh, delimiter="\t"))

por_genero = {}
for r in linhas:
    g = (r.get("Genus") or "").strip()
    try:
        mb = float(r.get("Mb"))
    except (TypeError, ValueError):
        continue
    acc = (r.get("Accession") or "").strip()
    if not acc:
        continue
    if not acc.startswith("GC"):
        acc = "GCA_" + acc
    por_genero.setdefault(g, []).append((mb, acc))

alvos = []
for g in GENEROS:
    v = sorted(por_genero.get(g, []))
    if not v:
        print("   aviso: nenhum genoma de %s na tabela" % g)
        continue
    mb, acc = v[len(v) // 2]          # o mediano do genero
    faa = os.path.join(BRU, "anotacao", "faa", acc + ".faa")
    if not os.path.exists(faa):
        achados = glob.glob(os.path.join(BRU, "anotacao", "faa", acc[:13] + "*.faa"))
        faa = achados[0] if achados else None
    if faa:
        alvos.append((g, acc, mb, faa))
    else:
        print("   aviso: sem .faa para %s (%s)" % (g, acc))

if N_GEN:
    alvos = alvos[:N_GEN]
if not alvos:
    fim("nenhum genoma alvo encontrado")

print("\n>> alvos")
for g, acc, mb, faa in alvos:
    n = sum(1 for ln in open(faa, encoding="utf-8", errors="replace")
            if ln.startswith(">"))
    print("   %-12s %-18s %5.2f Mb  %5d proteinas" % (g, acc, mb, n))

# ---------------------------------------------------------------- 3. busca
os.makedirs(SAIDA, exist_ok=True)
cap = ("systemd-run --user --scope -q -p MemoryMax=8G -p MemorySwapMax=0 "
       if corre("command -v systemd-run", shell=True,
                stdout=subprocess.DEVNULL).returncode == 0 else "")
if not cap:
    print("\n   aviso: systemd-run ausente; rodando sem teto de memoria")

print("\n>> hmmsearch (um genoma por vez, %d threads)" % THREADS)
for g, acc, mb, faa in alvos:
    dom = os.path.join(SAIDA, acc + ".domtbl")
    if os.path.exists(dom) and os.path.getsize(dom) > 0:
        print("   %-12s ja feito, pulando" % g)
        continue
    cmd = ('%shmmsearch --cut_ga --cpu %d --domtblout "%s" -o /dev/null '
           '"%s" "%s"' % (cap, THREADS, dom, HMM, faa))
    t0 = time.time()
    r = corre('micromamba run -n kofam bash -c %s' % repr(cmd))
    dt = time.time() - t0
    if r.returncode != 0 or not os.path.exists(dom):
        print("   %-12s FALHOU (codigo %s)" % (g, r.returncode))
        if os.path.exists(dom):
            os.remove(dom)
        continue
    print("   %-12s %5.1f min" % (g, dt / 60.0))

# ---------------------------------------------------------------- 4. leitura
def com_dominio(dom):
    prot = set()
    with open(dom, encoding="utf-8", errors="replace") as fh:
        for ln in fh:
            if ln.startswith("#"):
                continue
            p = ln.split()
            if len(p) > 3:
                prot.add(p[0])
    return prot


def com_ko(acc):
    """Proteinas com acerto significativo no KofamScan (linha iniciada por *)."""
    pats = [os.path.join(BRU, "anotacao_full", "kofam", acc + "*"),
            os.path.join(BRU, "anotacao_full", "kofam", acc[:13] + "*")]
    arqs = [a for pat in pats for a in glob.glob(pat) if os.path.isfile(a)]
    if not arqs:
        return None, None
    genes = set()
    for a in arqs:
        with open(a, encoding="utf-8", errors="replace") as fh:
            for ln in fh:
                if ln.startswith("*"):
                    p = ln.rstrip("\n").split("\t")
                    if len(p) > 1 and p[1].strip():
                        genes.add(p[1].strip())
    return genes, arqs[0]


def ids_do_faa(faa):
    out = []
    for ln in open(faa, encoding="utf-8", errors="replace"):
        if ln.startswith(">"):
            out.append(ln[1:].split()[0])
    return out


print("\n>> resultado")
print("%-12s %7s %9s %9s %9s %9s" % (
    "genero", "prot", "c/ Pfam", "anotadas", "Pfam|anot", "Pfam|dark"))
for g, acc, mb, faa in alvos:
    dom = os.path.join(SAIDA, acc + ".domtbl")
    if not os.path.exists(dom):
        continue
    todas = ids_do_faa(faa)
    pf = com_dominio(dom)
    ko, usado = com_ko(acc)
    tot = len(todas)
    n_pf = sum(1 for i in todas if i in pf)
    if ko is None:
        print("%-12s %7d %8.1f%% %9s %9s %9s" % (
            g, tot, 100.0 * n_pf / tot if tot else 0, "?", "?", "?"))
        print("   (nao achei o kofam de %s; sem o contraste)" % acc)
        continue
    anot = [i for i in todas if i in ko]
    dark = [i for i in todas if i not in ko]
    f = lambda sub: (100.0 * sum(1 for i in sub if i in pf) / len(sub)
                     if sub else 0.0)
    print("%-12s %7d %8.1f%% %8.1f%% %8.1f%% %8.1f%%" % (
        g, tot, 100.0 * n_pf / tot if tot else 0,
        100.0 * len(anot) / tot if tot else 0, f(anot), f(dark)))

print("\n>> leitura")
print("   Pfam|anot alto e Pfam|dark baixo: os dark sao escuros tambem para o")
print("   Pfam, e a Figura 4 vira isso. Pfam|dark na casa de 30 a 50%: ha")
print("   dominio a reportar, e vale rodar os 196 genomas.")
print("   Compare tambem Pfam|dark entre o genoma grande e o reduzido: se")
print("   cair com o tamanho, o excedente dos grandes e material mais novo.")
fim()
