#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""21_pfam_extra.py -- roda o Pfam em genomas avulsos, por acessao.

POR QUE. O 16 escolhe os genomas pelo criterio dele (um por especie, filtrado
por qualidade) e so aceita um NUMERO de genomas, nao uma lista. Para completar
o cruzamento com as regioes do antiSMASH faltam alguns .domtbl especificos.
Este script roda exatamente o mesmo hmmsearch do 16, com o mesmo teto de
memoria e os mesmos limiares, so que nos genomas que voce nomear.

E retomavel: pula o que ja tem .domtbl nao vazio.

Uso:
    python3 21_pfam_extra.py ACC [ACC ...] [--faa DIR] [--db DIR]
                             [--saida DIR] [--threads 10] [--dry]

    As acessoes podem vir com ou sem o prefixo GCA_/GCF_.
"""

import glob
import os
import re
import subprocess
import sys
import time

# Pastas de dados, configuraveis por variavel de ambiente (ver README).
# Os padroes supoem execucao a partir da raiz do projeto.
CASA = os.path.expanduser("~")
BRU = os.environ.get("BRUTICOLA_DIR", "Bruticola")

argv = sys.argv[1:]
DRY = "--dry" in argv
argv = [a for a in argv if a != "--dry"]


def opt(nome, padrao):
    if nome in argv:
        i = argv.index(nome)
        if len(argv) > i + 1:
            v = argv[i + 1]
            del argv[i:i + 2]
            return v
    return padrao


FAA = os.path.expanduser(opt("--faa", os.path.join(BRU, "anotacao", "faa")))
DB = os.path.expanduser(opt("--db", os.environ.get("PFAM_DIR", os.path.join(CASA, "db", "pfam"))))
SAIDA = os.path.expanduser(opt("--saida", "pfam_out"))
THREADS = int(opt("--threads", "10"))
accs = [a for a in argv if not a.startswith("--")]


def fim(msg=""):
    if msg:
        print(msg)
    print("=== 21_pfam_extra.py terminou ===")
    sys.exit(0)


if not accs:
    sys.exit(__doc__)


def corre(cmd, **kw):
    kw.setdefault("shell", isinstance(cmd, str))
    return subprocess.run(cmd, **kw)


HMM = os.path.join(DB, "Pfam-A.hmm")
if not os.path.exists(HMM):
    if os.path.exists(HMM + ".gz"):
        fim("!! o banco esta compactado. Rode antes:\n   gunzip %s.gz" % HMM)
    fim("!! nao achei %s" % HMM)

os.makedirs(SAIDA, exist_ok=True)
cap = ("systemd-run --user --scope -q -p MemoryMax=8G -p MemorySwapMax=0 "
       if corre("command -v systemd-run", stdout=subprocess.DEVNULL).returncode == 0
       else "")
if not cap:
    print("   aviso: systemd-run ausente; sem teto de memoria")

# resolve cada acessao para o .faa correspondente
alvos = []
for a in accs:
    nome = a if a.startswith(("GCA_", "GCF_")) else "GCA_" + a
    faa = os.path.join(FAA, nome + ".faa")
    if not os.path.exists(faa):
        cands = glob.glob(os.path.join(FAA, "*" + re.sub(r"^GC[AF]_", "", a) + "*.faa"))
        if cands:
            faa = cands[0]
            nome = os.path.basename(faa)[:-4]
        else:
            print("   sem .faa para %s" % a)
            continue
    dom = os.path.join(SAIDA, nome + ".domtbl")
    if os.path.exists(dom) and os.path.getsize(dom) > 0:
        print("   ja feito: %s" % nome)
        continue
    alvos.append((nome, faa, dom))

if not alvos:
    fim("nada a fazer")
print(">> %d genoma(s) a rodar, %d threads, banco %s"
      % (len(alvos), THREADS, HMM))

t_ini, feitos = time.time(), 0
for i, (nome, faa, dom) in enumerate(alvos, 1):
    cmd = ('%shmmsearch --cut_ga --cpu %d --domtblout "%s" -o /dev/null "%s" "%s"'
           % (cap, THREADS, dom, HMM, faa))
    full = 'micromamba run -n kofam bash -c %s' % repr(cmd)
    if DRY:
        print("   [%d/%d] %s\n      %s" % (i, len(alvos), nome, full))
        continue
    t0 = time.time()
    r = corre(full)
    dt = (time.time() - t0) / 60.0
    if r.returncode != 0 or not os.path.exists(dom) or os.path.getsize(dom) == 0:
        print("   [%d/%d] %-18s FALHOU (codigo %s)" % (i, len(alvos), nome, r.returncode))
        if os.path.exists(dom):
            os.remove(dom)
        continue
    feitos += 1
    media = (time.time() - t_ini) / 60.0 / feitos
    print("   [%d/%d] %-18s %5.1f min   faltam %d, cerca de %.0f min"
          % (i, len(alvos), nome, dt, len(alvos) - i, media * (len(alvos) - i)))
    sys.stdout.flush()

if DRY:
    fim("(ensaio, nada rodou)")
print("\n>> %d de %d escritos em %s" % (feitos, len(alvos), SAIDA))
if feitos == len(alvos):
    print(">> agora da para compactar o banco:")
    print("   gzip %s" % HMM)
fim()
