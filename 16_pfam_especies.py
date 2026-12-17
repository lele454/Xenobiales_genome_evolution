#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""16_pfam_especies.py -- Pfam-A em uma cepa por especie da ordem.

POR QUE ESTE CONJUNTO. Uma cepa por especie, filtrada por qualidade, e
exatamente o conjunto usado nos contrastes independentes do 15. Rodando o Pfam
nele, a fracao anotavel passa a existir medida em dois bancos independentes
sobre os mesmos genomas e com o mesmo controle filogenetico.

O QUE PRODUZ. Tres camadas por genoma: proteinas com KO, proteinas sem KO mas
com dominio Pfam, e proteinas sem nenhum dos dois. No piloto a camada do meio
ficou quase constante (33 a 38%) enquanto as pontas se moveram, e e esse
contraste que a figura mostra.

RETOMAVEL. Um genoma por vez, com teto de memoria, pulando o que ja tem saida.
Interromper e seguro; rodar de novo continua de onde parou.

Uso:
    python3 16_pfam_especies.py <phylum_phylum.tsv> <prefixo_saida>
            [--db ~/db/pfam] [--threads 10] [--faa DIR] [--kofam DIR]
            [--min-compl 90] [--max-cont 5] [--genomas N] [--so-listar]
"""

import csv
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
ACC = re.compile(r"GC[AF]_\d+\.\d+")
chave = lambda a: (a or "").strip().split("_", 1)[-1]

RAMO = {"CAYRFU01", "JADMJV01", "QWHO01", "JAEXNA01",
        "Xenobium", "CAZQPM01", "JAFSXO01", "RGIG3641", "Bruticola"}

argv = sys.argv[1:]


def opt(nome, padrao):
    if nome in argv:
        i = argv.index(nome)
        if len(argv) > i + 1:
            v = argv[i + 1]
            del argv[i:i + 2]
            return v
    return padrao


DB = os.path.expanduser(opt("--db", os.environ.get("PFAM_DIR", os.path.join(CASA, "db", "pfam"))))
THREADS = int(opt("--threads", "10"))
FAA = os.path.expanduser(opt("--faa", os.path.join(BRU, "anotacao", "faa")))
KOFAM = os.path.expanduser(opt("--kofam", os.path.join(BRU, "anotacao_full", "kofam")))
MIN_C = float(opt("--min-compl", "90"))
MAX_T = float(opt("--max-cont", "5"))
N_LIM = int(opt("--genomas", "0"))
SO_LISTAR = "--so-listar" in argv
argv = [a for a in argv if not a.startswith("--")]
if len(argv) < 2:
    sys.exit(__doc__)
TAB, PREFIXO = argv[0], argv[1]
HMM = os.path.join(DB, "Pfam-A.hmm")
SAIDA = "pfam_out"


def fim(msg=""):
    if msg:
        print(msg)
    print("=== 16_pfam_especies.py terminou ===")
    sys.exit(0)


def corre(cmd, **kw):
    kw.setdefault("shell", isinstance(cmd, str))
    return subprocess.run(cmd, **kw)


if not os.path.exists(HMM):
    fim("!! nao achei %s. Rode o pfam_piloto.py primeiro, que baixa o banco." % HMM)

with open(TAB, encoding="utf-8", errors="replace") as fh:
    linhas = list(csv.DictReader(fh, delimiter="\t"))
if not linhas:
    fim("tabela vazia: %s" % TAB)


def col(*nomes):
    for alvo in nomes:
        for c in linhas[0]:
            if (c or "").strip().lower() == alvo.lower():
                return c
    return None


c_acc = col("Accession", "Assembly accession")
c_gen, c_esp, c_mb = col("Genus"), col("Species"), col("Mb")
c_cmp, c_cnt = col("Completeness"), col("Contamination")
if not all((c_acc, c_gen, c_esp, c_mb)):
    print("faltam colunas em %s" % TAB)
    print("presentes: %s" % ", ".join(linhas[0]))
    fim()

por_esp = {}
for r in linhas:
    g = (r.get(c_gen) or "").strip()
    if g not in RAMO:
        continue
    try:
        mb = float(r[c_mb])
        c = float(r[c_cmp]) if c_cmp else 100.0
        t = float(r[c_cnt]) if c_cnt else 0.0
    except (TypeError, ValueError):
        continue
    if c < MIN_C or t > MAX_T:
        continue
    a = (r[c_acc] or "").strip()
    if not a.startswith("GC"):
        a = "GCA_" + a
    esp = (r.get(c_esp) or a).strip()
    # a maior da especie, por ser a mais completa em conteudo
    if esp not in por_esp or mb > por_esp[esp][1]:
        por_esp[esp] = (a, mb, g)

alvos = []
for esp, (a, mb, g) in sorted(por_esp.items(), key=lambda kv: -kv[1][1]):
    faa = os.path.join(FAA, a + ".faa")
    if not os.path.exists(faa):
        ach = glob.glob(os.path.join(FAA, chave(a)[:9] + "*.faa"))
        faa = ach[0] if ach else None
    if faa:
        alvos.append((esp, a, mb, g, faa))
    else:
        print("   aviso: sem .faa para %s (%s)" % (esp, a))
if N_LIM:
    alvos = alvos[:N_LIM]

print(">> %d especies selecionadas (completude >= %.0f%%, contaminacao <= %.0f%%)"
      % (len(alvos), MIN_C, MAX_T))
tot_prot = 0
for esp, a, mb, g, faa in alvos:
    n = sum(1 for ln in open(faa, encoding="utf-8", errors="replace")
            if ln.startswith(">"))
    tot_prot += n
    print("   %-12s %-30s %5.2f Mb  %5d prot" % (g, esp[:30], mb, n))
print("   %d proteinas no total" % tot_prot)
feitos = sum(1 for esp, a, mb, g, faa in alvos
             if os.path.exists(os.path.join(SAIDA, a + ".domtbl")))
print("   %d ja tem saida, %d a rodar, estimativa de %.1f h"
      % (feitos, len(alvos) - feitos, (len(alvos) - feitos) * 14.0 / 60.0))
if SO_LISTAR:
    fim()
if not alvos:
    fim("nenhum alvo")

os.makedirs(SAIDA, exist_ok=True)
cap = ("systemd-run --user --scope -q -p MemoryMax=8G -p MemorySwapMax=0 "
       if corre("command -v systemd-run", stdout=subprocess.DEVNULL).returncode == 0
       else "")
if not cap:
    print("   aviso: systemd-run ausente; sem teto de memoria")

print("\n>> hmmsearch, %d threads" % THREADS)
t_ini = time.time()
n_rodados = 0
for i, (esp, a, mb, g, faa) in enumerate(alvos, 1):
    dom = os.path.join(SAIDA, a + ".domtbl")
    if os.path.exists(dom) and os.path.getsize(dom) > 0:
        continue
    cmd = ('%shmmsearch --cut_ga --cpu %d --domtblout "%s" -o /dev/null "%s" "%s"'
           % (cap, THREADS, dom, HMM, faa))
    t0 = time.time()
    r = corre('micromamba run -n kofam bash -c %s' % repr(cmd))
    dt = (time.time() - t0) / 60.0
    if r.returncode != 0 or not os.path.exists(dom):
        print("   [%2d/%2d] %-12s FALHOU (codigo %s)" % (i, len(alvos), g, r.returncode))
        if os.path.exists(dom):
            os.remove(dom)
        continue
    n_rodados += 1
    restam = sum(1 for e2, a2, m2, g2, f2 in alvos[i:]
                 if not os.path.exists(os.path.join(SAIDA, a2 + ".domtbl")))
    media = (time.time() - t_ini) / 60.0 / n_rodados
    print("   [%2d/%2d] %-12s %5.1f min   faltam %2d, cerca de %.1f h"
          % (i, len(alvos), g, dt, restam, restam * media / 60.0))

# ------------------------------------------------------------------ leitura
def com_dominio(dom):
    p = set()
    with open(dom, encoding="utf-8", errors="replace") as fh:
        for ln in fh:
            if ln.startswith("#"):
                continue
            c = ln.split()
            if len(c) > 3:
                p.add(c[0])
    return p


def com_ko(a):
    arqs = [x for pat in (a + "*", chave(a)[:9] + "*")
            for x in glob.glob(os.path.join(KOFAM, pat)) if os.path.isfile(x)]
    if not arqs:
        return None
    genes = set()
    for x in arqs:
        with open(x, encoding="utf-8", errors="replace") as fh:
            for ln in fh:
                if ln.startswith("*"):
                    c = ln.rstrip("\n").split("\t")
                    if len(c) > 1 and c[1].strip():
                        genes.add(c[1].strip())
    return genes


def ids(faa):
    return [ln[1:].split()[0] for ln in open(faa, encoding="utf-8", errors="replace")
            if ln.startswith(">")]


print("\n>> leitura")
saida = []
for esp, a, mb, g, faa in alvos:
    dom = os.path.join(SAIDA, a + ".domtbl")
    if not os.path.exists(dom):
        continue
    todas, pf, ko = ids(faa), com_dominio(dom), com_ko(a)
    if ko is None:
        print("   aviso: sem kofam para %s; fora da tabela" % a)
        continue
    n = len(todas)
    n_ko = sum(1 for i in todas if i in ko)
    n_pf_so = sum(1 for i in todas if i not in ko and i in pf)
    n_nada = n - n_ko - n_pf_so
    saida.append({
        "Accession": a, "Genus": g, "Species": esp, "Mb": "%.3f" % mb,
        "Proteins": n, "With KO": n_ko, "Pfam only": n_pf_so, "Neither": n_nada,
        "Fraction KO": "%.4f" % (n_ko / n), 
        "Fraction Pfam only": "%.4f" % (n_pf_so / n),
        "Fraction neither": "%.4f" % (n_nada / n),
        "Fraction any": "%.4f" % ((n_ko + n_pf_so) / n),
    })

if not saida:
    fim("nenhum genoma com saida completa ainda")
arq = "%s_pfam_layers.tsv" % PREFIXO
with open(arq, "w", newline="", encoding="utf-8") as out:
    w = csv.DictWriter(out, fieldnames=list(saida[0]), delimiter="\t",
                       lineterminator="\n")
    w.writeheader(); w.writerows(saida)
print(">> escrito %s (%d genomas)" % (arq, len(saida)))

print("\n%-12s %6s %7s %9s %9s %9s" % (
    "genero", "Mb", "prot", "com KO", "so Pfam", "nem um"))
for L in sorted(saida, key=lambda L: -float(L["Mb"])):
    print("%-12s %6s %7d %8.1f%% %8.1f%% %8.1f%%" % (
        L["Genus"], L["Mb"], L["Proteins"],
        100 * float(L["Fraction KO"]), 100 * float(L["Fraction Pfam only"]),
        100 * float(L["Fraction neither"])))

if len(saida) >= 4:
    import math
    xs = [math.log10(float(L["Mb"])) for L in saida]
    for nome, campo in (("com KO", "Fraction KO"),
                        ("so Pfam", "Fraction Pfam only"),
                        ("nem um", "Fraction neither")):
        ys = [float(L[campo]) for L in saida]
        n = len(xs)
        mx, my = sum(xs) / n, sum(ys) / n
        sxx = sum((x - mx) ** 2 for x in xs)
        sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
        syy = sum((y - my) ** 2 for y in ys)
        if sxx > 0 and syy > 0:
            b = sxy / sxx
            r = sxy / math.sqrt(sxx * syy)
            print("   %-9s inclinacao %+.3f por decada de Mb, r %+.2f"
                  % (nome, b, r))
    print("\n   A camada 'nem um' e a escuridao que sobra depois de trocar o")
    print("   KEGG por um banco de dominios. Se a inclinacao dela for positiva,")
    print("   o achado central do artigo nao e artefato do KEGG.")
fim()
