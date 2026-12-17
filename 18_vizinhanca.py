#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""18_vizinhanca.py -- os genes dark estao em blocos ou espalhados?

A PERGUNTA. Todas as analises ate aqui compararam FRACOES, e as fracoes de
gene dark se comportam igual no genoma de 9,5 Mb e no de 2,5 Mb. Esta olha a
ARQUITETURA: se o excedente dos genomas expandidos foi adquirido como cassete
ou operon, os genes dark devem estar em BLOCOS CONTIGUOS, e blocos maiores e
mais numerosos no genoma grande. Se o excedente e acumulo tolerado, eles
estao espalhados no mesmo padrao nos dois.

Essa e a primeira analise que pode dar um contraste DEPENDENTE DO TAMANHO.
Se a fracao de genes dark dentro de ilhas crescer com o genoma, a hipotese
ecologica tem base; se for constante, ela cai e nao vale insistir.

O QUE FAZ.
 1. Ordena os genes de cada contig pela posicao (header do Prodigal, ou pelo
    sufixo numerico do identificador) e marca cada um como anotado ou dark.
 2. Conta corridas de genes dark consecutivos E a fracao de dark dentro de
    ilhas, e compara AS DUAS com o esperado ao acaso por permutacao dos
    rotulos dentro do genoma (contigs respeitados como quebras).

    POR QUE CONTRA O NULO. A fracao de dark em ilha depende da fracao de dark
    por aritmetica: com 74% dos genes sem KO, corridas longas aparecem por
    acaso; com 61%, nao. E a fracao de dark cresce com o tamanho do genoma.
    Correlacionar a fracao bruta em ilha com o tamanho mede esse artefato e
    nao arquitetura. O excesso sobre o proprio nulo nao tem esse problema.
 3. Chama de ILHA toda corrida com >= --min-ilha genes e registra o KO anotado
    imediatamente antes e depois dela. Esses flancos sao a evidencia funcional
    mais barata que existe: ilha dark entre dois KOs da mesma via sugere que
    ela pertence aquela via.
 4. Correlaciona a fracao de dark em ilhas com o tamanho do proteoma
    (Spearman), que e o teste do paragrafo acima.

CUSTO. Biblioteca padrao mais numpy se houver. Segundos a poucos minutos, so
leitura de texto. Pode rodar com o Pfam em curso.

Uso:
    python3 18_vizinhanca.py <prefixo_saida> [--faa DIR] [--kofam DIR]
            [--genomas GCA_x,GCA_y] [--min-ilha 4] [--perm 200]
"""

import glob
import os
import random
import re
import sys
from collections import defaultdict

# Pastas de dados, configuraveis por variavel de ambiente (ver README).
# Os padroes supoem execucao a partir da raiz do projeto.
CASA = os.path.expanduser("~")
BRU = os.environ.get("BRUTICOLA_DIR", "Bruticola")
chave = lambda a: (a or "").strip().split("_", 1)[-1]
ACC = re.compile(r"GC[AF]_\d+\.\d+")
ACC_NU = re.compile(r"\d{6,}\.\d+")


def nucleo(x):
    """Acessao reduzida ao numero: 'GCA_050250895.1' e '050250895.1' viram
    '050250895.1'. A tabela do filo guarda a forma sem prefixo, e os .faa
    guardam a forma com prefixo; sem isto nada casa."""
    m = ACC.search(x or "")
    if m:
        return m.group(0).split("_", 1)[1]
    m = ACC_NU.search(x or "")
    return m.group(0) if m else None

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
LISTA = opt("--genomas", "")
MIN_ILHA = int(opt("--min-ilha", "4"))
PERM = int(opt("--perm", "200"))
# contig curto trunca corrida e imita dispersao; descartar os menores testa se
# o resultado e biologia ou montagem
MIN_CONTIG = int(opt("--min-contig", "0"))
# com --min-contig a contagem de proteinas deixa de medir tamanho: genes em
# contig curto saem. O eixo de tamanho passa entao a vir da tabela de tips.
TAB_MB = opt("--sizes", "")
# "5,7" = grupo reduzido <= 5 Mb, expandido >= 7 Mb, meio excluido.
# "6"   = corta na mediana entre os dois lados de 6 Mb.
# vazio = corta na mediana dos genomas com tamanho conhecido.
CORTE = opt("--corte-mb", "")
# alternativa ao corte por Mb: nomear os generos de cada lado, que e como o
# manuscrito define expandidos contra clado reduzido
GEN_GRA = [g.strip() for g in opt("--gen-grande", "").split(",") if g.strip()]
GEN_PEQ = [g.strip() for g in opt("--gen-pequeno", "").split(",") if g.strip()]
argv = [a for a in argv if not a.startswith("--")]
if not argv:
    sys.exit(__doc__)
PREFIXO = argv[0]


GENERO = {}


def le_mb_varios(spec):
    """Mescla varias tabelas de tamanho, separadas por virgula."""
    d = {}
    for c in [x.strip() for x in spec.split(",") if x.strip()]:
        novo_d = le_mb(os.path.expanduser(c))
        acrescentou = sum(1 for q in novo_d if q not in d)
        if novo_d:
            print("      %s: %d tamanhos, %d ineditos"
                  % (os.path.basename(c), len(novo_d), acrescentou))
        for q, v in novo_d.items():
            d.setdefault(q, v)
    return d


def le_mb(caminho):
    """{acessao: Mb} de uma tabela com coluna de acessao e de tamanho."""
    if not caminho:
        return {}
    if not os.path.exists(caminho):
        print("   --sizes: nao achei %s" % caminho)
        return {}
    import csv as _csv
    with open(caminho, encoding="utf-8", errors="replace") as f:
        sep = "\t" if "\t" in f.readline() else ","
        f.seek(0)
        r = list(_csv.DictReader(f, delimiter=sep))
    if not r:
        return {}
    cols = [c for c in r[0].keys() if c]
    # "Assembly accession" contem "mb" dentro de "Assembly": por isso o
    # limite de palavra, senao a coluna de acessao e descartada.
    E_TAM = r"\bsize\b|\(mb\)|\bmb\b|\blength\b|\bcompleteness\b"
    ca = next((c for c in cols
               if re.search(r"access|assembl|\bbin\b|\bmag\b|genome", c, re.I)
               and not re.search(E_TAM, c, re.I)), None)
    # ordem de preferencia: tamanho ja corrigido > observado > coluna "Mb" crua
    cm = next((c for c in cols if re.search(r"correct", c, re.I)
               and re.search(r"\bsize\b|\bmb\b|\(mb\)", c, re.I)), None)
    cru = False
    if cm is None:
        cm = next((c for c in cols if re.search(r"\bsize\b", c, re.I)
                   and re.search(r"\bmb\b|\(mb\)", c, re.I)), None)
        cru = cm is not None
    if cm is None:
        cm = next((c for c in cols if re.fullmatch(r"\s*mb\s*", c, re.I)
                   or re.fullmatch(r"\s*size[ _]?\(?mb\)?\s*", c, re.I)), None)
        cru = cm is not None
    if ca is None or cm is None:
        print("   --sizes: nao achei coluna de acessao e/ou de tamanho em %s"
              % os.path.basename(caminho))
        print("   colunas: %s" % ", ".join(cols[:16]))
        return {}
    # se o tamanho e cru e ha completude na mesma tabela, corrige aqui
    cc = None
    if cru:
        cc = next((c for c in cols if re.search(r"completeness", c, re.I)), None)
    escala = 1.0
    if cc:
        amostra = []
        for L in r:
            try:
                amostra.append(float((L.get(cc) or "").replace(",", ".")))
            except ValueError:
                pass
        if amostra:
            amostra.sort()
            escala = 100.0 if amostra[len(amostra) // 2] > 1.5 else 1.0
        else:
            cc = None
    d, corrigidos = {}, 0
    for L in r:
        m = nucleo(L.get(ca))
        try:
            v = float((L.get(cm) or "").replace(",", "."))
        except ValueError:
            continue
        if not m or v <= 0:
            continue
        if cc:
            try:
                comp = float((L.get(cc) or "").replace(",", ".")) / escala
            except ValueError:
                comp = 0.0
            if 0.3 < comp <= 1.0:
                v = v / comp
                corrigidos += 1
        d[m] = v
        cg = next((c for c in cols if re.fullmatch(r"\s*genus\s*", c, re.I)), None)
        if cg and (L.get(cg) or "").strip():
            GENERO.setdefault(m, L[cg].strip())
    print("   --sizes: %s -> acessao '%s', tamanho '%s'%s"
          % (os.path.basename(caminho), ca, cm,
             ", corrigido por '%s' em %d linhas" % (cc, corrigidos) if cc else ""))
    return d


def fim(msg=""):
    if msg:
        print(msg)
    print("=== 18_vizinhanca.py terminou ===")
    sys.exit(0)


try:
    import numpy as np
except ImportError:
    np = None
    PERM = min(PERM, 50)
    print("   numpy ausente: permutacoes reduzidas a %d" % PERM)


# ---------------------------------------------------------------- leitura
CAB_PRODIGAL = re.compile(r"^(\S+)\s+#\s+(\d+)\s+#\s+(\d+)\s+#\s+(-?1)")
SUFIXO = re.compile(r"^(.*)_(\d+)$")


def le_headers(c):
    """Devolve [(contig, ordem, id)] e diz de onde veio a coordenada."""
    brutos = []
    for ln in open(c, encoding="utf-8", errors="replace"):
        if ln.startswith(">"):
            brutos.append(ln[1:].rstrip("\n"))
    if not brutos:
        return [], "vazio"
    m = CAB_PRODIGAL.match(brutos[0])
    if m:
        saida = []
        for h in brutos:
            m = CAB_PRODIGAL.match(h)
            if not m:
                continue
            ident = m.group(1)
            s = SUFIXO.match(ident)
            contig = s.group(1) if s else ident
            saida.append((contig, int(m.group(2)), ident))
        return saida, "coordenada do Prodigal"
    # sem coordenada: usa o sufixo numerico, que o Prodigal e o PGAP numeram
    # em ordem ao longo do contig
    saida, ok = [], 0
    for h in brutos:
        ident = h.split()[0]
        s = SUFIXO.match(ident)
        if s:
            saida.append((s.group(1), int(s.group(2)), ident))
            ok += 1
        else:
            saida.append((ident, 0, ident))
    if ok < 0.8 * len(brutos):
        return saida, "SEM ORDEM CONFIAVEL"
    return saida, "sufixo numerico do identificador"


def com_ko(a):
    """{id_proteina: KO} para os genes anotados."""
    arqs = [x for pat in (a + "*", chave(a)[:9] + "*")
            for x in glob.glob(os.path.join(KOFAM, pat)) if os.path.isfile(x)]
    if not arqs:
        return None
    g = {}
    for x in arqs:
        for ln in open(x, encoding="utf-8", errors="replace"):
            if ln.startswith("*"):
                p = ln.rstrip("\n").split("\t")
                if len(p) > 2 and p[1].strip() and p[2].strip():
                    g.setdefault(p[1].strip(), p[2].strip())
    return g


# ---------------------------------------------------------------- corridas
def conta_corridas(lab, brk):
    """Numero de corridas de 1 em lab, com brk[i]=True iniciando novo contig."""
    n, r = len(lab), 0
    for i in range(n):
        if lab[i] and (brk[i] or not lab[i - 1]):
            r += 1
    return r


def conta_corridas_np(lab, brk):
    ini = lab & (brk | ~np.concatenate(([True], lab[:-1])))
    return int(ini.sum())


def mede_np(lab, brk, minimo):
    """(corridas, genes_em_ilha) vetorizado."""
    ini = lab & (brk | ~np.concatenate(([True], lab[:-1])))
    r = int(ini.sum())
    if r == 0:
        return 0, 0
    runid = np.cumsum(ini)
    comp = np.bincount(runid[lab])[1:]
    return r, int(comp[comp >= minimo].sum())


def mede_py(lab, brk, minimo):
    n, r, em = len(lab), 0, 0
    i = 0
    while i < n:
        if lab[i] and (brk[i] or not lab[i - 1]):
            r += 1
            j = i
            while j + 1 < n and lab[j + 1] and not brk[j + 1]:
                j += 1
            if j - i + 1 >= minimo:
                em += j - i + 1
            i = j + 1
        else:
            i += 1
    return r, em


def flancos_np(arr, brk, nxt_brk, minimo, nko):
    """Contagem por KO dos genes anotados que ladeiam ilhas.

    arr: -1 nos genes dark, indice do KO nos anotados.
    Como a ilha e uma corrida MAXIMA de dark, o gene imediatamente antes do
    inicio e o imediatamente depois do fim ja sao anotados, a nao ser que a
    ilha toque a borda do contig.
    """
    lab = arr < 0
    ini = lab & (brk | ~np.concatenate(([True], lab[:-1])))
    f = lab & (nxt_brk | ~np.concatenate((lab[1:], [False])))
    ini_i, fim_i = np.flatnonzero(ini), np.flatnonzero(f)
    if ini_i.size == 0:
        return np.zeros(nko, dtype=np.int64)
    manter = (fim_i - ini_i + 1) >= minimo
    a, b = ini_i[manter], fim_i[manter]
    acima = a[(a > 0) & ~brk[a]] - 1
    abaixo = b[~nxt_brk[b]] + 1
    v = arr[np.concatenate((acima, abaixo))] if (acima.size or abaixo.size) \
        else np.empty(0, dtype=arr.dtype)
    v = v[v >= 0]
    return np.bincount(v, minlength=nko)


def nulo_flancos(arr, brk, nxt_brk, minimo, nko, perm):
    """Media e variancia por KO da contagem de flancos sob permutacao.

    Permuta o vetor inteiro, identidade de KO junto: o nulo e 'este KO ladeia
    ilha mais do que um gene qualquer da mesma abundancia ladearia'. A dupla
    contagem de um anotado solitario entre duas ilhas tambem acontece no nulo,
    entao ela se cancela, que e o problema da razao sobre abundancia.
    """
    soma = np.zeros(nko)
    soma2 = np.zeros(nko)
    for _ in range(perm):
        c = flancos_np(np.random.permutation(arr), brk, nxt_brk, minimo, nko)
        soma += c
        soma2 += c.astype(float) ** 2
    media = soma / perm
    var = np.maximum(soma2 / perm - media ** 2, 0.0) * perm / max(1, perm - 1)
    return media, var


def nulo(lab, brk, perm, minimo):
    """Media e desvio de (corridas, genes em ilha) sob permutacao."""
    if np is not None:
        lab = np.asarray(lab, dtype=bool)
        brk = np.asarray(brk, dtype=bool)
        a = np.empty((perm, 2))
        for p in range(perm):
            a[p] = mede_np(np.random.permutation(lab), brk, minimo)
    else:
        a = []
        emb = list(lab)
        for p in range(perm):
            random.shuffle(emb)
            a.append(mede_py(emb, brk, minimo))
        a = [[row[0] for row in a], [row[1] for row in a]]
        a = list(zip(*a))
        import statistics
        return [(statistics.mean(c), statistics.pstdev(c)) for c in zip(*a)]
    return [(float(a[:, j].mean()),
             float(a[:, j].std(ddof=1)) if perm > 1 else 0.0) for j in (0, 1)]


def spearman(x, y):
    n = len(x)
    if n < 4:
        return None, None

    def posto(v):
        o = sorted(range(n), key=lambda i: v[i])
        r = [0.0] * n
        i = 0
        while i < n:
            j = i
            while j + 1 < n and v[o[j + 1]] == v[o[i]]:
                j += 1
            med = (i + j) / 2.0 + 1.0
            for k in range(i, j + 1):
                r[o[k]] = med
            i = j + 1
        return r

    rx, ry = posto(x), posto(y)
    mx, my = sum(rx) / n, sum(ry) / n
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    dx = sum((a - mx) ** 2 for a in rx) ** 0.5
    dy = sum((b - my) ** 2 for b in ry) ** 0.5
    if dx == 0 or dy == 0:
        return None, None
    rho = num / (dx * dy)
    if 1 - rho ** 2 < 1e-9:          # rho = +-1: t diverge, nao imprima lixo
        return rho, float("inf") if rho > 0 else float("-inf")
    t = rho * ((n - 2) / (1 - rho ** 2)) ** 0.5
    return rho, t


# ---------------------------------------------------------------- alvos
if LISTA:
    alvos = [a.strip() for a in LISTA.split(",") if a.strip()]
else:
    alvos = sorted(os.path.basename(x)[:-4]
                   for x in glob.glob(os.path.join(FAA, "*.faa")))
if not alvos:
    fim("nenhum .faa em %s" % FAA)
print(">> %d genomas" % len(alvos))
if TAB_MB:
    print("   --sizes:")
MB = le_mb_varios(TAB_MB)
if TAB_MB and not MB:
    print("   --sizes: nenhuma tabela rendeu tamanho. Sem eixo de Mb e sem")
    print("   comparacao por grupo; o resto da analise corre igual.")
elif TAB_MB:
    comum = sum(1 for a in alvos if nucleo(a) in MB)
    print("   --sizes: %d de %d genomas desta corrida tem tamanho"
          % (comum, len(alvos)))
    if comum == 0:
        print("   AS CHAVES NAO CASAM. Exemplos lado a lado:")
        for i in range(3):
            k1 = sorted(MB)[i] if len(MB) > i else "-"
            k2 = nucleo(alvos[i]) if len(alvos) > i else "-"
            print("     tabela: %-22s   nucleo do .faa: %s" % (k1, k2))
        print("   A chave e a acessao GCA/GCF extraida da coluna de acessao;")
        print("   o nome do .faa tem de conter a mesma acessao.")

# -------------------------------------------------------------- grupos
GRUPO, LIM = {}, None
if (GEN_GRA or GEN_PEQ) and MB:
    # cada lado pode vir de genero ou de Mb, de forma independente: nenhum
    # genero expandido tem n suficiente, entao o uso tipico e grande por Mb
    # contra um genero reduzido nomeado.
    vals = sorted(MB[nucleo(a)] for a in alvos if nucleo(a) in MB)
    if "," in CORTE:
        lo, hi = [float(x) for x in CORTE.split(",")[:2]]
    elif CORTE:
        lo = hi = float(CORTE)
    else:
        lo, hi = 5.0, 7.0
    for a in alvos:
        g = GENERO.get(nucleo(a) or "")
        v = MB.get(nucleo(a))
        if GEN_GRA:
            ehg = g in GEN_GRA
        else:
            ehg = v is not None and v >= hi
        if GEN_PEQ:
            ehp = g in GEN_PEQ
        else:
            ehp = v is not None and v <= lo
        if ehg and not ehp:
            GRUPO[a] = "grande"
        elif ehp and not ehg:
            GRUPO[a] = "pequeno"
    print("   grupos: %d grandes (%s), %d pequenos (%s)"
          % (sum(1 for v in GRUPO.values() if v == "grande"),
             ",".join(GEN_GRA) if GEN_GRA else ">= %.1f Mb" % hi,
             sum(1 for v in GRUPO.values() if v == "pequeno"),
             ",".join(GEN_PEQ) if GEN_PEQ else "<= %.1f Mb" % lo))
elif MB:
    vals = sorted(MB[nucleo(a)] for a in alvos if nucleo(a) in MB)
    if vals:
        if "," in CORTE:
            lo, hi = [float(x) for x in CORTE.split(",")[:2]]
        elif CORTE:
            lo = hi = float(CORTE)
        else:
            lo = hi = vals[len(vals) // 2]
        LIM = (lo, hi)
        for a in alvos:
            v = MB.get(nucleo(a))
            if v is None:
                continue
            if v >= hi:
                GRUPO[a] = "grande"
            elif v <= lo:
                GRUPO[a] = "pequeno"
        ng = sum(1 for g in GRUPO.values() if g == "grande")
        npq = sum(1 for g in GRUPO.values() if g == "pequeno")
        print("   grupos: %d grandes (>= %.2f Mb), %d pequenos (<= %.2f Mb), "
              "%d no meio ou sem tamanho"
              % (ng, hi, npq, lo, len(alvos) - ng - npq))
        if ng < 5 or npq < 5:
            print("   AVISO: grupo pequeno demais, a comparacao nao vale")

linhas, ilhas_tsv = [], []
flanco_tot = defaultdict(int)
fundo_tot = defaultdict(int)
fl_esp = defaultdict(float)     # esperado por permutacao, somado nos genomas
fl_var = defaultdict(float)     # variancia, idem (permutacoes independentes)
sem_nulo = [0]
n_genomas = defaultdict(int)    # em quantos genomas o KO ladeia ilha
# por grupo de tamanho
g_obs = {"grande": defaultdict(int), "pequeno": defaultdict(int)}
g_esp = {"grande": defaultdict(float), "pequeno": defaultdict(float)}
g_var = {"grande": defaultdict(float), "pequeno": defaultdict(float)}
g_prev = {"grande": defaultdict(int), "pequeno": defaultdict(int)}
g_pres = {"grande": defaultdict(int), "pequeno": defaultdict(int)}
g_n = defaultdict(int)
avisos = set()

for a in alvos:
    faa = os.path.join(FAA, a + ".faa")
    if not os.path.exists(faa):
        continue
    ko = com_ko(a)
    if not ko:
        continue
    genes, origem = le_headers(faa)
    if not genes:
        continue
    if origem == "SEM ORDEM CONFIAVEL":
        avisos.add(a)
        continue
    if MIN_CONTIG > 1:
        conta = {}
        for g in genes:
            conta[g[0]] = conta.get(g[0], 0) + 1
        genes = [g for g in genes if conta[g[0]] >= MIN_CONTIG]
        if not genes:
            continue
    genes.sort(key=lambda g: (g[0], g[1]))
    lab = [0 if g[2] in ko else 1 for g in genes]          # 1 = dark
    brk = [True] + [genes[i][0] != genes[i - 1][0] for i in range(1, len(genes))]
    n, k = len(lab), sum(lab)
    if k < 10 or k == n:
        continue

    obs = conta_corridas(lab, brk)
    (esp, sd), (esp_ilha, sd_ilha) = nulo(lab, brk, PERM, MIN_ILHA)
    z = (obs - esp) / sd if sd > 0 else None

    # ilhas
    ilhas, i = [], 0
    while i < n:
        if lab[i] and (brk[i] or not lab[i - 1]):
            j = i
            while j + 1 < n and lab[j + 1] and not brk[j + 1]:
                j += 1
            if j - i + 1 >= MIN_ILHA:
                ilhas.append((i, j))
            i = j + 1
        else:
            i += 1
    em_ilha = sum(j - i + 1 for i, j in ilhas)
    maior = max((j - i + 1 for i, j in ilhas), default=0)

    # flancos anotados das ilhas
    for i, j in ilhas:
        ant = prox = ""
        p = i - 1
        while p >= 0 and not brk[p + 1]:
            if not lab[p]:
                ant = ko.get(genes[p][2], "")
                break
            p -= 1
        p = j + 1
        while p < n and not brk[p]:
            if not lab[p]:
                prox = ko.get(genes[p][2], "")
                break
            p += 1
        for f in (ant, prox):
            if f:
                flanco_tot[f] += 1
        ilhas_tsv.append({
            "Accession": a, "Contig": genes[i][0],
            "Island size (genes)": j - i + 1,
            "Upstream KO": ant, "Downstream KO": prox,
            "First gene": genes[i][2], "Last gene": genes[j][2]})
    for g in genes:
        if g[2] in ko:
            fundo_tot[ko[g[2]]] += 1

    # nulo por permutacao para os flancos deste genoma
    if np is not None:
        kos_loc = sorted({ko[g[2]] for g in genes if g[2] in ko})
        if kos_loc:
            pos = {q: i for i, q in enumerate(kos_loc)}
            arr = np.fromiter(
                (pos[ko[g[2]]] if g[2] in ko else -1 for g in genes),
                dtype=np.int64, count=len(genes))
            bk = np.asarray(brk, dtype=bool)
            nbk = np.concatenate((bk[1:], [True]))
            med, var = nulo_flancos(arr, bk, nbk, MIN_ILHA, len(kos_loc), PERM)
            vis = flancos_np(arr, bk, nbk, MIN_ILHA, len(kos_loc))
            gr = GRUPO.get(a)
            if gr:
                g_n[gr] += 1
                for q in kos_loc:          # portador: tem o KO, ladeando ou nao
                    g_pres[gr][q] += 1
            for i, q in enumerate(kos_loc):
                fl_esp[q] += med[i]
                fl_var[q] += var[i]
                if vis[i]:
                    n_genomas[q] += 1
                if gr:
                    g_obs[gr][q] += int(vis[i])
                    g_esp[gr][q] += med[i]
                    g_var[gr][q] += var[i]
                    if vis[i]:
                        g_prev[gr][q] += 1
    else:
        sem_nulo[0] += 1

    contigs = {}
    for g in genes:
        contigs[g[0]] = contigs.get(g[0], 0) + 1
    cg = sorted(contigs.values())
    linhas.append({
        "Accession": a, "Proteins": n, "Size Mb": MB.get(nucleo(a)),
        "Dark genes": k,
        "Pct dark": 100.0 * k / n, "Observed runs": obs,
        "Expected runs": esp, "z": z, "Islands": len(ilhas),
        "Genes in islands": em_ilha,
        "Pct dark in islands": 100.0 * em_ilha / k,
        "Expected pct in islands": 100.0 * esp_ilha / k,
        "Island excess (pp)": 100.0 * (em_ilha - esp_ilha) / k,
        "Island z": ((em_ilha - esp_ilha) / sd_ilha) if sd_ilha > 0 else None,
        "Run ratio obs/exp": (obs / esp) if esp > 0 else None,
        "Contigs": len(contigs),
        "Median genes per contig": cg[len(cg) // 2],
        "Largest island": maior})

if avisos:
    print("   %d genoma(s) sem ordem confiavel nos headers, deixados de fora: %s"
          % (len(avisos), ", ".join(sorted(avisos)[:5])))
if not linhas:
    fim("nenhum genoma utilizavel")

linhas.sort(key=lambda L: -L["Proteins"])
print("\n%-18s %6s %6s %7s %7s %8s %8s %8s %6s" % (
    "genoma", "prot", "%dark", "obs/esp", "z corr", "%ilha", "%ilha esp",
    "excesso", "ctg"))
for L in linhas[:40]:
    print("%-18s %6d %5.1f%% %7s %7s %7.1f%% %8.1f%% %+7.1f %6d" % (
        L["Accession"], L["Proteins"], L["Pct dark"],
        ("%.3f" % L["Run ratio obs/exp"]) if L["Run ratio obs/exp"] else "-",
        ("%+.1f" % L["z"]) if L["z"] is not None else "-",
        L["Pct dark in islands"], L["Expected pct in islands"],
        L["Island excess (pp)"], L["Median genes per contig"]))
if len(linhas) > 40:
    print("   (%d genomas a mais no TSV)" % (len(linhas) - 40))

# ------------------------------------------------------- o teste do tamanho
print("\n-- contiguidade: existe? --")
rz = [L["z"] for L in linhas if L["z"] is not None]
rr = [L["Run ratio obs/exp"] for L in linhas if L["Run ratio obs/exp"]]
if rz:
    rz.sort()
    neg = sum(1 for z in rz if z < -2)
    print("   corridas: %d de %d genomas com z < -2 (blocos acima do acaso)"
          % (neg, len(rz)))
    print("   z mediano %+.1f, faixa %+.1f a %+.1f" % (
        rz[len(rz) // 2], rz[0], rz[-1]))
if rr:
    rr_s = sorted(rr)
    print("   razao obs/esp mediana %.3f, faixa %.3f a %.3f" % (
        rr_s[len(rr_s) // 2], rr_s[0], rr_s[-1]))

print("\n-- o teste que decide: a contiguidade depende do tamanho? --")
print("   A UNICA metrica valida aqui e a razao obs/esp de corridas.")
print("   As outras duas foram testadas contra dados simulados com")
print("   contiguidade IDENTICA e fracao de dark variando com o tamanho,")
print("   como nestes genomas, e as duas inventaram correlacao forte:")
print("   a fracao bruta sobe junto com a fracao de dark; o excesso em")
print("   pontos tem TETO, porque com 74% de dark o nulo ja enche 71% das")
print("   ilhas e sobra pouca margem, enquanto com 62% sobra muita.")
print("   A razao obs/esp passou nos dois testes. Use so ela.")
com_mb = sum(1 for L in linhas if L["Size Mb"])
if com_mb >= 0.8 * len(linhas):
    EIXO, ROT_EIXO = "Size Mb", "tamanho (Mb)"
else:
    EIXO, ROT_EIXO = "Proteins", "proteinas contadas"
    if TAB_MB:
        print("   so %d de %d genomas com Mb: eixo volta para a contagem"
              % (com_mb, len(linhas)))
if MIN_CONTIG > 1 and EIXO == "Proteins":
    print("   AVISO: com --min-contig a contagem de proteinas nao mede")
    print("   tamanho (genes em contig curto sairam). Passe --sizes com a")
    print("   tabela de tips para o eixo ficar correto.")
print("   eixo de tamanho: %s" % ROT_EIXO)
# so genomas COM tamanho: preencher com zero os sem tamanho muda o rho
# (na versao anterior dava +0.017 aqui e +0.196 no bloco de leitura)
com_eixo = [L for L in linhas if L[EIXO]]
if len(com_eixo) < len(linhas):
    print("   %d de %d genomas entram no teste (os sem tamanho ficam fora)"
          % (len(com_eixo), len(linhas)))
x = [L[EIXO] for L in com_eixo]
for rot, chave_y in (("razao obs/esp de corridas  <== ESTA", "Run ratio obs/exp"),
                     ("fracao bruta em ilha  (nao use)    ", "Pct dark in islands"),
                     ("excesso em pontos     (nao use)    ", "Island excess (pp)")):
    y = [L[chave_y] for L in com_eixo]
    if any(v is None for v in y):
        par = [(xx, yy) for xx, yy in zip(x, y) if yy is not None]
        xs, ys = [p[0] for p in par], [p[1] for p in par]
    else:
        xs, ys = x, y
    rho, t = spearman(xs, ys)
    if rho is not None:
        print("   %s  rho = %+.3f  (n = %d, t = %+.2f)" % (rot, rho, len(xs), t))

par = [(L[EIXO], L["Run ratio obs/exp"], L["Pct dark"],
        L["Median genes per contig"]) for L in linhas
       if L["Run ratio obs/exp"] is not None and L[EIXO]]
xs = [q[0] for q in par]
ys = [q[1] for q in par]
rho, t = spearman(xs, ys)
if rho is not None:
    print("\n   Leitura da razao obs/esp:")
    if rho < -0.3:
        print("   -> razao CAI com o tamanho (mais contiguidade no genoma")
        print("      maior, porque razao menor = mais blocos). Apoia")
        print("      aquisicao em cassete e da um contraste real entre grupos.")
    elif rho > 0.3:
        print("   -> razao SOBE com o tamanho: sao os genomas reduzidos que")
        print("      concentram seus genes dark em blocos.")
    elif abs(rho) >= 0.15:
        lado = ("menos" if rho > 0 else "mais")
        print("   -> TENDENCIA FRACA (rho = %+.3f): genoma maior com os genes" % rho)
        print("      dark %s agrupados. Nao sustenta aquisicao em cassete," % lado)
        print("      e nao e forte o bastante para virar afirmacao central.")
        print("      Escreva como ausencia de apoio, com a direcao citada.")
    else:
        print("   -> contiguidade INDEPENDENTE do tamanho (rho = %+.3f)." % rho)
        print("      Os genes dark estao em blocos em toda a ordem, na mesma")
        print("      medida nos expandidos e nos reduzidos. A arquitetura e")
        print("      propriedade da ordem, nao aquisicao dos expandidos: por")
        print("      este caminho nao sai contraste entre os dois grupos.")
    # os dois confundidores que restam, so como controle
    r1, _ = spearman([q[2] for q in par], ys)
    r2, _ = spearman([q[3] for q in par], ys)
    if r1 is not None:
        print("   controle, razao x %%dark:                 rho = %+.3f" % r1)
    if r2 is not None:
        print("   controle, razao x genes/contig mediano:  rho = %+.3f" % r2)
    print("   Se algum controle passar de |0.3|, confirme com --min-contig 30:")
    print("   contig curto trunca corrida e imita dispersao.")
    # comparacao direta entre os extremos, que nao depende de correlacao
    m = max(5, len(par) // 5)
    gr = sorted(par, key=lambda q: -q[0])
    a_, b_ = sorted(q[1] for q in gr[:m]), sorted(q[1] for q in gr[-m:])
    print("   %d maiores: razao mediana %.3f | %d menores: %.3f"
          % (m, a_[len(a_) // 2], m, b_[len(b_) // 2]))

# ------------------------------------------------------------ flancos
def nomes_ko():
    """{KO: nome} do cache em ~/db/kegg, baixando uma vez se faltar."""
    cache = os.environ.get("KEGG_DIR", os.path.join(CASA, "db", "kegg"))
    arq = os.path.join(cache, "ko_list.txt")
    if not os.path.exists(arq):
        try:
            os.makedirs(cache, exist_ok=True)
            import urllib.request
            urllib.request.urlretrieve("https://rest.kegg.jp/list/ko", arq)
        except Exception as e:
            print("   sem nomes de KO (%s)" % type(e).__name__)
            return {}
    d = {}
    for ln in open(arq, encoding="utf-8", errors="replace"):
        p = ln.rstrip("\n").split("\t")
        if len(p) > 1:
            d[p[0].replace("ko:", "")] = p[1]
    return d


if flanco_tot:
    NOME = nomes_ko()
    fundo_n = sum(fundo_tot.values()) or 1
    flanco_n = sum(flanco_tot.values()) or 1
    def zperm(koid, c):
        v = fl_var.get(koid, 0.0)
        if v <= 0:
            return None
        return (c - fl_esp.get(koid, 0.0)) / v ** 0.5

    tem_nulo = bool(fl_var)
    if tem_nulo:
        ordem = sorted(flanco_tot.items(),
                       key=lambda kv: -(zperm(kv[0], kv[1]) or -99))
    else:
        ordem = sorted(flanco_tot.items(), key=lambda kv: -kv[1])

    print("\n-- KOs que mais flanqueiam ilhas dark (>= %d genes) --" % MIN_ILHA)
    if tem_nulo:
        print("   esperado e z vem de %d permutacoes por genoma, com a" % PERM)
        print("   identidade do KO permutada junto. A razao sobre abundancia")
        print("   fica ao lado so para comparacao: ela tem teto de 2x, porque")
        print("   um anotado solitario entre duas ilhas conta como flanco duas")
        print("   vezes. No nulo isso tambem acontece, entao se cancela.")
    print("   %-8s %6s %9s %7s %6s %6s  %s" % (
        "KO", "flanco", "esp.perm", "z perm", "razao", "genom", "nome"))
    mostrados = 0
    for koid, c in ordem:
        if mostrados >= 30 or c < 5:
            break
        z = zperm(koid, c) if tem_nulo else None
        esp_ab = fundo_tot.get(koid, 0) / fundo_n * flanco_n
        if z is None and esp_ab < 1.0:
            continue
        nm = NOME.get(koid, "")
        if len(nm) > 46:
            nm = nm[:43] + "..."
        print("   %-8s %6d %9.1f %7s %6s %6d  %s" % (
            koid, c, fl_esp.get(koid, float("nan")) if tem_nulo else esp_ab,
            ("%+.1f" % z) if z is not None else "-",
            ("%.1fx" % (c / esp_ab)) if esp_ab > 0.3 else "-",
            n_genomas.get(koid, 0), nm))
        mostrados += 1
    if not mostrados:
        print("   nenhum KO com flanco >= 5")
    print("   Com %d KOs testados, |z| acima de ~4.2 resiste a Bonferroni."
          % len(ordem))
    if not tem_nulo:
        print("   SEM NULO (numpy ausente): a coluna 'esper' e abundancia e o")
        print("   teto de 2x vale. Leia so os que passam de 2x.")
    if sem_nulo[0]:
        print("   %d genoma(s) ficaram fora do nulo de flancos" % sem_nulo[0])
    print("   Depletados importam tanto quanto enriquecidos: z muito negativo")
    print("   e KO que evita a vizinhanca das ilhas.")
    if tem_nulo:
        dep = sorted(((zperm(q, c), q, c) for q, c in flanco_tot.items()
                      if c >= 20 and zperm(q, c) is not None
                      and zperm(q, c) < -2))[:8]
        if dep:
            print("   mais depletados: %s" % ", ".join(
                "%s (z %+.1f)" % (q, zz) for zz, q, c in dep))
        else:
            print("   nenhum KO depletado com z < -2 e >= 20 flancos.")

# ------------------------------------------------ o cargo difere por tamanho?
def zg(gr, q):
    v = g_var[gr].get(q, 0.0)
    if v <= 0:
        return None
    return (g_obs[gr][q] - g_esp[gr][q]) / v ** 0.5


if g_n.get("grande", 0) >= 5 and g_n.get("pequeno", 0) >= 5:
    print("\n-- o cargo das ilhas difere entre grande e pequeno? --")
    print("   A arquitetura ja se mostrou igual nos dois. Aqui a pergunta e")
    print("   outra: as ilhas CARREGAM a mesma coisa? Cada z e contra o nulo")
    print("   do seu proprio grupo, entao os dois sao comparaveis apesar do")
    print("   n diferente. A prevalencia (em quantos genomas o KO ladeia")
    print("   alguma ilha) sustenta afirmacao melhor que o z.")
    ng, npq = g_n["grande"], g_n["pequeno"]
    print("   n: %d grandes, %d pequenos." % (ng, npq), end=" ")
    if max(ng, npq) > 3 * min(ng, npq):
        print("DESEQUILIBRADO: o grupo maior")
        print("   passa muito mais KOs por Bonferroni so por ter mais genomas,")
        print("   entao NAO compare as contagens de 'so num grupo'. Compare a")
        print("   taxa entre portadores, que e o que esta tabela ordena.")
    else:
        print("")
    linhas_g = []
    for q in sorted(set(g_obs["grande"]) | set(g_obs["pequeno"])):
        za, zb = zg("grande", q), zg("pequeno", q)
        if za is None and zb is None:
            continue
        fa, fb = g_prev["grande"].get(q, 0), g_prev["pequeno"].get(q, 0)
        sa, sb = g_pres["grande"].get(q, 0), g_pres["pequeno"].get(q, 0)
        # taxa de flanqueamento ENTRE PORTADORES: tira o confundidor de
        # ausencia do gene, que e o que mais engana nesta tabela
        ta = 100.0 * fa / sa if sa else None
        tb = 100.0 * fb / sb if sb else None
        linhas_g.append((q, za, zb, fa, fb, sa, sb, ta, tb))

    forte = [L for L in linhas_g
             if (L[1] is not None and L[1] > 4.2) or (L[2] is not None and L[2] > 4.2)]
    comp = [L for L in forte if L[5] >= 5 and L[6] >= 5
            and L[7] is not None and L[8] is not None]

    # LINHA DE BASE: num genoma com 74% de genes dark quase todo anotado fica
    # na borda de alguma ilha; num com 55%, nao. Sem descontar isso a tabela
    # mede fracao anotada, nao cargo.
    base = {}
    for gr, i_s, i_t in (("grande", 5, 7), ("pequeno", 6, 8)):
        taxas = sorted(L[i_t] for L in linhas_g
                       if L[i_s] >= 5 and L[i_t] is not None)
        base[gr] = taxas[len(taxas) // 2] if taxas else 0.0
        if taxas:
            q1, q3 = taxas[len(taxas) // 4], taxas[3 * len(taxas) // 4]
            print("   linha de base %-8s: taxa mediana %.0f%% (quartis %.0f-%.0f%%,"
                  " %d KOs)" % (gr, base[gr], q1, q3, len(taxas)))
    delta = base["grande"] - base["pequeno"]
    print("   diferenca de base: %+.0f pontos. Toda a tabela abaixo esta" % delta)
    print("   deslocada disso; o que conta e o excesso SOBRE a propria base.")

    def ajust(L):
        return (L[7] - base["grande"]) - (L[8] - base["pequeno"])

    comp.sort(key=lambda L: -abs(ajust(L)))
    print("\n   A. CARGO: taxa de flanqueamento ENTRE PORTADORES, ja descontada")
    print("   a linha de base de cada grupo (>= 5 portadores dos dois lados,")
    print("   %d KOs). 'dif' e o excesso de um grupo sobre o outro depois do" % len(comp))
    print("   desconto: e esse o numero que significa cargo diferencial.")
    print("   RESSALVA: a taxa tem teto de 100%, e a base do grupo grande ja")
    print("   esta mais perto dele, entao 'dif' fica comprimido para KO perto")
    print("   de 100% nos dois lados. Leia 'dif' positivo grande como sinal;")
    print("   negativo pequeno perto do teto nao e sinal nenhum.")
    print("   %-8s %7s %7s %12s %12s %7s  %s" % (
        "KO", "z gran", "z peq", "gran fl/port", "peq fl/port", "dif", "nome"))
    for L in comp[:20]:
        q, za, zb, fa, fb, sa, sb, ta, tb = L
        nm = NOME.get(q, "")
        if len(nm) > 34:
            nm = nm[:31] + "..."
        print("   %-8s %7s %7s %4d/%-3d %3.0f%% %4d/%-3d %3.0f%% %+6.0f  %s" % (
            q, ("%+.1f" % za) if za is not None else "-",
            ("%+.1f" % zb) if zb is not None else "-",
            fa, sa, ta, fb, sb, tb, ajust(L), nm))

    # os que sao diferenca de PRESENCA, nao de cargo
    aus = [L for L in forte if L[5] >= max(3, int(0.6 * ng)) and L[6] <= 0.1 * npq]
    aus.sort(key=lambda L: -L[5])
    print("\n   B. PRESENCA, nao cargo: KO em >= 60% dos grandes e em <= 10%")
    print("   dos pequenos (%d KOs). Aqui a ilha nao tem como ser flanqueada" % len(aus))
    print("   no grupo pequeno porque o gene nao esta la. Isto e perda de gene")
    print("   na reducao, achado de outro capitulo, nao cargo de ilha.")
    for q, za, zb, fa, fb, sa, sb, ta, tb in aus[:15]:
        nm = NOME.get(q, "")
        if len(nm) > 38:
            nm = nm[:35] + "..."
        print("   %-8s portador %d/%d gran, %d/%d peq  %s"
              % (q, sa, ng, sb, npq, nm))
    if not aus:
        print("   nenhum.")
    import csv as _c2
    arq4 = "%s_flancos_grupos.tsv" % PREFIXO
    with open(arq4, "w", newline="", encoding="utf-8") as out:
        w = _c2.writer(out, delimiter="\t")
        w.writerow(["KO", "Name", "Flanks large", "Expected large", "z large",
                    "Genomes flanking large", "Genomes carrying large",
                    "Flank rate large", "Flanks small", "Expected small",
                    "z small", "Genomes flanking small",
                    "Genomes carrying small", "Flank rate small",
                    "Baseline-adjusted difference", "N large", "N small"])
        for q, za, zb, fa, fb, sa, sb, ta, tb in sorted(
                linhas_g, key=lambda L: -(L[1] or -99)):
            w.writerow([q, NOME.get(q, ""), g_obs["grande"].get(q, 0),
                        "%.2f" % g_esp["grande"].get(q, 0.0),
                        "%.2f" % za if za is not None else "", fa, sa,
                        "%.1f" % ta if ta is not None else "",
                        g_obs["pequeno"].get(q, 0),
                        "%.2f" % g_esp["pequeno"].get(q, 0.0),
                        "%.2f" % zb if zb is not None else "", fb, sb,
                        "%.1f" % tb if tb is not None else "",
                        "%.1f" % ((ta - base["grande"]) - (tb - base["pequeno"]))
                        if (ta is not None and tb is not None) else "",
                        ng, npq])
    print("   >> escrito %s (%d KOs)" % (arq4, len(linhas_g)))
elif MB:
    print("\n-- comparacao entre grupos nao feita: grupos pequenos demais --")

# ------------------------------------------------------------ saida
import csv
arq = "%s_vizinhanca.tsv" % PREFIXO
with open(arq, "w", newline="", encoding="utf-8") as out:
    cols = ["Accession", "Proteins", "Size Mb", "Dark genes", "Pct dark",
            "Observed runs",
            "Expected runs", "z", "Islands", "Genes in islands",
            "Pct dark in islands", "Largest island"]
    w = csv.DictWriter(out, fieldnames=cols, delimiter="\t")
    w.writeheader()
    for L in linhas:
        w.writerow({c: ("%.3f" % L[c] if isinstance(L[c], float)
                        else ("" if L[c] is None else L[c])) for c in cols})
print(">> escrito %s" % arq)

arq2 = "%s_ilhas.tsv" % PREFIXO
with open(arq2, "w", newline="", encoding="utf-8") as out:
    cols = ["Accession", "Contig", "Island size (genes)", "Upstream KO",
            "Downstream KO", "First gene", "Last gene"]
    w = csv.DictWriter(out, fieldnames=cols, delimiter="\t")
    w.writeheader()
    for L in ilhas_tsv:
        w.writerow(L)
print(">> escrito %s (%d ilhas)" % (arq2, len(ilhas_tsv)))

if flanco_tot:
    arq3 = "%s_flancos.tsv" % PREFIXO
    fundo_n = sum(fundo_tot.values()) or 1
    flanco_n = sum(flanco_tot.values()) or 1
    with open(arq3, "w", newline="", encoding="utf-8") as out:
        w = csv.writer(out, delimiter="\t")
        w.writerow(["KO", "Name", "Flanking islands", "Expected (permutation)",
                    "z (permutation)", "Expected (abundance)",
                    "Ratio (abundance)", "Genome copies", "Genomes"])
        for koid, c in sorted(flanco_tot.items(),
                              key=lambda kv: -(zperm(kv[0], kv[1]) or -99)
                              if fl_var else -kv[1]):
            esp = fundo_tot.get(koid, 0) / fundo_n * flanco_n
            z = zperm(koid, c) if fl_var else None
            w.writerow([koid, NOME.get(koid, ""), c,
                        "%.2f" % fl_esp[koid] if koid in fl_esp else "",
                        "%.2f" % z if z is not None else "",
                        "%.2f" % esp,
                        "%.3f" % (c / esp) if esp > 0 else "",
                        fundo_tot.get(koid, 0), n_genomas.get(koid, 0)])
    print(">> escrito %s (%d KOs)" % (arq3, len(flanco_tot)))
fim()
