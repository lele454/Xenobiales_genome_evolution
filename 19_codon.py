#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""19_codon.py -- vies de uso de codon como proxy de selecao eficaz (Ne).

A PERGUNTA. Por que os genomas expandiram. Duas explicacoes rivais: acumulo
de parafrase sob selecao fraca (populacao efetiva pequena, deriva domina) ou
expansao carregada por funcao sob selecao positiva. Este script mede a EFICACIA
da selecao translacional, que e o proxy padrao de Ne em bacteria.

COMO. Nc de Wright (numero efetivo de codons): 61 quando todo codon sinonimo e
usado igualmente, perto de 20 quando so um codon por aminoacido e usado. Mas Nc
sozinho depende do conteudo GC do genoma, que aqui varia de 53 a 63 por cento, e
isso inviabiliza comparar genomas pelo Nc absoluto.

A SAIDA e comparar, DENTRO de cada genoma, os genes de proteina ribossomal
(muito expressos, onde a selecao translacional age) com o conjunto de genes. Os
dois compartilham a mesma composicao de base, entao a DIFERENCA cancela o
confundidor de GC. Delta alto = selecao translacional eficaz = Ne grande.
Delta perto de zero = selecao translacional inoperante = Ne pequeno, deriva.

A PREDICAO QUE DISTINGUE AS HIPOTESES. Se a expansao for acumulo sob deriva, os
genomas expandidos terao delta MENOR que os reduzidos. Se for selecao, terao
delta igual ou maior. Em bacteria a associacao usual e a inversa da deriva
(genoma grande anda com ambiente variavel e selecao eficaz, e e a REDUCAO que
anda com populacao pequena), entao o resultado esperado pela literatura e delta
maior nos expandidos. Um delta menor nos expandidos seria o achado surpreendente.

CUSTO. Biblioteca padrao, minutos. Precisa das CDS em NUCLEOTIDEO (.ffn/.fna).

Uso:
    python3 19_codon.py <prefixo_saida> [--ffn DIR] [--kofam DIR]
            [--sizes TAB] [--corte-mb 5,7] [--gen-pequeno Bruticola]
            [--min-codons 80]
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
DARK = os.environ.get("XENOBIALES_DATA", "..")
BRU = os.environ.get("BRUTICOLA_DIR", os.path.join(DARK, "Bruticola"))
ACC = re.compile(r"GC[AF]_\d+\.\d+")
ACC_NU = re.compile(r"\d{6,}\.\d+")


def nucleo(x):
    m = ACC.search(x or "")
    if m:
        return m.group(0).split("_", 1)[1]
    m = ACC_NU.search(x or "")
    return m.group(0) if m else None


# ------------------------------------------------- codigo genetico (tabela 11)
BASES = "TCAG"
AAS = ("FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG")
CODON2AA = {}
i = 0
for b1 in BASES:
    for b2 in BASES:
        for b3 in BASES:
            CODON2AA[b1 + b2 + b3] = AAS[i]
            i += 1

FAMILIA = defaultdict(list)
for c, a in CODON2AA.items():
    if a != "*":
        FAMILIA[a].append(c)
# Met e Trp nao tem sinonimo; entram como os "2" fixos do Nc
GRAU = {}
for a, cs in FAMILIA.items():
    if a in ("M", "W"):
        continue
    GRAU[a] = len(cs)
CLASSES = {2: [a for a in GRAU if GRAU[a] == 2],
           3: [a for a in GRAU if GRAU[a] == 3],
           4: [a for a in GRAU if GRAU[a] == 4],
           6: [a for a in GRAU if GRAU[a] == 6]}
PESO = {2: 9, 3: 1, 4: 5, 6: 3}

argv = sys.argv[1:]


def opt(nome, padrao):
    if nome in argv:
        i = argv.index(nome)
        if len(argv) > i + 1:
            v = argv[i + 1]
            del argv[i:i + 2]
            return v
    return padrao


FFN = opt("--ffn", "")
KOFAM = os.path.expanduser(opt("--kofam", os.path.join(BRU, "anotacao_full", "kofam")))
TAB_MB = opt("--sizes", "")
CORTE = opt("--corte-mb", "5,7")
GEN_PEQ = [g.strip() for g in opt("--gen-pequeno", "").split(",") if g.strip()]
MIN_COD = int(opt("--min-codons", "80"))
argv = [a for a in argv if not a.startswith("--")]
if not argv:
    sys.exit(__doc__)
PREFIXO = argv[0]


def fim(msg=""):
    if msg:
        print(msg)
    print("=== 19_codon.py terminou ===")
    sys.exit(0)


# ------------------------------------------------------------ acha as CDS
def acha_ffn():
    if FFN:
        d = os.path.expanduser(FFN)
        return d if os.path.isdir(d) else None
    for sub in ("anotacao/ffn", "anotacao/cds", "anotacao_full/ffn",
                "anotacao/fna", "ffn", "cds"):
        for raiz in (BRU, os.path.join(DARK, "Other Xenobiales")):
            d = os.path.join(raiz, *sub.split("/"))
            if os.path.isdir(d) and glob.glob(os.path.join(d, "*.f*")):
                return d
    return None


DIR_FFN = acha_ffn()
if not DIR_FFN:
    print("Nao achei diretorio de CDS em nucleotideo. Procure com:")
    print('  find "${XENOBIALES_DATA:-..}" -maxdepth 4 -type d \\')
    print('       \\( -iname "*ffn*" -o -iname "*cds*" \\) | head')
    print("e passe --ffn CAMINHO. Sem CDS em nucleotideo nao ha como medir")
    print("uso de codon; o .faa nao serve.")
    fim()
print(">> CDS em %s" % DIR_FFN)


def le_fasta(c):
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


# ------------------------------------------------------------------- Nc
def nc_gene(seq):
    """Numero efetivo de codons de Wright (1990). None se nao der para medir."""
    seq = seq.upper().replace("U", "T")
    n = len(seq) // 3
    if n < MIN_COD:
        return None, None
    cont = defaultdict(lambda: defaultdict(int))
    gc3, n3 = 0, 0
    for i in range(0, n * 3, 3):
        c = seq[i:i + 3]
        a = CODON2AA.get(c)
        if a is None or a == "*":
            continue
        if a in GRAU:
            cont[a][c] += 1
        if c[2] in "GC":
            gc3 += 1
        n3 += 1
    if n3 == 0:
        return None, None
    # F medio de cada classe de degenerescencia
    fbar = {}
    for k, aas in CLASSES.items():
        fs = []
        for a in aas:
            d = cont.get(a)
            if not d:
                continue
            tot = sum(d.values())
            if tot <= 1:
                continue
            soma = sum((v / tot) ** 2 for v in d.values())
            f = (tot * soma - 1.0) / (tot - 1.0)
            if f > 0:
                fs.append(f)
        if fs:
            fbar[k] = sum(fs) / len(fs)
    if 2 not in fbar or 4 not in fbar:
        return None, None
    if 3 not in fbar:                      # Ile ausente: media de 2 e 4
        fbar[3] = (fbar[2] + fbar[4]) / 2.0
    if 6 not in fbar:
        fbar[6] = fbar[4]
    nc = 2.0 + sum(PESO[k] / fbar[k] for k in (2, 3, 4, 6))
    return min(nc, 61.0), 100.0 * gc3 / n3


# -------------------------------------------------- KOs de proteina ribossomal
def nomes_ko():
    arq = os.path.join(os.environ.get("KEGG_DIR", os.environ.get("KEGG_DIR", os.path.join(CASA, "db", "kegg"))), "ko_list.txt")
    if not os.path.exists(arq):
        try:
            os.makedirs(os.path.dirname(arq), exist_ok=True)
            import urllib.request
            urllib.request.urlretrieve("https://rest.kegg.jp/list/ko", arq)
        except Exception as e:
            print("   sem lista de KO (%s)" % type(e).__name__)
            return {}
    d = {}
    for ln in open(arq, encoding="utf-8", errors="replace"):
        p = ln.rstrip("\n").split("\t")
        if len(p) > 1:
            d[p[0].replace("ko:", "")] = p[1]
    return d


NOME = nomes_ko()
FORA = re.compile(r"methyltransferas|kinase|pseudouridin|acetyltransferas|"
                  r"maturation|assembly|biogenesis|chaperon|ligase|"
                  r"modification|GTPase|hydroxylas", re.I)
RIBO = {k for k, v in NOME.items()
        if re.search(r"ribosomal protein", v, re.I) and not FORA.search(v)}
print(">> %d KOs de proteina ribossomal na lista do KEGG" % len(RIBO))
if not RIBO:
    fim("sem a lista de KO nao da para identificar os genes ribossomais")


def ko_por_gene(a):
    arqs = [x for pat in (a + "*", (nucleo(a) or a)[:9] + "*")
            for x in glob.glob(os.path.join(KOFAM, pat)) if os.path.isfile(x)]
    g = {}
    for x in arqs:
        for ln in open(x, encoding="utf-8", errors="replace"):
            if ln.startswith("*"):
                p = ln.rstrip("\n").split("\t")
                if len(p) > 2 and p[1].strip() and p[2].strip():
                    g.setdefault(p[1].strip(), p[2].strip())
    return g


# ------------------------------------------------------------- tamanhos
def le_mb(caminho):
    if not caminho or not os.path.exists(caminho):
        return {}, {}
    with open(caminho, encoding="utf-8", errors="replace") as f:
        sep = "\t" if "\t" in f.readline() else ","
        f.seek(0)
        r = list(csv.DictReader(f, delimiter=sep))
    if not r:
        return {}, {}
    cols = [c for c in r[0].keys() if c]
    E = r"\bsize\b|\(mb\)|\bmb\b|\blength\b|\bcompleteness\b"
    ca = next((c for c in cols if re.search(r"access|assembl|genome", c, re.I)
               and not re.search(E, c, re.I)), None)
    cm = next((c for c in cols if re.search(r"correct", c, re.I)
               and re.search(r"\bsize\b|\bmb\b|\(mb\)", c, re.I)), None)
    cru = False
    if cm is None:
        cm = next((c for c in cols if re.fullmatch(r"\s*mb\s*", c, re.I)
                   or (re.search(r"\bsize\b", c, re.I)
                       and re.search(r"\bmb\b|\(mb\)", c, re.I))), None)
        cru = cm is not None
    cc = next((c for c in cols if re.search(r"completeness", c, re.I)), None) if cru else None
    cg = next((c for c in cols if re.fullmatch(r"\s*genus\s*", c, re.I)), None)
    if ca is None or cm is None:
        print("   --sizes: colunas nao reconhecidas: %s" % ", ".join(cols[:12]))
        return {}, {}
    mb, gen = {}, {}
    for L in r:
        k = nucleo(L.get(ca))
        if not k:
            continue
        try:
            v = float((L.get(cm) or "").replace(",", "."))
        except ValueError:
            continue
        if v <= 0:
            continue
        if cc:
            try:
                comp = float((L.get(cc) or "").replace(",", ".")) / 100.0
                if 0.3 < comp <= 1.0:
                    v = v / comp
            except ValueError:
                pass
        mb[k] = v
        if cg and (L.get(cg) or "").strip():
            gen[k] = L[cg].strip()
    print("   --sizes: %d tamanhos de '%s' / '%s'" % (len(mb), ca, cm))
    return mb, gen


MB, GENERO = le_mb(os.path.expanduser(TAB_MB))

alvos = sorted(set(
    os.path.basename(x).split(".f")[0] if not ACC.search(os.path.basename(x))
    else ACC.search(os.path.basename(x)).group(0)
    for x in glob.glob(os.path.join(DIR_FFN, "*.f*"))))
if not alvos:
    fim("nenhum arquivo de CDS em %s" % DIR_FFN)
print(">> %d genomas com CDS" % len(alvos))

lo, hi = (5.0, 7.0)
if "," in CORTE:
    lo, hi = [float(x) for x in CORTE.split(",")[:2]]
elif CORTE:
    lo = hi = float(CORTE)

GRUPO = {}
for a in alvos:
    k = nucleo(a) or ""
    v, g = MB.get(k), GENERO.get(k)
    if v is not None and v >= hi:
        GRUPO[a] = "grande"
    elif (GEN_PEQ and g in GEN_PEQ) or (not GEN_PEQ and v is not None and v <= lo):
        GRUPO[a] = "pequeno"
if MB:
    print(">> grupos: %d grandes (>= %.1f Mb), %d pequenos (%s)"
          % (sum(1 for x in GRUPO.values() if x == "grande"), hi,
             sum(1 for x in GRUPO.values() if x == "pequeno"),
             ",".join(GEN_PEQ) if GEN_PEQ else "<= %.1f Mb" % lo))


def mediana(v):
    v = sorted(v)
    if not v:
        return None
    n = len(v)
    return v[n // 2] if n % 2 else (v[n // 2 - 1] + v[n // 2]) / 2.0


linhas = []
for a in alvos:
    cands = glob.glob(os.path.join(DIR_FFN, a + ".f*")) or \
            glob.glob(os.path.join(DIR_FFN, "*" + (nucleo(a) or a) + "*.f*"))
    if not cands:
        continue
    ko = ko_por_gene(a)
    todos, ribo, gc3s = [], [], []
    for nome, seq in le_fasta(cands[0]):
        nc, gc3 = nc_gene(seq)
        if nc is None:
            continue
        todos.append(nc)
        gc3s.append(gc3)
        if ko.get(nome) in RIBO:
            ribo.append(nc)
    if len(todos) < 100 or len(ribo) < 8:
        print("   %s: %d genes, %d ribossomais -- insuficiente"
              % (a, len(todos), len(ribo)))
        continue
    m_t, m_r = mediana(todos), mediana(ribo)
    linhas.append({"Accession": a, "Size Mb": MB.get(nucleo(a) or ""),
                   "Genus": GENERO.get(nucleo(a) or "", ""),
                   "Group": GRUPO.get(a, ""), "Genes": len(todos),
                   "Ribosomal genes": len(ribo),
                   "ENc all (median)": m_t, "ENc ribosomal (median)": m_r,
                   "Delta ENc": m_t - m_r, "GC3 (median)": mediana(gc3s)})

if not linhas:
    fim("nenhum genoma utilizavel")

linhas.sort(key=lambda L: -(L["Size Mb"] or 0))
print("\n%-18s %7s %6s %6s %7s %7s %7s  %s" % (
    "genoma", "Mb", "genes", "ribo", "Nc tudo", "Nc ribo", "delta", "grupo"))
for L in linhas[:45]:
    print("%-18s %7s %6d %6d %7.2f %7.2f %+7.2f  %s" % (
        L["Accession"], ("%.2f" % L["Size Mb"]) if L["Size Mb"] else "-",
        L["Genes"], L["Ribosomal genes"], L["ENc all (median)"],
        L["ENc ribosomal (median)"], L["Delta ENc"], L["Group"]))
if len(linhas) > 45:
    print("   (%d genomas a mais no TSV)" % (len(linhas) - 45))

# ------------------------------------------------------------- o teste
print("\n-- selecao translacional e eficaz? --")
print("   delta = Nc mediano de todos os genes menos Nc mediano dos")
print("   ribossomais. Positivo = ribossomais mais enviesados = selecao")
print("   translacional atuando. Perto de zero = inoperante.")
ds = [L["Delta ENc"] for L in linhas]
print("   delta mediano na ordem: %+.2f (faixa %+.2f a %+.2f, n = %d)"
      % (mediana(ds), min(ds), max(ds), len(ds)))

gr = [L["Delta ENc"] for L in linhas if L["Group"] == "grande"]
pq = [L["Delta ENc"] for L in linhas if L["Group"] == "pequeno"]
if len(gr) >= 5 and len(pq) >= 5:
    print("\n   expandidos: delta mediano %+.2f (n = %d)" % (mediana(gr), len(gr)))
    print("   reduzidos:  delta mediano %+.2f (n = %d)" % (mediana(pq), len(pq)))
    # Mann-Whitney U normal aproximado
    todos_v = [(v, 0) for v in gr] + [(v, 1) for v in pq]
    todos_v.sort()
    postos, i = {}, 0
    vals = [v for v, _ in todos_v]
    rk = [0.0] * len(vals)
    while i < len(vals):
        j = i
        while j + 1 < len(vals) and vals[j + 1] == vals[i]:
            j += 1
        med = (i + j) / 2.0 + 1.0
        for k2 in range(i, j + 1):
            rk[k2] = med
        i = j + 1
    r1 = sum(rk[i] for i in range(len(todos_v)) if todos_v[i][1] == 0)
    n1, n2 = len(gr), len(pq)
    u1 = r1 - n1 * (n1 + 1) / 2.0
    mu = n1 * n2 / 2.0
    sd = (n1 * n2 * (n1 + n2 + 1) / 12.0) ** 0.5
    z = (u1 - mu) / sd if sd > 0 else 0.0
    print("   Mann-Whitney: U = %.0f, z = %+.2f" % (u1, z))
    print("\n   LEITURA:")
    if z < -1.96:
        print("   -> delta MENOR nos expandidos. Selecao translacional menos")
        print("      eficaz nos genomas grandes, compativel com Ne menor e")
        print("      acumulo sob deriva. E o contrario do padrao bacteriano")
        print("      usual, entao e um achado, e precisa de um segundo proxy")
        print("      (omega genomico) antes de virar afirmacao.")
    elif z > 1.96:
        print("   -> delta MAIOR nos expandidos. Selecao translacional mais")
        print("      eficaz nos grandes: Ne maior, nao deriva. A expansao")
        print("      NAO se explica por acumulo neutro; resta a via adaptativa")
        print("      (metabolismo secundario e o candidato medido).")
    else:
        print("   -> sem diferenca (|z| < 1.96). O proxy nao separa os grupos:")
        print("      nem apoia deriva nem a exclui. Com n pequeno isto e")
        print("      ausencia de poder, nao ausencia de efeito.")

# correlacao com o tamanho
par = [(L["Size Mb"], L["Delta ENc"]) for L in linhas if L["Size Mb"]]
if len(par) >= 8:
    n = len(par)

    def postos(v):
        o = sorted(range(n), key=lambda i: v[i])
        r = [0.0] * n
        i = 0
        while i < n:
            j = i
            while j + 1 < n and v[o[j + 1]] == v[o[i]]:
                j += 1
            for k2 in range(i, j + 1):
                r[o[k2]] = (i + j) / 2.0 + 1.0
            i = j + 1
        return r

    xs = [p[0] for p in par]
    ys = [p[1] for p in par]
    rx, ry = postos(xs), postos(ys)
    mx, my = sum(rx) / n, sum(ry) / n
    num = sum((p - mx) * (q - my) for p, q in zip(rx, ry))
    dx = sum((p - mx) ** 2 for p in rx) ** 0.5
    dy = sum((q - my) ** 2 for q in ry) ** 0.5
    if dx and dy:
        rho = num / (dx * dy)
        t = rho * ((n - 2) / max(1e-12, 1 - rho ** 2)) ** 0.5
        print("\n   delta x tamanho (Mb): Spearman rho = %+.3f (n = %d, t = %+.2f)"
              % (rho, n, t))

print("\n   CONFUNDIDOR A LEMBRAR: Nc absoluto depende do GC, por isso so o")
print("   delta dentro do genoma e comparavel entre genomas. Confira a coluna")
print("   GC3 no TSV: se os dois grupos tiverem GC3 muito diferente, mencione")
print("   isso ao escrever, mesmo com o delta cancelando a maior parte.")
print("   MAG fragmentado tem gene truncado; genes com menos de %d codons" % MIN_COD)
print("   ficaram de fora, o que ja remove a maior parte dos fragmentos.")

arq = "%s_codon.tsv" % PREFIXO
cols = ["Accession", "Genus", "Group", "Size Mb", "Genes", "Ribosomal genes",
        "ENc all (median)", "ENc ribosomal (median)", "Delta ENc", "GC3 (median)"]
with open(arq, "w", newline="", encoding="utf-8") as out:
    w = csv.DictWriter(out, fieldnames=cols, delimiter="\t")
    w.writeheader()
    for L in linhas:
        w.writerow({c: ("%.3f" % L[c] if isinstance(L[c], float)
                        else ("" if L[c] is None else L[c])) for c in cols})
print(">> escrito %s" % arq)
fim()
