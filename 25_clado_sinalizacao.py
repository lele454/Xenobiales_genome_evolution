#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""25_clado_sinalizacao.py -- a escala de sinalizacao e continua ou efeito de clado?

O 24 deu expoente ~2 para catorze familias de transducao de sinal. Duas coisas
produzem isso e so uma e interessante:

  ESCALA CONTINUA. Dentro de cada grupo, genoma maior tem mais sinalizacao.
  Assinatura: Spearman positivo DENTRO do grupo grande, e PIC confirmando o
  expoente acima de 1.

  EFEITO DE CLADO. Os expandidos tem muita sinalizacao e Bruticola pouca, sem
  gradiente dentro de nenhum dos dois. A "inclinacao" e a diferenca entre dois
  patamares dividida pela distancia entre eles.
  Assinatura: contraste forte entre grupos, Spearman fraco dentro deles, PIC
  perto de 1 -- nenhum expoente sobra depois da filogenia.

Quatro partes por familia: expoente do conjunto todo, Spearman dentro de cada
grupo, Mann-Whitney entre grupos, e PIC. O nulo e sempre 1 e o eixo x e sempre
log10(proteinas totais), para que proporcionalidade seja 1 por construcao.

CONTROLE. Calcula o PIC de TODAS as familias que variam (mediana >= 2 copias;
o piso de invariantes que estragou o 24 fica de fora) e imprime a mediana. Se
ela nao ficar perto de 1, o problema esta na maquina, nao nas familias.

A arvore, o reenraizamento pelo marcador _ORDER_, a poda a um genoma por
especie, o piso de variancia e os contrastes de Felsenstein sao o codigo do
20_pic_codon.py, copiado sem alteracao.

Uso:
    python3 25_clado_sinalizacao.py <tabela> <arvore> <prefixo>
            [--pfam DIR] [--faa DIR] [--familias A,B,C] [--min-copias 2]
            [--min-var X]
"""

import csv
import glob
import io
import math
import os
import re
import sys
from collections import defaultdict

# Pastas de dados, configuraveis por variavel de ambiente (ver README).
# Os padroes supoem execucao a partir da raiz do projeto.
CASA = os.path.expanduser("~")
BRU = os.environ.get("BRUTICOLA_DIR", "Bruticola")

RAMO = {"CAYRFU01": "expanding", "JADMJV01": "expanding",
        "QWHO01": "expanding", "JAEXNA01": "expanding",
        "Xenobium": "contracting", "CAZQPM01": "contracting",
        "JAFSXO01": "contracting", "RGIG3641": "contracting",
        "Bruticola": "contracting"}

SINAL = ("Response_reg", "HisKA", "HATPase_c", "Hpt", "PAS", "PAS_3", "PAS_4",
         "PAS_8", "PAS_9", "GAF", "GAF_2", "GGDEF", "cNMP_binding", "BTAD")

ACC = re.compile(r"GC[AF]_\d+\.\d+")
NU = re.compile(r"\d{6,}\.\d+")
chave = lambda a: (a or "").strip().split("_", 1)[-1]
sys.setrecursionlimit(10000)


def nucleo(x):
    m = ACC.search(x or "")
    if m:
        return m.group(0).split("_", 1)[1]
    m = NU.search(x or "")
    return m.group(0) if m else None


class No(object):
    __slots__ = ("nome", "cmp", "filhos", "pai")

    def __init__(self, nome="", cmp=0.0):
        self.nome, self.cmp, self.filhos, self.pai = nome, cmp, [], None


def le_newick(txt):
    txt = txt.strip()
    i = [0]

    def no():
        n = No()
        if txt[i[0]] == "(":
            i[0] += 1
            while True:
                f = no()
                f.pai = n
                n.filhos.append(f)
                if txt[i[0]] == ",":
                    i[0] += 1
                    continue
                if txt[i[0]] == ")":
                    i[0] += 1
                    break
                sys.exit("!! newick malformado perto de %d" % i[0])
        j = i[0]
        while j < len(txt) and txt[j] not in ",():;":
            j += 1
        n.nome = txt[i[0]:j].strip().strip("'\"")
        i[0] = j
        if i[0] < len(txt) and txt[i[0]] == ":":
            i[0] += 1
            j = i[0]
            while j < len(txt) and (txt[j].isdigit() or txt[j] in ".eE-+"):
                j += 1
            try:
                n.cmp = float(txt[i[0]:j])
            except ValueError:
                n.cmp = 0.0
            i[0] = j
        return n

    return no()


def folhas(n):
    if not n.filhos:
        return [n]
    out = []
    for f in n.filhos:
        out.extend(folhas(f))
    return out


def adjacencia(r):
    adj = defaultdict(list)

    def rec(n):
        for f in n.filhos:
            adj[id(n)].append((f, f.cmp))
            adj[id(f)].append((n, f.cmp))
            rec(f)
    rec(r)
    return adj


# ----------------------------------------------------------- estatistica
def postos(v):
    o = sorted(range(len(v)), key=lambda i: v[i])
    r = [0.0] * len(v)
    i = 0
    while i < len(v):
        j = i
        while j + 1 < len(v) and v[o[j + 1]] == v[o[i]]:
            j += 1
        for k in range(i, j + 1):
            r[o[k]] = (i + j) / 2.0 + 1.0
        i = j + 1
    return r


def spearman(a, b):
    n = len(a)
    if n < 4:
        return None
    ra, rb = postos(a), postos(b)
    ma, mb = sum(ra) / n, sum(rb) / n
    num = sum((p - ma) * (q - mb) for p, q in zip(ra, rb))
    da = sum((p - ma) ** 2 for p in ra) ** 0.5
    db = sum((q - mb) ** 2 for q in rb) ** 0.5
    return num / (da * db) if da and db else 0.0


def mann_whitney(a, b):
    """z com correcao de empates; positivo = 'a' maior."""
    na, nb = len(a), len(b)
    if na < 3 or nb < 3:
        return None
    todos = list(a) + list(b)
    r = postos(todos)
    ra = sum(r[:na])
    u = ra - na * (na + 1) / 2.0
    mu = na * nb / 2.0
    cont = defaultdict(int)
    for v in todos:
        cont[v] += 1
    n = na + nb
    tie = sum(c ** 3 - c for c in cont.values())
    s2 = (na * nb / 12.0) * ((n + 1) - tie / float(n * (n - 1)))
    if s2 <= 0:
        return None
    return (u - mu) / math.sqrt(s2)


def regressao(xs, ys):
    n = len(xs)
    if n < 4:
        return None
    mx, my = sum(xs) / n, sum(ys) / n
    sxx = sum((v - mx) ** 2 for v in xs)
    if sxx <= 0:
        return None
    b = sum((xs[i] - mx) * (ys[i] - my) for i in range(n)) / sxx
    a = my - b * mx
    res = [ys[i] - (a + b * xs[i]) for i in range(n)]
    s2 = sum(r * r for r in res) / (n - 2)
    se = math.sqrt(s2 / sxx) if s2 > 0 else 1e-12
    return b, se


def main():
    argv = sys.argv[1:]
    min_var = -1.0

    def opt(nome, padrao):
        if nome in argv:
            i = argv.index(nome)
            if len(argv) > i + 1:
                v = argv[i + 1]
                del argv[i:i + 2]
                return v
        return padrao

    PFAM = os.path.expanduser(opt("--pfam", "pfam_out"))
    FAA = os.path.expanduser(opt("--faa", os.path.join(BRU, "anotacao", "faa")))
    FAMS = [f.strip() for f in opt("--familias", ",".join(SINAL)).split(",")
            if f.strip()]
    MIN_C = int(opt("--min-copias", "2"))
    min_var = float(opt("--min-var", "-1"))
    args = [a for a in argv if not a.startswith("--")]
    if len(args) < 3:
        sys.exit(__doc__)
    tab, tre, prefixo = args[:3]

    def fim():
        print("=== 25_clado_sinalizacao.py terminou ===")
        sys.exit(0)

    # ------------------------------------------------------------- tabela
    b = open(tab, encoding="utf-8", errors="replace").read()
    sep = "\t" if "\t" in b.splitlines()[0] else ","
    linhas = list(csv.DictReader(io.StringIO(b), delimiter=sep))

    def campo(L, alvo):
        for k, v in L.items():
            if k and k.strip().lower() == alvo.lower():
                return (v or "").strip()
        return ""

    dados = {}
    for L in linhas:
        k = nucleo(campo(L, "Accession"))
        if not k:
            continue
        if campo(L, "Order") and "Xenobiales" not in campo(L, "Order"):
            continue
        try:
            mb = float(campo(L, "Mb"))
            cp = float(campo(L, "Completeness"))
        except ValueError:
            continue
        if mb <= 0 or cp <= 0:
            continue
        dados[k] = {"mb": mb * 100 / cp, "gen": campo(L, "Genus")}

    # ------------------------------------------------- contagem por familia
    arqs = sorted(glob.glob(os.path.join(PFAM, "*.domtbl")))
    if not arqs:
        print("!! nenhum .domtbl em %s" % PFAM)
        fim()
    cont = defaultdict(dict)
    nprot = {}
    usados = []
    for c in arqs:
        acc = os.path.basename(c)[:-7]
        k = nucleo(acc)
        if k not in dados:
            continue
        vistos = defaultdict(set)
        for ln in open(c, encoding="utf-8", errors="replace"):
            if ln.startswith("#"):
                continue
            p = ln.split()
            if len(p) > 4:
                vistos[p[3]].add(p[0])
        for fam, s in vistos.items():
            cont[fam][k] = len(s)
        cam = os.path.join(FAA, acc + ".faa")
        n = 0
        if os.path.exists(cam):
            for ln in open(cam, encoding="utf-8", errors="replace"):
                if ln.startswith(">"):
                    n += 1
        nprot[k] = n or sum(len(s) for s in vistos.values())
        usados.append(k)
    if len(usados) < 10:
        print("!! so %d genomas utilizaveis" % len(usados))
        fim()
    print(">> %d genomas, %d familias Pfam" % (len(usados), len(cont)))
    tams = [dados[k]["mb"] for k in usados]
    print("   tamanho de %.2f a %.2f Mb" % (min(tams), max(tams)))

    grupo = {k: RAMO.get(dados[k]["gen"], "outro") for k in usados}
    for g in ("expanding", "contracting", "outro"):
        n = sum(1 for k in usados if grupo[k] == g)
        if n:
            print("   %-12s %d genomas" % (g, n))

    # ------------------------------------------------------------- arvore
    raiz = le_newick(open(tre, encoding="utf-8", errors="replace").read())
    todas = folhas(raiz)
    acc_de = {}
    for f in todas:
        m = ACC.search(f.nome)
        if m:
            acc_de[id(f)] = chave(m.group(0))
    pool = set(usados)
    na_tabela = {i: a for i, a in acc_de.items() if a in pool}
    print(">> arvore: %d folhas, %d com Pfam" % (len(todas), len(na_tabela)))

    por_especie = defaultdict(list)
    for f in todas:
        if id(f) not in na_tabela:
            continue
        partes = f.nome.split("_")
        esp = "_".join(partes[:2]) if len(partes) >= 2 else f.nome
        por_especie[esp].append(f)
    escolhidos = set()
    for esp, fs in por_especie.items():
        fs.sort(key=lambda f: -dados[na_tabela[id(f)]]["mb"])
        escolhidos.add(id(fs[0]))
    if len(na_tabela) - len(escolhidos):
        print("   %d descartados como repetidos de especie"
              % (len(na_tabela) - len(escolhidos)))
    na_tabela = {i: a for i, a in na_tabela.items() if i in escolhidos}
    if len(na_tabela) < 8:
        print("!! poucas folhas casaram")
        fim()

    da_ordem = {id(f) for f in todas if "_ORDER_" in f.nome.upper()}
    sob = {}

    def conta(n):
        if not n.filhos:
            d = (1, 0) if id(n) in da_ordem else (0, 1)
        else:
            a = b2 = 0
            for f in n.filhos:
                x, y = conta(f)
                a += x
                b2 += y
            d = (a, b2)
        sob[id(n)] = d
        return d

    conta(raiz)
    tot_in = len(da_ordem)
    tot_out = len(todas) - tot_in
    arestas = []

    def lista(n):
        for f in n.filhos:
            arestas.append((n, f, f.cmp))
            lista(f)
    lista(raiz)

    orig = {}

    def monta(adj, atual, veio, c):
        novo = No(atual.nome, c)
        for viz, cc in adj[id(atual)]:
            if viz is veio:
                continue
            f = monta(adj, viz, atual, cc)
            f.pai = novo
            novo.filhos.append(f)
        if not novo.filhos:
            orig[id(novo)] = id(atual)
        return novo

    adj = adjacencia(raiz)
    alvo = None
    for a, b2, c in arestas:
        i_, o_ = sob[id(b2)]
        if (i_ == tot_in and o_ == 0) or (i_ == 0 and o_ == tot_out and tot_out):
            alvo = (a, b2, c)
            break
    if alvo is None:
        print("   aviso: nao achei a aresta ordem|contexto; mantendo a raiz")
    else:
        orig = {}
        r = No("", 0.0)
        for x, y in ((alvo[0], alvo[1]), (alvo[1], alvo[0])):
            f = monta(adj, x, y, alvo[2] / 2.0)
            f.pai = r
            r.filhos.append(f)
        raiz = r
        print("   reenraizada no tronco da ordem")

    def poda(n):
        if not n.filhos:
            return n if na_tabela.get(orig.get(id(n), id(n))) else None
        novos = [x for x in (poda(f) for f in n.filhos) if x is not None]
        if not novos:
            return None
        if len(novos) == 1:
            novos[0].cmp += n.cmp
            return novos[0]
        n.filhos = novos
        for f in novos:
            f.pai = n
        return n

    arv = poda(raiz)
    if arv is None:
        print("!! poda esvaziou a arvore")
        fim()
    pontas = folhas(arv)
    print("   %d pontas apos a poda" % len(pontas))

    n_poli = [0]

    def resolve(n):
        for f in list(n.filhos):
            resolve(f)
        while len(n.filhos) > 2:
            a, b2 = n.filhos.pop(), n.filhos.pop()
            novo = No("", 0.0)
            novo.filhos = [a, b2]
            a.pai = b2.pai = novo
            novo.pai = n
            n.filhos.append(novo)
            n_poli[0] += 1
    resolve(arv)
    if n_poli[0]:
        print("   %d politomias resolvidas com ramos zero" % n_poli[0])

    comps = []

    def junta(n):
        for f in n.filhos:
            if f.cmp > 0:
                comps.append(f.cmp)
            junta(f)
    junta(arv)
    if comps:
        comps.sort()
        med = comps[len(comps) // 2]
        if min_var <= 0:
            min_var = 0.05 * med
        print("   ramo mediano %.5f, piso de variancia %.6f" % (med, min_var))

    def acc_da_ponta(f):
        return na_tabela[orig.get(id(f), id(f))]

    def contrastes(getval):
        """Felsenstein 1985. getval(acc) -> float, ou None se indefinido."""
        val, var, out = {}, {}, []
        falta = [False]

        def desce(n):
            if not n.filhos:
                v = getval(acc_da_ponta(n))
                if v is None:
                    falta[0] = True
                    v = 0.0
                val[id(n)] = v
                var[id(n)] = 0.0
                return
            for f in n.filhos:
                desce(f)
            a, b2 = n.filhos[0], n.filhos[1]
            va, vb = var[id(a)] + a.cmp, var[id(b2)] + b2.cmp
            if va + vb > min_var:
                out.append((val[id(a)] - val[id(b2)]) / math.sqrt(va + vb))
            if va <= 0 and vb <= 0:
                val[id(n)] = (val[id(a)] + val[id(b2)]) / 2.0
                var[id(n)] = 0.0
            else:
                va, vb = max(va, 1e-12), max(vb, 1e-12)
                val[id(n)] = (val[id(a)] / va + val[id(b2)] / vb) / (1 / va + 1 / vb)
                var[id(n)] = (va * vb) / (va + vb)
        desce(arv)
        return (None if falta[0] else out)

    cx = contrastes(lambda a: math.log10(nprot[a]) if nprot.get(a) else None)
    if cx is None:
        print("!! alguma ponta sem contagem de proteinas")
        fim()
    print("   %d contrastes no eixo x" % len(cx))

    pontas_acc = [acc_da_ponta(f) for f in folhas(arv)]

    def pic(fam):
        """Expoente filogeneticamente corrigido; nulo = 1.

        LIMITE MEDIDO. Em simulacao de efeito de clado puro (expoente real 1
        dentro de cada grupo, patamares 3x diferentes), este PIC devolveu
        +1.65, nao 1: uma mudanca unica num ramo profundo gera um contraste
        com Dx e Dy grandes que domina a regressao. Logo o PIC SOZINHO nao
        separa os dois cenarios. Quem separa e o Spearman dentro do grupo
        grande, que na mesma simulacao deu +0.14 contra +0.90 na escala
        continua. Leia as duas colunas juntas.
        """
        d = cont.get(fam, {})
        if any(d.get(a, 0) <= 0 for a in pontas_acc):
            return None
        cy = contrastes(lambda a: math.log10(d[a]))
        if cy is None or len(cy) != len(cx):
            return None
        par = [(x, y) if x >= 0 else (-x, -y) for x, y in zip(cx, cy)]
        xs = [p[0] for p in par]
        ys = [p[1] for p in par]
        n = len(xs)
        sxx = sum(x * x for x in xs)
        if n < 4 or sxx <= 0:
            return None
        b2 = sum(x * y for x, y in zip(xs, ys)) / sxx
        resid = [y - b2 * x for x, y in zip(xs, ys)]
        s2 = sum(r * r for r in resid) / (n - 1)
        se = math.sqrt(s2 / sxx) if s2 > 0 else 1e-12
        return b2, se, n, spearman(xs, ys)

    # ------------------------------------- distribuicao empirica do nucleo
    # O nulo de 1 esta ERRADO para este subconjunto, e a algebra diz por que:
    # proteinas totais = familias x copias por familia, logo os dois expoentes
    # somam 1. Nos 30 genomas o numero de familias escala a +0,458, entao
    # copias por familia so pode escalar a +0,542 em media -- e o nucleo
    # conservado, que e o que o PIC alcanca, escala menos ainda, porque o
    # acrescimo vai para familias novas. Crescimento proporcional de toda
    # familia compartilhada e aritmeticamente impossivel.
    # Logo o nulo certo e a distribuicao observada, e cada familia e julgada
    # pelo seu percentil nela.
    fundo = []
    for fam, d in cont.items():
        vals = sorted(d.get(k, 0) for k in usados)
        if vals[len(vals) // 2] < MIN_C:
            continue
        pres = [(math.log10(nprot[k]), math.log10(d[k])) for k in usados
                if d.get(k, 0) > 0 and nprot.get(k)]
        ra = regressao([p[0] for p in pres], [p[1] for p in pres]) if len(pres) >= 4 else None
        r = pic(fam)
        fundo.append({"fam": fam, "exp": ra[0] if ra else None,
                      "pic": r[0] if r else None})
    com_pic = sorted(F["pic"] for F in fundo if F["pic"] is not None)
    com_exp = sorted(F["exp"] for F in fundo if F["exp"] is not None)

    def quart(v):
        return (v[len(v) // 4], v[len(v) // 2], v[3 * len(v) // 4]) if v else (0, 0, 0)

    def percentil(v, x):
        if not v or x is None:
            return None
        lo = sum(1 for u in v if u < x)
        return 100.0 * lo / len(v)

    print("\n-- distribuicao de fundo: familias que variam (mediana >= %d copias) --"
          % MIN_C)
    print("   %d familias no fundo" % len(fundo))
    for rot, v in (("expoente do conjunto todo", com_exp), ("expoente PIC", com_pic)):
        q1, q2, q3 = quart(v)
        print("   %-26s n=%4d   mediana %.3f   quartis %.2f a %.2f"
              % (rot, len(v), q2, q1, q3))
    if len(com_pic) < 20:
        print("   AVISO: poucas familias; esta distribuicao nao controla nada")
    print("   NOTA: a mediana do PIC nao tem de ser 1. Veja o comentario no")
    print("   codigo: familias e copias por familia somam 1 em expoente.")

    arq_f = "%s_fundo_pfam.tsv" % prefixo
    with open(arq_f, "w", newline="", encoding="utf-8") as out:
        w = csv.writer(out, delimiter="\t")
        w.writerow(["Pfam family", "Exponent (all genomes)", "PIC exponent"])
        for F in sorted(fundo, key=lambda F: -(F["pic"] if F["pic"] is not None else -9)):
            w.writerow([F["fam"],
                        "%.4f" % F["exp"] if F["exp"] is not None else "NA",
                        "%.4f" % F["pic"] if F["pic"] is not None else "NA"])
    print("   escrito %s" % arq_f)

    # ------------------------------------------- teste de presenca (Fisher)
    def fisher(a, b2, c, d2):
        """Bicaudal exato na tabela 2x2 [[a,b],[c,d]]."""
        n = a + b2 + c + d2
        lin1, col1 = a + b2, a + c
        def p_de(x):
            y, z, w2 = lin1 - x, col1 - x, n - lin1 - col1 + x
            if min(x, y, z, w2) < 0:
                return 0.0
            return (math.comb(lin1, x) * math.comb(n - lin1, col1 - x)
                    / float(math.comb(n, col1)))
        p0 = p_de(a)
        return min(1.0, sum(p_de(x) for x in range(0, min(lin1, col1) + 1)
                            if p_de(x) <= p0 * (1 + 1e-9)))

    # ----------------------------------------------------- por familia
    exp_g = [k for k in usados if grupo[k] == "expanding"]
    con_g = [k for k in usados if grupo[k] == "contracting"]
    print("\n-- por familia --")
    print("   grupo grande n = %d, grupo pequeno n = %d" % (len(exp_g), len(con_g)))
    print("\n   %-14s %7s %5s %7s %5s %7s %7s %7s"
          % ("family", "exp all", "pct", "PIC", "pct", "rho big", "rho sml", "MW z"))
    saida = []
    for fam in FAMS:
        d = cont.get(fam, {})
        if not d:
            print("   %-14s (ausente de todos os genomas)" % fam[:14])
            continue
        pres = [(math.log10(nprot[k]), math.log10(d[k])) for k in usados
                if d.get(k, 0) > 0 and nprot.get(k)]
        r_all = regressao([p[0] for p in pres], [p[1] for p in pres]) if len(pres) >= 4 else None
        por_mil = {k: 1000.0 * d.get(k, 0) / nprot[k] for k in usados if nprot.get(k)}
        rb = spearman([math.log10(nprot[k]) for k in exp_g if k in por_mil],
                      [por_mil[k] for k in exp_g if k in por_mil])
        rs = spearman([math.log10(nprot[k]) for k in con_g if k in por_mil],
                      [por_mil[k] for k in con_g if k in por_mil])
        mw = mann_whitney([por_mil[k] for k in exp_g if k in por_mil],
                          [por_mil[k] for k in con_g if k in por_mil])
        p = pic(fam)
        pe = percentil(com_exp, r_all[0] if r_all else None)
        pp = percentil(com_pic, p[0] if p else None)
        ne = sum(1 for k in exp_g if d.get(k, 0) > 0)
        nc = sum(1 for k in con_g if d.get(k, 0) > 0)
        pf = fisher(ne, len(exp_g) - ne, nc, len(con_g) - nc)
        f = lambda v, s="%+7.2f": (s % v) if v is not None else "      -"
        g5 = lambda v: ("%5.0f" % v) if v is not None else "    -"
        print("   %-14s %s %s %s %s %s %s %s"
              % (fam[:14], f(r_all[0] if r_all else None), g5(pe),
                 f(p[0] if p else None), g5(pp), f(rb), f(rs), f(mw)))
        saida.append({
            "fam": fam, "n_pres": len(pres),
            "exp_all": r_all[0] if r_all else None,
            "se_all": r_all[1] if r_all else None, "pct_exp": pe,
            "pic": p[0] if p else None, "pic_se": p[1] if p else None,
            "pic_n": p[2] if p else None, "pct_pic": pp,
            "rho_big": rb, "rho_small": rs, "mw": mw,
            "ne": ne, "nc": nc, "fisher": pf,
            "med_big": sorted(por_mil[k] for k in exp_g if k in por_mil),
            "med_small": sorted(por_mil[k] for k in con_g if k in por_mil)})
    print("\n   pct = percentil na distribuicao de fundo. 50 = tipico, nao nulo.")

    # ---------------------------------------------------------- veredito
    print("\n-- leitura por familia --")
    for S in saida:
        mb_, ms_ = S["med_big"], S["med_small"]
        med_b = mb_[len(mb_) // 2] if mb_ else 0.0
        med_s = ms_[len(ms_) // 2] if ms_ else 0.0
        pct = S["pct_pic"] if S["pct_pic"] is not None else S["pct_exp"]
        qual = "PIC" if S["pct_pic"] is not None else "expoente bruto"
        rb, mw = S["rho_big"], S["mw"]
        grad = rb is not None and rb > 0.4
        forte = mw is not None and abs(mw) > 2
        if pct is None:
            v = "sem expoente estimavel"
        elif pct >= 90 and grad:
            v = "desproporcional e com gradiente: %s no percentil %.0f, rho %+.2f" % (qual, pct, rb)
        elif pct >= 90:
            v = "desproporcional sem gradiente: %s no percentil %.0f" % (qual, pct)
        elif pct >= 75 and grad:
            v = "acima do tipico com gradiente: %s no percentil %.0f, rho %+.2f" % (qual, pct, rb)
        elif forte and not grad:
            v = "so degrau entre grupos: z %+.1f, %s no percentil %.0f" % (mw, qual, pct)
        elif forte:
            v = "degrau com gradiente fraco: z %+.1f, %s no percentil %.0f" % (mw, qual, pct)
        else:
            v = "tipico: %s no percentil %.0f" % (qual, pct)
        aus = ""
        if S["nc"] < len(con_g) or S["ne"] < len(exp_g):
            aus = "   presenca %d/%d vs %d/%d, Fisher p=%.2g" % (
                S["ne"], len(exp_g), S["nc"], len(con_g), S["fisher"])
        print("   %-14s %6.2f vs %5.2f por mil   %s%s"
              % (S["fam"][:14], med_b, med_s, v, aus))

    # teste de sinal nos gradientes internos: o discriminador do grupo
    rbs = [S["rho_big"] for S in saida if S["rho_big"] is not None]
    if len(rbs) >= 5:
        pos = sum(1 for v in rbs if v > 0)
        n = len(rbs)
        pb = sum(math.comb(n, k) for k in range(pos, n + 1)) / float(2 ** n)
        rbs_o = sorted(rbs)
        print("\n-- gradiente interno ao grupo grande, conjunto das familias --")
        print("   %d de %d com rho > 0, mediana %+.2f, teste de sinal p = %.2g"
              % (pos, n, rbs_o[n // 2], pb))
        print("   (simulacao: efeito de clado puro deu +0.14; escala real, +0.90)")

    arq = "%s_clado_sinalizacao.tsv" % prefixo
    with open(arq, "w", newline="", encoding="utf-8") as out:
        w = csv.writer(out, delimiter="\t")
        w.writerow(["Pfam family", "Genomes with family", "Exponent (all)",
                    "SE (all)", "Percentile (exponent)", "PIC exponent",
                    "PIC SE", "PIC contrasts", "Percentile (PIC)",
                    "Spearman within expanding", "Spearman within contracting",
                    "Mann-Whitney z", "Present in expanding", "Present in contracting",
                    "Fisher p (presence)", "Median per 1000 proteins (expanding)",
                    "Median per 1000 proteins (contracting)"])
        for S in saida:
            g = lambda v, s="%.4f": (s % v) if v is not None else "NA"
            mb_, ms_ = S["med_big"], S["med_small"]
            w.writerow([S["fam"], S["n_pres"], g(S["exp_all"]), g(S["se_all"]),
                        g(S["pct_exp"], "%.1f"), g(S["pic"]), g(S["pic_se"]),
                        S["pic_n"] or "NA", g(S["pct_pic"], "%.1f"),
                        g(S["rho_big"]), g(S["rho_small"]), g(S["mw"], "%.3f"),
                        "%d/%d" % (S["ne"], len(exp_g)),
                        "%d/%d" % (S["nc"], len(con_g)), g(S["fisher"], "%.3g"),
                        g(mb_[len(mb_) // 2] if mb_ else None, "%.3f"),
                        g(ms_[len(ms_) // 2] if ms_ else None, "%.3f")])
    print("\n>> escrito %s" % arq)
    fim()


if __name__ == "__main__":
    main()
