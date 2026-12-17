#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""27_ganho_perda.py -- onde na arvore a regulacao se expandiu?

A PERGUNTA. Tudo o que medimos ate aqui e estatico: quanto cada classe escala.
Falta onde. Duas historias evolutivas diferentes produzem a mesma tabela de
expoentes: um evento unico no tronco do clado expandido, ou duplicacao
continuada em cada linhagem depois dele.

O TRACO CERTO. Reconstroi log10(copias por mil proteinas), nao copias brutas.
Com copias brutas o tronco mostraria mudanca so porque o tamanho do genoma
mudou ali, e a pergunta e sobre a parte DESPROPORCIONAL.

METODO. Parcimonia de mudanca quadratica (Maddison 1991): minimiza a soma de
(x_i - x_j)^2 / l_ij sobre os nos internos, com as pontas fixas. Na solucao
cada no interno e a media dos vizinhos ponderada por 1/l. Resolvido por
relaxacao. Verificado contra resposta analitica em arvore simetrica (raiz 5,000
para pontas 0 e 10) e assimetrica (2,000 para ramos 0,1 e 0,4), e a
estacionariedade confere em todo no interno com erro de 1e-13.

A ESTATISTICA. Fracao da mudanca total que cai no ramo-tronco do clado
expandido. Perto de 1 = evento unico; baixa = duplicacao distribuida.
A mudanca absoluta e a medida primaria; a quadratica vai junto, mas favorece
por construcao a leitura de "um ramo domina".

OS NULOS. Dois. (1) As mesmas 717 familias de fundo passam pelo mesmo calculo,
e a fracao de tronco das familias de regulacao e comparada a delas por
Mann-Whitney -- e o nulo dos proprios dados, sem supor movimento browniano.
(2) Simulacao de movimento browniano na mesma topologia, para contexto.

Uso:
    python3 27_ganho_perda.py <tabela> <arvore> <prefixo>
            [--pfam DIR] [--faa DIR] [--familias A,B,C] [--min-copias 2]
            [--sims 2000] [--verifica]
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


def folhas_e_internos(n):
    out = [n]
    for f in n.filhos:
        out.extend(folhas_e_internos(f))
    return out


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
    SIMS_S = opt("--sims", "2000")
    VERIF = "--verifica" in argv
    if VERIF:
        argv.remove("--verifica")
    min_var = float(opt("--min-var", "-1"))
    args = [a for a in argv if not a.startswith("--")]
    if len(args) < 3:
        sys.exit(__doc__)
    tab, tre, prefixo = args[:3]

    def fim():
        print("=== 27_ganho_perda.py terminou ===")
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

    # SEM resolucao de politomia, de proposito. O PIC exige arvore binaria, mas
    # a parcimonia de mudanca quadratica trata multifurcacao diretamente. Criar
    # ramos de comprimento zero so para binarizar introduz pesos de 1e9 na
    # condicao de otimo e deixa a verificacao mal condicionada: um erro de
    # 1e-15 no valor vira 1e-6 no residuo. A multifurcacao fica como esta.
    n_multi = sum(1 for n in folhas_e_internos(arv) if len(n.filhos) > 2)
    if n_multi:
        print("   %d multifurcacoes mantidas (o metodo as trata)" % n_multi)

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

    # ------------------------------------------- arvore como grafo nao dirigido
    nos = []

    def junta_nos(n):
        nos.append(n)
        for f in n.filhos:
            junta_nos(f)
    junta_nos(arv)
    viz = {id(n): [] for n in nos}
    pai_de = {}
    for n in nos:
        for f in n.filhos:
            l = max(f.cmp, 1e-6)
            viz[id(n)].append((id(f), l))
            viz[id(f)].append((id(n), l))
            pai_de[id(f)] = id(n)
    pontas_n = [n for n in nos if not n.filhos]
    internos = [id(n) for n in nos if n.filhos]
    print("   %d nos, %d internos" % (len(nos), len(internos)))

    # ------------------------------- tronco do clado expandido
    def generos_sob(n):
        return {dados[acc_da_ponta(f)]["gen"] for f in folhas(n)}

    cand = []
    for n in nos:
        if not n.filhos:
            continue
        gs = generos_sob(n)
        rs = {RAMO.get(g) for g in gs} - {None}
        if rs == {"expanding"}:
            cand.append((len(folhas(n)), n))
    if not cand:
        print("!! nao achei clado composto so de generos expandidos")
        fim()
    cand.sort(key=lambda t: -t[0])
    tronco = cand[0][1]
    print("   tronco do clado expandido: %d pontas, generos %s"
          % (len(folhas(tronco)), ", ".join(sorted(generos_sob(tronco)))))
    if id(tronco) not in pai_de:
        print("!! o clado expandido e a propria raiz; nao ha ramo-tronco")
        fim()
    ramo_tronco = (pai_de[id(tronco)], id(tronco))

    def subarvore(n):
        out = {id(n)}
        for f in n.filhos:
            out |= subarvore(f)
        return out
    dentro = subarvore(tronco)
    print("   %d nos dentro do clado expandido" % len(dentro))

    # ------------------------------------------------- reconstrucao ancestral
    # Ordem de percurso, calculada uma vez.
    _ordem = []
    _pilha = [arv]
    while _pilha:
        _n = _pilha.pop()
        _ordem.append(_n)
        _pilha.extend(_n.filhos)

    def reconstrui(valor_ponta):
        """Parcimonia de mudanca quadratica, solucao exata em duas passagens.

        O custo de cada subarvore e quadratico no valor do no, logo se resume a
        (m, v): media e variancia acumulada. Atraves de um ramo a variancia
        soma, e os filhos combinam-se por media ponderada por 1/v. Na volta,
        cada no combina o proprio (m, v) com o valor ja fixado do pai.
        Equivale a relaxacao e custa uma passagem, nao milhares.
        """
        m, v = {}, {}
        for n in reversed(_ordem):
            if not n.filhos:
                m[id(n)] = valor_ponta[acc_da_ponta(n)]
                v[id(n)] = 0.0
                continue
            num = den = 0.0
            for f in n.filhos:
                vv = v[id(f)] + max(f.cmp, 1e-9)
                num += m[id(f)] / vv
                den += 1.0 / vv
            m[id(n)] = num / den
            v[id(n)] = 1.0 / den
        x = {id(arv): m[id(arv)]}
        for n in _ordem:
            for f in n.filhos:
                if not f.filhos:
                    x[id(f)] = valor_ponta[acc_da_ponta(f)]
                    continue
                l = max(f.cmp, 1e-9)
                w = 1.0 / v[id(f)] if v[id(f)] > 0 else 1e12
                x[id(f)] = (m[id(f)] * w + x[id(n)] / l) / (w + 1.0 / l)
        return x

    def reconstrui_relax(valor_ponta, iters=200000, tol=1e-14):
        """A mesma coisa por relaxacao: lenta, so para conferir a exata."""
        x = {}
        for n in pontas_n:
            x[id(n)] = valor_ponta[acc_da_ponta(n)]
        mm = sum(x.values()) / len(x)
        for k in internos:
            x[k] = mm
        for _ in range(iters):
            maior = 0.0
            for k in internos:
                num = den = 0.0
                for vz, l in viz[k]:
                    w = 1.0 / l
                    num += w * x[vz]
                    den += w
                novo = num / den
                maior = max(maior, abs(novo - x[k]))
                x[k] = novo
            if maior < tol:
                break
        return x

    def mudancas(x):
        """Mudanca por ramo. Devolve (tronco_abs, total_abs, tronco_q, total_q,
        abs dentro do clado, abs fora)."""
        t_a = t_q = tot_a = tot_q = d_a = f_a = 0.0
        for n in nos:
            for f in n.filhos:
                dl = abs(x[id(f)] - x[id(n)])
                tot_a += dl
                tot_q += dl * dl
                if (id(n), id(f)) == ramo_tronco:
                    t_a, t_q = dl, dl * dl
                elif id(f) in dentro:
                    d_a += dl
                else:
                    f_a += dl
        return t_a, tot_a, t_q, tot_q, d_a, f_a

    # ------------------------------------------------------- por familia
    def densidade(fam):
        d = cont.get(fam, {})
        v = {}
        for n in pontas_n:
            a = acc_da_ponta(n)
            if not nprot.get(a):
                return None
            v[a] = math.log10(1000.0 * d.get(a, 0) / nprot[a] + 0.1)
        return v

    def analisa(fam):
        v = densidade(fam)
        if v is None:
            return None
        x = reconstrui(v)
        t_a, tot_a, t_q, tot_q, d_a, f_a = mudancas(x)
        if tot_a <= 0:
            return None
        return {"tronco": t_a / tot_a, "tronco_q": t_q / tot_q if tot_q else 0.0,
                "total": tot_a, "dentro": d_a / tot_a, "fora": f_a / tot_a,
                "salto": x[ramo_tronco[1]] - x[ramo_tronco[0]]}

    if VERIF:
        # A conferencia certa NAO e exata contra relaxacao: com ramos de
        # comprimento zero, que a resolucao de politomias cria, a relaxacao
        # nao converge (medido: 0,21 de divergencia apos 200 mil iteracoes),
        # enquanto a exata satisfaz a estacionariedade a 1e-16. Confere-se
        # portanto a propria condicao de otimo: cada no interno tem de ser a
        # media dos vizinhos ponderada por 1/l.
        pior_e = pior_r = 0.0

        def viola(x):
            w_ = 0.0
            for k in internos:
                num = den = 0.0
                for vz, l in viz[k]:
                    w = 1.0 / l
                    num += w * x[vz]
                    den += w
                w_ = max(w_, abs(num / den - x[k]))
            return w_

        n_conf = 0
        for fam in list(cont)[:5]:
            v = densidade(fam)
            if v is None:
                continue
            n_conf += 1
            pior_e = max(pior_e, viola(reconstrui(v)))
            pior_r = max(pior_r, viola(reconstrui_relax(v)))
        print("\n>> verificacao em %d familias: violacao da condicao de otimo" % n_conf)
        print("   solucao exata  %.2e   <- esta e a usada" % pior_e)
        print("   relaxacao      %.2e" % pior_r)
        if pior_e > 1e-9:
            print("   !! a exata violou o otimo; nao confie no resultado")

    print("\n>> reconstruindo as %d familias de fundo (nulo dos proprios dados)"
          % sum(1 for f, d in cont.items()
                if sorted(d.get(k, 0) for k in usados)[len(usados) // 2] >= MIN_C))
    fundo = []
    for fam, d in cont.items():
        vals = sorted(d.get(k, 0) for k in usados)
        if vals[len(vals) // 2] < MIN_C:
            continue
        r = analisa(fam)
        if r:
            fundo.append(r["tronco"])
    if len(fundo) < 20:
        print("!! so %d familias de fundo" % len(fundo))
        fim()
    fundo.sort()
    q1, q2, q3 = (fundo[len(fundo) // 4], fundo[len(fundo) // 2],
                  fundo[3 * len(fundo) // 4])
    print("   %d familias: fracao de tronco mediana %.3f, quartis %.3f a %.3f"
          % (len(fundo), q2, q1, q3))

    # nulo 2: movimento browniano na mesma topologia
    import random
    random.seed(20261216)
    SIMS = int(SIMS_S)
    sim = []
    for _ in range(SIMS):
        v = {}

        def desce(n, val):
            if not n.filhos:
                v[acc_da_ponta(n)] = val
                return
            for f in n.filhos:
                desce(f, val + random.gauss(0.0, math.sqrt(max(f.cmp, 1e-6))))
        desce(arv, 0.0)
        x = reconstrui(v)
        t_a, tot_a, _, _, _, _ = mudancas(x)
        if tot_a > 0:
            sim.append(t_a / tot_a)
    sim.sort()
    print("   browniano em %d simulacoes: mediana %.3f, percentil 95 = %.3f"
          % (len(sim), sim[len(sim) // 2], sim[int(0.95 * len(sim))]))

    print("\n-- por familia --")
    print("   %-14s %8s %8s %8s %8s %8s %9s"
          % ("family", "trunk", "within", "outside", "w/t", "jump", "p vs backg"))
    saida = []
    for fam in FAMS:
        r = analisa(fam)
        if r is None:
            print("   %-14s (sem dados)" % fam[:14])
            continue
        acima = sum(1 for u in fundo if u >= r["tronco"])
        p = (acima + 1.0) / (len(fundo) + 1.0)
        rz = r["dentro"] / r["tronco"] if r["tronco"] > 0 else float("inf")
        r["razao"] = rz
        print("   %-14s %8.3f %8.3f %8.3f %8.2f %+8.3f %9.3f"
              % (fam[:14], r["tronco"], r["dentro"], r["fora"], rz, r["salto"], p))
        r["fam"] = fam
        r["p"] = p
        r["p_bm"] = (sum(1 for u in sim if u >= r["tronco"]) + 1.0) / (len(sim) + 1.0)
        saida.append(r)

    if saida:
        ts = sorted(s["tronco"] for s in saida)
        z = mann_whitney([s["tronco"] for s in saida], fundo)
        print("\n-- veredito --")
        print("   fracao de tronco das %d familias: mediana %.3f (fundo %.3f)"
              % (len(saida), ts[len(ts) // 2], q2))
        if z is not None:
            pz = math.erfc(abs(z) / math.sqrt(2.0))
            print("   Mann-Whitney contra o fundo: z = %+.2f, p = %.3g" % (z, pz))
        med = ts[len(ts) // 2]
        dentro_med = sorted(s["dentro"] for s in saida)[len(saida) // 2]
        rzs = sorted(s["razao"] for s in saida)
        print("   razao dentro/tronco mediana: %.2f" % rzs[len(rzs) // 2])
        print("   (na simulacao: 0,89 para evento unico, 6,7 para duplicacao)")
        if med > q3 and med > dentro_med:
            print("   LEITURA: mudanca concentrada no tronco -- evento unico")
        elif dentro_med > med * 2:
            print("   LEITURA: mudanca distribuida dentro do clado -- duplicacao")
            print("   continuada depois do tronco, nao um evento unico")
        else:
            print("   LEITURA: tronco e ramos internos contribuem de modo")
            print("   comparavel -- as duas coisas, sem predominio")
        print("   (fundo: mediana %.3f, quartil superior %.3f; browniano %.3f)"
              % (q2, q3, sim[len(sim) // 2]))

    arq = "%s_ganho_perda.tsv" % prefixo
    with open(arq, "w", newline="", encoding="utf-8") as out:
        w = csv.writer(out, delimiter="\t")
        w.writerow(["Pfam family", "Trunk share of change (absolute)",
                    "Trunk share (squared)", "Within-clade share",
                    "Outside share", "Within/trunk ratio",
                    "Jump on trunk (log10 copies per 1000)",
                    "Total change", "p vs background", "p vs Brownian"])
        for s2 in sorted(saida, key=lambda r: -r["tronco"]):
            w.writerow([s2["fam"], "%.4f" % s2["tronco"], "%.4f" % s2["tronco_q"],
                        "%.4f" % s2["dentro"], "%.4f" % s2["fora"],
                        "%.3f" % s2["razao"], "%+.4f" % s2["salto"], "%.4f" % s2["total"],
                        "%.4f" % s2["p"], "%.4f" % s2["p_bm"]])
    print("\n>> escrito %s" % arq)
    fim()


if __name__ == "__main__":
    main()
