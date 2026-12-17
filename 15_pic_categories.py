#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""15_pic_categories.py -- expoentes por categoria em contrastes independentes.

POR QUE. O 02 ajusta OLS sobre genomas dentro de cada ramo. Genomas aparentados
nao sao pontos independentes, e Molina e van Nimwegen (Trends Genet 25:243-247)
declaram essa nao-independencia como a limitacao do metodo deles: dizem
subestimar substancialmente as barras de erro. Contrastes independentes de
Felsenstein sao a correcao exata. Se a assimetria entre o ramo que expande e o
que contrai sobreviver aqui, ela deixa de ser sugestiva.

METODO. Para cada categoria, contrastes de log10(contagem) contra contrastes de
log10(Mb), regressao pela origem. Cada contraste e atribuido ao ramo em cuja
subarvore o no esta, e os expoentes dos dois ramos sao comparados por z.

CUIDADOS. A arvore e reenraizada na aresta que separa a ordem do contexto, que
e o grupo externo. Politomias sao resolvidas em escada com ramos de comprimento
zero e o numero delas e reportado. Contrastes com variancia somada abaixo de um
piso sao descartados, porque dividir por raiz de quase zero explode o contraste.

Uso:
    python3 15_pic_categories.py <category_by_genome.tsv> <treefile> <prefixo>
            [--min-var V] [--min-n 6] [--todas-as-cepas] [--x total]

--x total troca o eixo x de log10(Mb) para log10(total de KOs). Com esse
denominador a proporcionalidade e 1 por construcao, e o expoente de cada
categoria passa a ser medido contra o repertorio anotado: e assim que os
expoentes publicados foram medidos, e e o unico jeito de o z entre ramos nao
herdar a diferenca que o proprio total ja tem entre eles.

Sem --min-var o piso e 5% do comprimento de ramo mediano da arvore podada.
--todas-as-cepas desliga a reducao a um genoma por especie, so para comparar.
"""

import csv
import math
import re
import sys
from collections import defaultdict

TOTAL_COL = [None]

RAMO = {"CAYRFU01": "expanding", "JADMJV01": "expanding",
        "QWHO01": "expanding", "JAEXNA01": "expanding",
        "Xenobium": "contracting", "CAZQPM01": "contracting",
        "JAFSXO01": "contracting", "RGIG3641": "contracting",
        "Bruticola": "contracting"}

ACC = re.compile(r"GC[AF]_\d+\.\d+")
chave = lambda a: (a or "").strip().split("_", 1)[-1]
sys.setrecursionlimit(10000)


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


def main():
    argv = sys.argv[1:]
    min_var, min_n = -1.0, 6
    SEM_PODA_ESP = "--todas-as-cepas" in argv
    argv = [a for a in argv if a != "--todas-as-cepas"]
    X_TOTAL = False
    if "--x" in argv:
        i = argv.index("--x")
        X_TOTAL = argv[i + 1].strip().lower() in ("total", "kos", "anotado")
        argv = argv[:i] + argv[i + 2:]
    for flag, conv in (("--min-var", float), ("--min-n", int)):
        if flag in argv:
            i = argv.index(flag)
            v = conv(argv[i + 1])
            if flag == "--min-var":
                min_var = v
            else:
                min_n = v
            argv = argv[:i] + argv[i + 2:]
    args = [a for a in argv if not a.startswith("--")]
    if len(args) < 3:
        sys.exit(__doc__)
    tab_csv, tre, prefixo = args[:3]

    with open(tab_csv, encoding="utf-8", errors="replace") as fh:
        linhas = list(csv.DictReader(fh, delimiter="\t"))
    if not linhas:
        sys.exit("!! tabela vazia")
    cols = list(linhas[0])
    c_acc = next((c for c in cols if "ccession" in c), cols[0])
    c_mb = next((c for c in cols if "size" in c.lower() and "mb" in c.lower()), None)
    c_gen = next((c for c in cols if c.strip().lower() == "genus"), None)
    if not c_mb or not c_gen:
        sys.exit("!! nao achei colunas de tamanho e/ou genero\n   %s" % ", ".join(cols))
    nao_cat = {c_acc, c_mb, c_gen}
    for c in cols:
        k = c.strip().lower()
        if any(t in k for t in ("branch", "completeness", "contamination")):
            nao_cat.add(c)
        if "kos total" in k:
            nao_cat.add(c)
            TOTAL_COL[0] = c
    cats = [c for c in cols if c not in nao_cat]
    if TOTAL_COL[0]:
        cats = [TOTAL_COL[0]] + cats
    print(">> tabela: %d genomas, %d categorias" % (len(linhas), len(cats)))

    dados = {}
    for r in linhas:
        k = chave(r[c_acc])
        try:
            mb = float(r[c_mb])
        except (TypeError, ValueError):
            continue
        if mb <= 0:
            continue
        v = {}
        for c in cats:
            try:
                v[c] = float(r[c])
            except (TypeError, ValueError):
                v[c] = 0.0
        dados[k] = {"mb": mb, "gen": (r[c_gen] or "").strip(), "cat": v}
    print("   %d com tamanho utilizavel" % len(dados))

    raiz = le_newick(open(tre, encoding="utf-8", errors="replace").read())
    todas = folhas(raiz)
    acc_de = {}
    for f in todas:
        m = ACC.search(f.nome)
        if m:
            acc_de[id(f)] = chave(m.group(0))
    na_tabela = {i: a for i, a in acc_de.items() if a in dados}
    print(">> arvore: %d folhas, %d na tabela" % (len(todas), len(na_tabela)))

    # Um representante por especie. Com 28 genomas de Bruticola de poucas
    # especies, a maioria dos contrastes seria dentro de especie, com ramo
    # quase nulo: dividir por raiz de quase zero explode o contraste e foi
    # o que produziu expoentes de 8 na primeira versao.
    if not SEM_PODA_ESP:
        por_especie = defaultdict(list)
        for f in todas:
            if id(f) not in na_tabela:
                continue
            partes = f.nome.split("_")
            esp = "_".join(partes[:2]) if len(partes) >= 2 else f.nome
            por_especie[esp].append(f)
        escolhidos = set()
        for esp, fs in por_especie.items():
            # o de maior genoma entre os da especie, por ser o mais completo
            fs.sort(key=lambda f: -dados[na_tabela[id(f)]]["mb"])
            escolhidos.add(id(fs[0]))
        print("   %d especies, %d genomas descartados como repetidos"
              % (len(por_especie), len(na_tabela) - len(escolhidos)))
        na_tabela = {i: a for i, a in na_tabela.items() if i in escolhidos}
    if len(na_tabela) < 8:
        sys.exit("!! poucas folhas casaram com a tabela")

    # Reenraizar pelo marcador _ORDER_ do rotulo, e nao pelas folhas da
    # tabela: a tabela e filtrada por qualidade e tem 47 dos 74 genomas da
    # ordem, entao nao existe aresta que separe exatamente esses 47.
    da_ordem = {id(f) for f in todas if "_ORDER_" in f.nome.upper()}
    print("   %d folhas marcadas como da ordem" % len(da_ordem))
    sob = {}

    def conta(n):
        if not n.filhos:
            d = (1, 0) if id(n) in da_ordem else (0, 1)
        else:
            a = b = 0
            for f in n.filhos:
                x, y = conta(f)
                a += x
                b += y
            d = (a, b)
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
        if not atual.filhos or all(v is veio for v, _ in adj[id(atual)]):
            pass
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
    for a, b, c in arestas:
        i_, o_ = sob[id(b)]
        if (i_ == tot_in and o_ == 0) or (i_ == 0 and o_ == tot_out and tot_out):
            alvo = (a, b, c)
            break
    if alvo is None:
        print("   aviso: nao achei a aresta ordem|contexto; mantendo a raiz atual")
    else:
        orig = {}
        r = No("", 0.0)
        for x, y in ((alvo[0], alvo[1]), (alvo[1], alvo[0])):
            f = monta(adj, x, y, alvo[2] / 2.0)
            f.pai = r
            r.filhos.append(f)
        raiz = r
        print("   reenraizada no tronco da ordem")

    # podar para as folhas da tabela
    def poda(n):
        if not n.filhos:
            a = na_tabela.get(orig.get(id(n), id(n)))
            return n if a else None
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
        sys.exit("!! poda esvaziou a arvore")
    pontas = folhas(arv)
    print("   %d pontas apos a poda" % len(pontas))

    # resolver politomias em escada com ramos de comprimento zero
    n_poli = [0]

    def resolve(n):
        for f in list(n.filhos):
            resolve(f)
        while len(n.filhos) > 2:
            a, b = n.filhos.pop(), n.filhos.pop()
            novo = No("", 0.0)
            novo.filhos = [a, b]
            a.pai = b.pai = novo
            novo.pai = n
            n.filhos.append(novo)
            n_poli[0] += 1
    resolve(arv)
    if n_poli[0]:
        print("   %d politomias resolvidas com ramos de comprimento zero" % n_poli[0])

    # a que ramo cada no pertence
    def ramo_do_no(n):
        gs = {dados[na_tabela[orig.get(id(f), id(f))]]["gen"] for f in folhas(n)
              if na_tabela.get(orig.get(id(f), id(f)))}
        rs = {RAMO.get(g) for g in gs} - {None}
        return rs.pop() if len(rs) == 1 else "mixed"

    def valor(f, qual):
        a = na_tabela[orig.get(id(f), id(f))]
        d = dados[a]
        return math.log10(d["mb"]) if qual == "mb" else math.log10(d["cat"].get(qual, 0.0) + 1.0)

    def contrastes(qual):
        """Felsenstein 1985. Devolve lista de (contraste, ramo)."""
        val, var, out = {}, {}, []

        def desce(n):
            if not n.filhos:
                val[id(n)] = valor(n, qual)
                var[id(n)] = 0.0
                return
            for f in n.filhos:
                desce(f)
            a, b = n.filhos[0], n.filhos[1]
            va, vb = var[id(a)] + a.cmp, var[id(b)] + b.cmp
            if va + vb > min_var:
                out.append(((val[id(a)] - val[id(b)]) / math.sqrt(va + vb),
                            ramo_do_no(n)))
            if va <= 0 and vb <= 0:
                val[id(n)] = (val[id(a)] + val[id(b)]) / 2.0
                var[id(n)] = 0.0
            else:
                va = max(va, 1e-12)
                vb = max(vb, 1e-12)
                val[id(n)] = (val[id(a)] / va + val[id(b)] / vb) / (1 / va + 1 / vb)
                var[id(n)] = (va * vb) / (va + vb)
        desce(arv)
        return out

    comprimentos = []

    def junta(n):
        for f in n.filhos:
            if f.cmp > 0:
                comprimentos.append(f.cmp)
            junta(f)
    junta(arv)
    if comprimentos:
        comprimentos.sort()
        mediana_cmp = comprimentos[len(comprimentos) // 2]
        if min_var <= 0:
            min_var = 0.05 * mediana_cmp
        print("   ramo mediano %.5f, piso de variancia %.6f"
              % (mediana_cmp, min_var))

    if X_TOTAL and not TOTAL_COL[0]:
        sys.exit("!! --x total pede a coluna de total de KOs na tabela")
    x_qual = TOTAL_COL[0] if X_TOTAL else "mb"
    referencia = 1.0 if X_TOTAL else None
    print("\n>> eixo x: %s" % ("log10(KOs total)" if X_TOTAL else "log10(Mb)"))
    if X_TOTAL:
        print("   com este denominador a proporcionalidade e 1 por construcao,")
        print("   entao o expoente de cada categoria ja esta medido contra o")
        print("   repertorio anotado e nao contra o tamanho do genoma.")
    cx = contrastes(x_qual)
    print(">> %d contrastes" % len(cx))
    for r_ in ("expanding", "contracting", "mixed"):
        print("   %-12s %d" % (r_, sum(1 for _, rr in cx if rr == r_)))

    def reg0(xs, ys):
        """Regressao pela origem, como pede PIC."""
        n = len(xs)
        if n < 3:
            return None
        sxx = sum(x * x for x in xs)
        if sxx <= 0:
            return None
        b = sum(x * y for x, y in zip(xs, ys)) / sxx
        sse = sum((y - b * x) ** 2 for x, y in zip(xs, ys))
        se = math.sqrt(sse / (n - 1) / sxx) if n > 1 and sse > 0 else 0.0
        syy = sum(y * y for y in ys)
        r2 = 1 - sse / syy if syy > 0 else 0.0
        return b, se, r2, n

    saida = []
    for cat in cats:
        if X_TOTAL and cat == TOTAL_COL[0]:
            continue
        cy = contrastes(cat)
        if len(cy) != len(cx):
            continue
        L = {"Category": cat}
        for rotulo, filtro in (("all", None), ("exp", "expanding"),
                               ("con", "contracting")):
            xs = [x for (x, r_) in cx if filtro is None or r_ == filtro]
            ys = [y for (y, r_) in cy if filtro is None or r_ == filtro]
            o = reg0(xs, ys) if len(xs) >= min_n else None
            L["PIC %s exponent" % rotulo] = "%.3f" % o[0] if o else ""
            L["PIC %s se" % rotulo] = "%.3f" % o[1] if o else ""
            L["PIC %s n" % rotulo] = o[3] if o else 0
        try:
            a, b = float(L["PIC exp exponent"]), float(L["PIC con exponent"])
            sa, sb = float(L["PIC exp se"]), float(L["PIC con se"])
            sd = math.sqrt(sa ** 2 + sb ** 2)
            L["PIC difference"] = "%+.3f" % (a - b)
            L["PIC z"] = "%+.2f" % ((a - b) / sd) if sd > 0 else ""
        except (ValueError, KeyError):
            L["PIC difference"] = L["PIC z"] = ""
        if referencia is not None:
            for rot in ("exp", "con", "all"):
                try:
                    v = float(L["PIC %s exponent" % rot])
                    se = float(L["PIC %s se" % rot])
                    L["z vs proportional, %s" % rot] = (
                        "%+.2f" % ((v - referencia) / se) if se > 0 else "")
                except (ValueError, KeyError):
                    L["z vs proportional, %s" % rot] = ""
        saida.append(L)

    if not saida:
        sys.exit("!! nenhuma categoria utilizavel")
    arq = "%s_pic_categories.tsv" % prefixo
    with open(arq, "w", newline="", encoding="utf-8") as out:
        w = csv.DictWriter(out, fieldnames=list(saida[0]), delimiter="\t",
                           lineterminator="\n")
        w.writeheader(); w.writerows(saida)
    print(">> escrito %s (%d categorias)" % (arq, len(saida)))

    def zz(L):
        try:
            return -abs(float(L["PIC z"]))
        except (ValueError, TypeError):
            return 0.0

    if TOTAL_COL[0] and not X_TOTAL:
        tot = next((L for L in saida if L["Category"] == TOTAL_COL[0]), None)
        if tot:
            print("\n==== controle: expoente do total de KOs ====")
            print("   PIC %s (se %s, n %s) -- o OLS do 02 deu +0,54."
                  % (tot["PIC all exponent"], tot["PIC all se"], tot["PIC all n"]))
            try:
                v = float(tot["PIC all exponent"])
            except ValueError:
                v = None
            if v is None or not (0.25 <= v <= 0.85):
                print("   !! fora da faixa esperada. A tabela abaixo nao e")
                print("      confiavel: conserte isto antes de ler categoria.")
            else:
                print("   dentro da faixa esperada; a tabela abaixo pode ser lida.")

    print("\n==== expoentes PIC, ordenados por |z| ====")
    print("%-42s %7s %7s %7s %6s %4s%4s" % (
        "categoria", "todos", "exp", "contr", "z", "n_e", "n_c"))
    for L in sorted(saida, key=zz):
        if not L["PIC all exponent"]:
            continue
        print("%-42s %7s %7s %7s %6s %4s%4s" % (
            L["Category"][:42], L["PIC all exponent"], L["PIC exp exponent"],
            L["PIC con exponent"], L["PIC z"], L["PIC exp n"], L["PIC con n"]))

    com_z = [L for L in saida if L["PIC z"] not in ("", None)]
    passam = [L for L in com_z if abs(float(L["PIC z"])) > 2]
    print("\n==== multiplas comparacoes ====")
    print("   %d categorias com z calculavel, %d com |z| acima de 2."
          % (len(com_z), len(passam)))
    print("   Por acaso, a 5%%, esperam-se cerca de %.1f." % (0.05 * len(com_z)))
    if len(passam) <= 0.05 * len(com_z) * 2:
        print("   O excesso sobre o acaso e pequeno: trate cada uma como")
        print("   hipotese a confirmar, nao como achado.")

    print("\n==== leitura ====")
    print("   Compare com o mesmo quadro em OLS do 02. Categoria cujo |z| cai")
    print("   abaixo de 2 aqui tinha significancia inflada pela nao-independencia;")
    print("   categoria que se mantem e evidencia real de processos distintos.")
    print("   O expoente do total serve de referencia: acima dele a categoria")
    print("   cresce mais rapido que o genoma.")
    print("---- FIM ----")


if __name__ == "__main__":
    main()
