#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""20_pic_codon.py -- o delta de vies de codon sobrevive a filogenia?

O PROBLEMA QUE ISTO RESOLVE. O 19 comparou 15 genomas acima de 7 Mb com 28 de
Bruticola e achou delta mediano +1.26 contra +5.36, Mann-Whitney z = -3.13. Mas
os 28 Bruticola sao UM genero: para efeito de inferencia valem perto de um ponto,
nao 28. E o sinal de que o problema e esse ja estava na propria saida, porque a
correlacao continua sobre os 169 genomas era fraca (rho = -0.150, t = -1.96)
enquanto o contraste de grupo era forte. Contraste de grupo forte com tendencia
continua fraca e assinatura de efeito de clado.

METODO. Contrastes independentes de Felsenstein do delta (escala linear, pode ser
negativo, entao sem log) contra contrastes de log10(Mb), regressao pela origem.
Mesma arvore, mesmo reenraizamento pelo marcador _ORDER_, mesma reducao a um
genoma por especie e mesmo piso de variancia do 15_pic_categories.py -- este
script reaproveita aquele codigo sem alterar nada dele.

COMO LER. Inclinacao negativa e significativa: genoma maior tem selecao
translacional menos eficaz, e o padrao sobrevive a filogenia. Inclinacao perto de
zero: o que o 19 viu era Bruticola, nao tamanho, e a frase do artigo tem de dizer
isso.

Uso:
    python3 20_pic_codon.py <codon_codon.tsv> <treefile> <prefixo>
            [--min-var V] [--todas-as-cepas] [--trait "Delta ENc"]
"""

import csv
import math
import re
import sys
from collections import defaultdict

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
    min_var = -1.0
    SEM_PODA_ESP = "--todas-as-cepas" in argv
    argv = [a for a in argv if a != "--todas-as-cepas"]
    TRAIT = "Delta ENc"
    for flag in ("--min-var", "--trait"):
        if flag in argv:
            i = argv.index(flag)
            v = argv[i + 1]
            if flag == "--min-var":
                min_var = float(v)
            else:
                TRAIT = v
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
    c_tr = next((c for c in cols if c.strip().lower() == TRAIT.strip().lower()), None)
    if not c_mb or not c_tr:
        sys.exit("!! faltam colunas. achei: %s" % ", ".join(cols))
    print(">> traco: '%s'   tamanho: '%s'" % (c_tr, c_mb))

    dados = {}
    for r in linhas:
        k = chave(r[c_acc])
        try:
            mb = float(r[c_mb])
            tr = float(r[c_tr])
        except (TypeError, ValueError):
            continue
        if mb <= 0:
            continue
        dados[k] = {"mb": mb, "gen": (r[c_gen] or "").strip() if c_gen else "",
                    "tr": tr}
    print("   %d genomas com tamanho e traco" % len(dados))

    raiz = le_newick(open(tre, encoding="utf-8", errors="replace").read())
    todas = folhas(raiz)
    acc_de = {}
    for f in todas:
        m = ACC.search(f.nome)
        if m:
            acc_de[id(f)] = chave(m.group(0))
    na_tabela = {i: a for i, a in acc_de.items() if a in dados}
    print(">> arvore: %d folhas, %d na tabela" % (len(todas), len(na_tabela)))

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
            fs.sort(key=lambda f: -dados[na_tabela[id(f)]]["mb"])
            escolhidos.add(id(fs[0]))
        print("   %d especies, %d genomas descartados como repetidos"
              % (len(por_especie), len(na_tabela) - len(escolhidos)))
        na_tabela = {i: a for i, a in na_tabela.items() if i in escolhidos}
    if len(na_tabela) < 8:
        sys.exit("!! poucas folhas casaram com a tabela")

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
    print("   %d pontas apos a poda" % len(folhas(arv)))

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

    comprimentos = []

    def junta(n):
        for f in n.filhos:
            if f.cmp > 0:
                comprimentos.append(f.cmp)
            junta(f)
    junta(arv)
    if comprimentos:
        comprimentos.sort()
        med = comprimentos[len(comprimentos) // 2]
        if min_var <= 0:
            min_var = 0.05 * med
        print("   ramo mediano %.5f, piso de variancia %.6f" % (med, min_var))

    def ramo_do_no(n):
        gs = {dados[na_tabela[orig.get(id(f), id(f))]]["gen"] for f in folhas(n)
              if na_tabela.get(orig.get(id(f), id(f)))}
        rs = {RAMO.get(g) for g in gs} - {None}
        if len(rs) == 1:
            return rs.pop()
        return "mixed" if rs else "outro"

    def generos_do_no(n):
        return {dados[na_tabela[orig.get(id(f), id(f))]]["gen"] for f in folhas(n)
                if na_tabela.get(orig.get(id(f), id(f)))}

    def valor(f, qual):
        a = na_tabela[orig.get(id(f), id(f))]
        d = dados[a]
        return math.log10(d["mb"]) if qual == "mb" else d["tr"]

    def contrastes(qual):
        """Felsenstein 1985. Traco em escala linear; so o Mb entra em log."""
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
                            ramo_do_no(n), generos_do_no(n)))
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

    cx = contrastes("mb")
    cy = contrastes("tr")
    if len(cx) != len(cy):
        sys.exit("!! contagens de contraste divergem: %d e %d" % (len(cx), len(cy)))
    print("\n>> %d contrastes" % len(cx))
    for r_ in ("expanding", "contracting", "mixed", "outro"):
        k = sum(1 for _, rr, _ in cx if rr == r_)
        if k:
            print("   %-12s %d" % (r_, k))
    so_bru = sum(1 for _, _, gs in cx if gs == {"Bruticola"})
    print("   %d contrastes internos a Bruticola (eram 28 pontos no 19)" % so_bru)

    xs = [c for c, _, _ in cx]
    ys = [c for c, _, _ in cy]

    # PIC exige que o sinal do contraste x seja arbitrario: padroniza-se
    # girando cada par para x >= 0, o que nao muda a inclinacao pela origem.
    par = [(x, y) if x >= 0 else (-x, -y) for x, y in zip(xs, ys)]
    xs = [p[0] for p in par]
    ys = [p[1] for p in par]

    n = len(xs)
    sxx = sum(x * x for x in xs)
    if n < 4 or sxx <= 0:
        sys.exit("!! contrastes insuficientes")
    b = sum(x * y for x, y in zip(xs, ys)) / sxx
    resid = [y - b * x for x, y in zip(xs, ys)]
    s2 = sum(r * r for r in resid) / (n - 1)
    se = math.sqrt(s2 / sxx)
    t = b / se if se > 0 else 0.0
    print("\n-- PIC: delta contra log10(Mb), regressao pela origem --")
    print("   inclinacao = %+.3f  (EP %.3f, t = %+.2f, n = %d contrastes)"
          % (b, se, t, n))
    print("   unidade: unidades de Nc por decada de Mb.")

    # Spearman nos contrastes, que nao supoe linearidade
    def postos(v):
        o = sorted(range(len(v)), key=lambda i: v[i])
        r = [0.0] * len(v)
        i = 0
        while i < len(v):
            j = i
            while j + 1 < len(v) and v[o[j + 1]] == v[o[i]]:
                j += 1
            for k2 in range(i, j + 1):
                r[o[k2]] = (i + j) / 2.0 + 1.0
            i = j + 1
        return r

    rx, ry = postos(xs), postos(ys)
    mx, my = sum(rx) / n, sum(ry) / n
    num = sum((p - mx) * (q - my) for p, q in zip(rx, ry))
    dx = sum((p - mx) ** 2 for p in rx) ** 0.5
    dy = sum((q - my) ** 2 for q in ry) ** 0.5
    rho = num / (dx * dy) if dx and dy else 0.0
    print("   Spearman nos contrastes: rho = %+.3f" % rho)

    print("\n   LEITURA:")
    if t < -2.0:
        print("   -> inclinacao NEGATIVA e significativa. Genoma maior com")
        print("      selecao translacional menos eficaz, e o padrao sobrevive a")
        print("      filogenia. A frase do 19 se sustenta.")
    elif t > 2.0:
        print("   -> inclinacao POSITIVA: genoma maior com selecao MAIS eficaz.")
        print("      O resultado do 19 se inverte sob correcao filogenetica.")
    else:
        print("   -> inclinacao indistinguivel de zero (|t| = %.2f)." % abs(t))
        print("      O contraste de 15 contra 28 do 19 era efeito de clado: o")
        print("      delta alto e de Bruticola, nao dos genomas pequenos em")
        print("      geral. Escreva assim, e nao como tendencia de tamanho.")
    print("\n   O sinal da inclinacao, nao o p, e o que responde a pergunta:")
    print("   com %d contrastes o poder e baixo, entao |t| abaixo de 2 nao" % n)
    print("   prova ausencia de efeito.")

    arq = "%s_pic_codon.tsv" % prefixo
    with open(arq, "w", newline="", encoding="utf-8") as out:
        w = csv.writer(out, delimiter="\t")
        w.writerow(["Contrast x log10(Mb)", "Contrast trait", "Branch",
                    "Genera"])
        for (x, rr, g), (y, _, _) in zip(cx, cy):
            w.writerow(["%.6f" % x, "%.6f" % y, rr, ";".join(sorted(g))])
    print(">> escrito %s" % arq)
    print("=== 20_pic_codon.py terminou ===")


if __name__ == "__main__":
    main()
