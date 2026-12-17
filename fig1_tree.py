#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Figure 1 - genus tree of the order with genome size, habitat and
annotatable fraction aligned to the tips.

Usage:
    python3 fig1_tree.py <treefile> <phylum_phylum.tsv> <habitat_table.tsv> [out.pdf]

The tree is pruned to the tips of the order, each genus clade is collapsed to
a single tip keeping its stem branch length, and three tracks are drawn to the
right of it: median genome size with its range, habitat composition, and
median annotatable fraction with its range.
"""

import csv
import os
import re
import sys
from collections import defaultdict

INK = "#1a1a1a"
CINZA = "#9a9a9a"
CLARO = "#d8d8d8"
LARANJA = "#d1600a"
AZUL = "#2a6ebb"

# gradiente de ambiente, do mais construido ao hospedeiro
# gradiente do mais construido ao hospedeiro; aceita portugues e ingles
ORDEM_HAB = ["landfill", "activated sludge", "digester or bioreactor",
             "wastewater", "construido", "engineered", "soil or sediment",
             "ambiental", "environmental", "sediment", "soil", "aquatic",
             "plant", "gut", "animal", "host-associated", "humano", "human",
             "host", "unknown", "other"]

# a coluna Evidence guarda a palavra que disparou a classificacao; dela sai o
# gradiente fino que a coluna curada (Habitat state) ja fundiu em tres niveis.
# A ordem importa: o primeiro padrao que casar vence.
FINO = [
    ("host-associated", ("hospedeiro", "host ")),
    ("landfill", ("landfill", "aterro")),
    ("activated sludge", ("activated sludge", "sludge", "lodo")),
    ("digester or bioreactor", ("digester", "bioreactor", "reactor",
                                "anaerobic", "digestor", "biorreator")),
    ("wastewater", ("wastewater", "waste water", "effluent", "sewage",
                    "drinking water", "esgoto", "efluente")),
    ("gut", ("gut", "digestive", "gastrointestin", "rumen", "faeces",
             "feces", "stool", "intestin", "cecum", "caecum")),
    ("soil or sediment", ("sediment", "soil", "terrestrial", "mine",
                          "microbial mat", "groundwater", "aquatic", "lake",
                          "marine", "ocean", "river", "peat", "permafrost",
                          "rhizosphere", "solo")),
]
COR_HAB = {
    "landfill": "#5c3317", "activated sludge": "#8a5a2b",
    "digester or bioreactor": "#b8860b", "wastewater": "#8c8c3a",
    "soil or sediment": "#3f7d53", "gut": "#b3376b",
    "host-associated": "#8e3b8e", "unknown": "#b0b0b0",
    "construido": "#6b4423", "engineered": "#6b4423",
    "ambiental": "#3f7d53", "environmental": "#3f7d53", "sediment": "#5f8a6a",
    "soil": "#3f7d53", "aquatic": "#3b7ea1", "plant": "#7a9e4f",
    "animal": "#b3376b", "humano": "#8e3b8e", "human": "#8e3b8e",
    "host": "#8e3b8e", "other": "#b0b0b0",
}

# rotulos da figura sempre em ingles, mesmo com a tabela em portugues
TRAD = {"construido": "engineered", "construído": "engineered",
        "ambiental": "environmental", "animal": "animal",
        "humano": "human", "hospedeiro": "host-associated",
        "desconhecido": "unknown", "nao determinado": "unknown"}

ACC = re.compile(r"GC[AF]_\d+\.\d+")
chave = lambda s: (s or "").strip().split("_", 1)[-1]


def fim(msg=""):
    if msg:
        print(msg)
    print("=== fig1_tree.py terminou ===")
    sys.exit(0)


# ---------------------------------------------------------------- newick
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
                fim("newick malformado perto de %d" % i[0])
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

    r = no()
    return r


def folhas(n):
    if not n.filhos:
        return [n]
    out = []
    for f in n.filhos:
        out.extend(folhas(f))
    return out


# ---------------------------------------------------------------- entrada
argv = list(sys.argv[1:])
GROSSO = "--coarse" in argv
argv = [a for a in argv if a != "--coarse"]
TAM = None
if "--sizes" in argv:
    _i = argv.index("--sizes")
    TAM = argv[_i + 1] if len(argv) > _i + 1 else None
    argv = argv[:_i] + argv[_i + 2:]

TRE = argv[0] if len(argv) > 0 else "arvore/iqtree_xeno.treefile"
TAB = argv[1] if len(argv) > 1 else "tabelas/phylum_phylum.tsv"
HAB = argv[2] if len(argv) > 2 else "entrada/habitat_table.tsv"
OUT = argv[3] if len(argv) > 3 else "figuras/fig1_tree.pdf"

for c in (TRE, TAB, HAB):
    if not os.path.exists(c):
        fim("nao encontrei: %s" % c)

with open(TAB, encoding="utf-8", errors="replace") as fh:
    tabela = list(csv.DictReader(fh, delimiter="\t"))
if not tabela:
    fim("tabela vazia: %s" % TAB)

def coluna(linhas, *nomes):
    for alvo in nomes:
        for c in linhas[0]:
            if (c or "").strip().lower() == alvo.lower():
                return c
    return None

c_acc = coluna(tabela, "Accession", "Assembly accession", "genome")
c_gen = coluna(tabela, "Genus")
c_mb = coluna(tabela, "Mb", "Genome size (Mb)")
c_fr = coluna(tabela, "Fraction")
c_set = coluna(tabela, "Set")
if not all((c_acc, c_gen, c_mb, c_fr)):
    print("colunas faltando em %s" % TAB)
    print("presentes: %s" % ", ".join(tabela[0]))
    fim()

info = {}
for r in tabela:
    k = chave(r[c_acc])
    try:
        mb, fr = float(r[c_mb]), float(r[c_fr])
    except (TypeError, ValueError):
        continue
    info[k] = {"genus": (r[c_gen] or "").strip(), "mb": mb, "fr": fr,
               "set": (r[c_set] or "").strip().lower() if c_set else ""}
print("tabela: %d genomas com Mb e Fraction" % len(info))

tam_de = {k: v["mb"] for k, v in info.items()}
if TAM:
    if not os.path.exists(TAM):
        fim("nao encontrei: %s" % TAM)
    with open(TAM, encoding="utf-8", errors="replace") as fh:
        taml = list(csv.DictReader(fh, delimiter="\t"))
    t_acc = coluna(taml, "Assembly accession", "Accession", "genome") or (
        next((c for c in taml[0]
              if any(ACC.search(str(r.get(c, ""))) for r in taml[:60])), None))
    t_mb = next((c for c in taml[0] if "corrected size" in (c or "").lower()), None)
    if not t_acc or not t_mb:
        print("nao achei acesso e/ou tamanho corrigido em %s" % TAM)
        print("colunas: %s" % ", ".join(taml[0]))
        fim()
    novos = 0
    for r in taml:
        m = ACC.search(str(r.get(t_acc, "")))
        try:
            v = float(r[t_mb])
        except (TypeError, ValueError):
            continue
        if m:
            tam_de[chave(m.group(0))] = v
            novos += 1
    print("tamanhos: %d de %r (coluna %r)" % (novos, os.path.basename(TAM), t_mb))
print("tamanhos disponiveis: %d genomas" % len(tam_de))

# ---- habitat
with open(HAB, encoding="utf-8", errors="replace") as fh:
    habl = list(csv.DictReader(fh, delimiter="\t"))
if not habl:
    fim("tabela de habitat vazia: %s" % HAB)
h_acc = next((c for c in habl[0]
              if any(ACC.search(str(r.get(c, ""))) for r in habl[:60])), None)
h_evi = coluna(habl, "Evidence", "evidencia", "evidência")
h_hab = coluna(habl, "Habitat state", "habitat", "environment", "biome",
               "estado de habitat", "category")
usa_fino = bool(h_evi) and not GROSSO
if h_hab is None:
    cands = [c for c in habl[0]
             if c != h_acc and "set" not in (c or "").strip().lower()
             and 2 <= len({(r.get(c) or "").strip().lower()
                           for r in habl if (r.get(c) or "").strip()}) <= 15]
    h_hab = cands[0] if cands else None
if not h_acc or not h_hab:
    print("nao identifiquei acesso e/ou habitat em %s" % HAB)
    print("colunas: %s" % ", ".join(habl[0]))
    fim()
print("habitat: acesso=%r, coluna=%r" % (
    h_acc, h_evi if usa_fino else h_hab))
if usa_fino:
    print("   categorias finas derivadas de Evidence (--coarse usa a curada)")

def classe_hab(v):
    """Mantem a categoria da tabela como esta; nada vira 'other' sem motivo."""
    v = (v or "").strip().lower()
    return v or None


def classe_fina(txt):
    """Categoria de ambiente a partir do texto de evidencia."""
    t = (txt or "").strip().lower()
    if not t or "sem texto" in t:
        return "unknown"
    for cat, palavras in FINO:
        if any(w in t for w in palavras):
            return cat
    return "unknown"

hab_de = {}
for r in habl:
    m = ACC.search(str(r.get(h_acc, "")))
    c = classe_fina(r.get(h_evi)) if usa_fino else classe_hab(r.get(h_hab))
    if m and c:
        hab_de[chave(m.group(0))] = c
print("habitat: %d genomas classificados" % len(hab_de))

# ---------------------------------------------------------------- arvore
raiz = le_newick(open(TRE, encoding="utf-8", errors="replace").read())
todas = folhas(raiz)
print("arvore: %d folhas" % len(todas))

def genero_da_folha(n):
    """Genero e acesso a partir do rotulo: Genero_especie_estilo_SET_GCA_x.y"""
    m = ACC.search(n.nome)
    k = chave(m.group(0)) if m else None
    return n.nome.split("_", 1)[0], k

# o rotulo marca o conjunto: _ORDER_ para a ordem, outro para o contexto
da_ordem = []
for f in todas:
    if "_ORDER_" not in f.nome.upper():
        continue
    g, k = genero_da_folha(f)
    if g:
        da_ordem.append((f, g, k))
print("arvore: %d folhas da ordem" % len(da_ordem))
if not da_ordem:
    fim("nenhuma folha da ordem reconhecida; confira a coluna Set")

por_genero = defaultdict(list)
for f, g, k in da_ordem:
    por_genero[g].append((f, k))
print("generos: %s" % ", ".join("%s(%d)" % (g, len(v))
                                for g, v in sorted(por_genero.items())))

# ---- reenraizar: a raiz do IQ-TREE e arbitraria e pode cair dentro de um
# genero, o que quebra o colapso. Procura a aresta que torna monofiletico o
# maior numero de generos e, entre as empatadas, a que divide a ordem mais ao
# meio -- que e a raiz natural para o desenho.
sys.setrecursionlimit(10000)
genero_da_ponta = {id(f): g for f, g, k in da_ordem}


def adjacencia(r):
    adj = defaultdict(list)
    def rec(n):
        for f in n.filhos:
            adj[id(n)].append((f, f.cmp))
            adj[id(f)].append((n, f.cmp))
            rec(f)
    rec(r)
    return adj


def monta(adj, atual, veio, c):
    novo = No(atual.nome, c)
    novo_id_orig = id(atual)
    for viz, cc in adj[id(atual)]:
        if viz is veio:
            continue
        f = monta(adj, viz, atual, cc)
        f.pai = novo
        novo.filhos.append(f)
    if not novo.filhos:
        orig_de[id(novo)] = novo_id_orig
    return novo


def enraiza_em(adj, a, b, c):
    r = No("", 0.0)
    for x, y in ((a, b), (b, a)):
        f = monta(adj, x, y, c / 2.0)
        f.pai = r
        r.filhos.append(f)
    return r


def conta_monofileticos(r):
    """Quantos generos sao monofileticos em r, e o desequilibrio da raiz."""
    cont = {}
    def desce_(n):
        if not n.filhos:
            g = genero_da_ponta.get(orig_de.get(id(n)))
            cont[id(n)] = {g: 1} if g else {}
        else:
            acc = defaultdict(int)
            for f in n.filhos:
                desce_(f)
                for kk, vv in cont[id(f)].items():
                    acc[kk] += vv
            cont[id(n)] = dict(acc)
    desce_(r)
    total = defaultdict(int)
    for n_id, d in cont.items():
        for kk, vv in d.items():
            pass
    for g in set(genero_da_ponta.values()):
        total[g] = sum(1 for i in genero_da_ponta.values() if i == g)
    ok = 0
    for g, n_g in total.items():
        # existe um no que contem exatamente todas as pontas desse genero e nada mais
        if any(d.get(g, 0) == n_g and sum(d.values()) == n_g for d in cont.values()):
            ok += 1
    lados = [sum(cont[id(f)].values()) for f in r.filhos]
    deseq = abs(lados[0] - lados[1]) if len(lados) == 2 else 999
    return ok, deseq


orig_de = {}
adj = adjacencia(raiz)
nos = []
def lista(n):
    for f in n.filhos:
        nos.append((n, f, f.cmp))
        lista(f)
lista(raiz)

alvo = len(set(genero_da_ponta.values()))

# A raiz certa e a aresta que separa a ordem do contexto: o contexto e o grupo
# externo que ja esta na arvore, e sem ele qualquer aresta interna "equilibra"
# as pontas tao bem quanto outra, o que desfaz o clado intestinal no desenho.
n_ordem_total = len(genero_da_ponta)
n_ctx_total = sum(1 for f in todas if id(f) not in genero_da_ponta)
sob = {}


def conta_sob(n):
    if not n.filhos:
        d = (1, 0) if id(n) in genero_da_ponta else (0, 1)
    else:
        o = c_ = 0
        for f in n.filhos:
            a_, b_ = conta_sob(f)
            o += a_
            c_ += b_
        d = (o, c_)
    sob[id(n)] = d
    return d


conta_sob(raiz)
tronco = None
for a, b, c in nos:
    o_in, c_in = sob[id(b)]
    so_ordem = (o_in == n_ordem_total and c_in == 0)
    so_contexto = (o_in == 0 and c_in == n_ctx_total and n_ctx_total > 0)
    if so_ordem or so_contexto:
        tronco = (a, b, c)
        break

if tronco is not None:
    ma, mb_, mc = tronco
    orig_de = {}
    raiz = enraiza_em(adj, ma, mb_, mc)
    ok, _ = conta_monofileticos(raiz)
    print("reenraizamento: no tronco da ordem (contexto como grupo externo)")
    print("   %d de %d generos monofileticos" % (ok, alvo))
else:
    print("aviso: nao achei a aresta que separa ordem e contexto;")
    print("       enraizando pelo criterio de monofilia + equilibrio")
    melhor = None
    for a, b, c in nos:
        orig_de = {}
        r = enraiza_em(adj, a, b, c)
        ok, deseq = conta_monofileticos(r)
        chave_ord = (-ok, deseq)
        if melhor is None or chave_ord < melhor[0]:
            melhor = (chave_ord, a, b, c, ok)
        if ok == alvo and deseq == 0:
            break
    _, ma, mb_, mc, ok = melhor
    orig_de = {}
    raiz = enraiza_em(adj, ma, mb_, mc)
    print("   %d de %d generos monofileticos" % (ok, alvo))
if ok < alvo:
    print("   aviso: algum genero nao e monofiletico nessa raiz")
todas = folhas(raiz)
da_ordem = [(f, genero_da_ponta[orig_de[id(f)]], None) for f in todas
            if id(f) in orig_de and orig_de[id(f)] in genero_da_ponta]
acc_de = {}
for f in todas:
    m = ACC.search(f.nome)
    if m:
        acc_de[id(f)] = chave(m.group(0))
da_ordem = [(f, g, acc_de.get(id(f))) for f, g, _ in da_ordem]
por_genero = defaultdict(list)
for f, g, k in da_ordem:
    por_genero[g].append((f, k))

# marcar, para cada no, quais generos da ordem ele contem
conteudo = {}

def desce(n):
    if not n.filhos:
        g = next((g for f, g, k in da_ordem if f is n), None)
        conteudo[id(n)] = {g} if g else set()
    else:
        s = set()
        for f in n.filhos:
            desce(f)
            s |= conteudo[id(f)]
        conteudo[id(n)] = s
    return conteudo[id(n)]

desce(raiz)

# para cada genero, o no mais alto que contem so ele
topo = {}
def acha(n):
    c = conteudo[id(n)]
    if len(c) == 1 and c:
        g = next(iter(c))
        if g not in topo:
            topo[g] = n
        return
    for f in n.filhos:
        acha(f)
acha(raiz)

faltam = [g for g in por_genero if g not in topo]
if faltam:
    print("aviso: generos nao monofileticos ou ausentes: %s" % ", ".join(faltam))

# arvore colapsada: so os caminhos que levam aos nos de topo
colap = {}
def constroi(n):
    c = conteudo[id(n)] & set(topo)
    if not c:
        return None
    for g, t in topo.items():
        if n is t:
            novo = No(g, n.cmp)
            colap[id(novo)] = g
            return novo
    filhos = [constroi(f) for f in n.filhos]
    filhos = [f for f in filhos if f is not None]
    if not filhos:
        return None
    if len(filhos) == 1:
        filhos[0].cmp += n.cmp
        return filhos[0]
    novo = No("", n.cmp)
    for f in filhos:
        f.pai = novo
    novo.filhos = filhos
    return novo

arv = constroi(raiz)
if arv is None:
    fim("nao consegui construir a arvore de generos")
pontas = folhas(arv)
print("arvore de generos: %d pontas" % len(pontas))

# ---------------------------------------------------------------- posicoes
ys, x0 = {}, {}

def coord(n, x=0.0, cont=[0]):
    x0[id(n)] = x + n.cmp
    if not n.filhos:
        ys[id(n)] = cont[0]
        cont[0] += 1
    else:
        for f in n.filhos:
            coord(f, x0[id(n)], cont)
        ys[id(n)] = sum(ys[id(f)] for f in n.filhos) / len(n.filhos)

coord(arv, -arv.cmp)
n_pontas = len(pontas)

# ---------------------------------------------------------------- estatisticas
def mediana(v):
    v = sorted(v)
    n = len(v)
    if not n:
        return None
    return v[n // 2] if n % 2 else (v[n // 2 - 1] + v[n // 2]) / 2.0

est = {}
for g, membros in por_genero.items():
    mbs = [tam_de[k] for f, k in membros if k in tam_de]
    frs = [info[k]["fr"] for f, k in membros if k in info]
    habs = [hab_de[k] for f, k in membros if k in hab_de]
    cont = defaultdict(int)
    for h in habs:
        cont[h] += 1
    est[g] = {"mb": mediana(mbs),
              "mb_lo": min(mbs) if mbs else None,
              "mb_hi": max(mbs) if mbs else None,
              "fr": mediana(frs),
              "fr_lo": min(frs) if frs else None,
              "fr_hi": max(frs) if frs else None,
              "n": len(membros), "n_mb": len(mbs), "n_fr": len(frs),
              "hab": cont, "n_hab": len(habs)}

print("")
print("%-12s %4s %4s %7s %4s %7s  %s" % (
    "genero", "n", "n_mb", "Mb", "n_fr", "frac", "habitat"))
for g in sorted(est, key=lambda g: -(est[g]["mb"] or 0)):
    e = est[g]
    top = sorted(e["hab"].items(), key=lambda kv: -kv[1])[:3]
    print("%-12s %4d %4d %7s %4d %7s  %s" % (
        g, e["n"], e["n_mb"],
        "%.2f" % e["mb"] if e["mb"] is not None else "-",
        e["n_fr"],
        "%.3f" % e["fr"] if e["fr"] is not None else "-",
        ", ".join("%s %d" % t for t in top) or "(sem dado)"))

presentes = sorted({h for g in est for h in est[g]["hab"]})
def posicao(h):
    for i, chv in enumerate(ORDEM_HAB):
        if chv in h or h in chv:
            return i
    return len(ORDEM_HAB)
usados = sorted(presentes, key=lambda h: (posicao(h), h))
EXTRA = ["#6b4423", "#c9a227", "#3f7d53", "#3b7ea1", "#b3376b", "#8e3b8e",
         "#7a7a7a", "#a4763a", "#5f8a6a", "#7a9e4f"]
for i, h in enumerate(usados):
    if h not in COR_HAB:
        COR_HAB[h] = EXTRA[i % len(EXTRA)]
print("\nhabitats presentes: %s" % ", ".join(usados))

# ---------------------------------------------------------------- desenho
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

plt.rcParams.update({
    "font.size": 8, "axes.labelsize": 9, "xtick.labelsize": 8,
    "ytick.labelsize": 8, "legend.fontsize": 7.5,
    "axes.edgecolor": INK, "axes.linewidth": 0.8,
    "xtick.direction": "out", "ytick.direction": "out",
    "pdf.fonttype": 42, "ps.fonttype": 42,
})

alt = max(2.8, 0.42 * n_pontas + 1.5)
fig, eixos = plt.subplots(
    1, 4, figsize=(7.2, alt), sharey=True,
    gridspec_kw={"width_ratios": [2.2, 1.15, 1.05, 1.5], "wspace": 0.42})
ax_t, ax_s, ax_h, ax_f = eixos

# --- arvore
def ramos(n):
    if n.pai is not None:
        ax_t.plot([x0[id(n.pai)], x0[id(n)]], [ys[id(n)], ys[id(n)]],
                  color=INK, lw=1.0, solid_capstyle="round")
    if n.filhos:
        yy = [ys[id(f)] for f in n.filhos]
        ax_t.plot([x0[id(n)], x0[id(n)]], [min(yy), max(yy)], color=INK, lw=1.0)
        for f in n.filhos:
            ramos(f)

ramos(arv)
xmax = max(x0.values())
for p in pontas:
    ax_t.plot([x0[id(p)], xmax * 1.02], [ys[id(p)], ys[id(p)]],
              color=CLARO, lw=0.7, ls=(0, (1, 2)), zorder=0)
ax_t.set_yticks([ys[id(p)] for p in pontas])
ax_t.set_yticklabels([p.nome for p in pontas])
for rot, p in zip(ax_t.get_yticklabels(), pontas):
    # codigo de placeholder do GTDB (CAYRFU01, RGIG3641) nao leva italico
    rot.set_fontstyle("normal" if re.fullmatch(r"[A-Z0-9]+\d", p.nome)
                      else "italic")
ax_t.set_ylim(-0.7, n_pontas - 0.3)
ax_t.set_xlim(-xmax * 0.02, xmax * 1.04)
ax_t.set_xlabel("substitutions per site")
for lado in ("top", "right", "left"):
    ax_t.spines[lado].set_visible(False)
ax_t.tick_params(axis="y", length=0)

# --- tamanho
for p in pontas:
    g, y = p.nome, ys[id(p)]
    e = est.get(g)
    if not e or e["mb"] is None:
        continue
    ax_s.barh(y, e["mb"], height=0.5, color=LARANJA, alpha=0.85, zorder=2)
    ax_s.plot([e["mb_lo"], e["mb_hi"]], [y, y], color=INK, lw=0.9, zorder=3)
ax_s.set_xlabel("genome size (Mb)")
ax_s.set_xlim(left=0)
for lado in ("top", "right"):
    ax_s.spines[lado].set_visible(False)

# --- habitat
for p in pontas:
    g, y = p.nome, ys[id(p)]
    e = est.get(g)
    if not e or not e["n_hab"]:
        continue
    esq = 0.0
    for h in usados:
        v = e["hab"].get(h, 0)
        if not v:
            continue
        w = 100.0 * v / e["n_hab"]
        ax_h.barh(y, w, left=esq, height=0.5, color=COR_HAB.get(h, "#b0b0b0"),
                  edgecolor="white", lw=0.4, zorder=2)
        esq += w
ax_h.set_xlabel("habitat (%)")
ax_h.set_xlim(0, 100)
ax_h.set_xticks([0, 50, 100])
for lado in ("top", "right"):
    ax_h.spines[lado].set_visible(False)

# --- fracao anotavel
for p in pontas:
    g, y = p.nome, ys[id(p)]
    e = est.get(g)
    if not e or e["fr"] is None:
        continue
    ax_f.plot([e["fr_lo"], e["fr_hi"]], [y, y], color=INK, lw=0.9, zorder=2)
    ax_f.scatter([e["fr"]], [y], s=30, facecolor=AZUL, edgecolor="white",
                 lw=0.6, zorder=3)
ax_f.set_xlabel("CDS with a KO assigned")
for lado in ("top", "right"):
    ax_f.spines[lado].set_visible(False)
ax_f.margins(x=0.12)

ncol = 4 if len(usados) > 4 else max(1, len(usados))
nlin = (len(usados) + ncol - 1) // ncol
base = min(0.34, (0.62 + 0.20 * nlin) / alt)
fig.subplots_adjust(left=0.145, right=0.955, top=0.975, bottom=base)
fig.legend(handles=[Patch(facecolor=COR_HAB.get(h, "#b0b0b0"),
                          label=TRAD.get(h, h))
                    for h in usados],
           loc="lower center", ncol=ncol, frameon=False,
           bbox_to_anchor=(0.5, 0.004), handlelength=1.1, handleheight=0.9,
           columnspacing=1.4)
os.makedirs(os.path.dirname(OUT) or ".", exist_ok=True)
fig.savefig(OUT)
plt.close(fig)
print("\nescrito: %s" % OUT)
fim()
