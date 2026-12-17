#!/usr/bin/env python3
"""
04_pic_rooted.py -- PIC com a arvore enraizada onde deve, e controle de
fragmentacao para a fracao anotavel.

DOIS CONSERTOS SOBRE O 03.

1. ENRAIZAMENTO. O 03 rodou o PIC sobre a arvore podada com a raiz onde o
   IQ-TREE a deixou, que e arbitraria. A raiz caiu dentro do clado intestinal,
   entao clados verdadeiros apareceram como complementos e o lado que contrai
   ficou com 3 contrastes em vez de 13. Aqui a arvore e reenraizada na aresta
   que separa o ramo que expande do que contrai, que e a divisao mais profunda
   da ordem, antes de qualquer contraste.

2. FRAGMENTACAO. A fracao de CDS com KO atribuido cai de 0,45 para 0,28 com o
   tamanho, r = -0,97. Gene parcial nao atinge o limiar do KOfam, e montagem
   fragmentada produz gene parcial: se os genomas grandes forem mais
   fragmentados, a correlacao e artefato. Este script traz contagem de contigs
   e N50 dos metadados do GTDB e pergunta se o tamanho ainda explica a fracao
   anotavel quando a fragmentacao entra no modelo.

Uso:
    python3 04_pic_rooted.py <arvore.treefile> <kofam_hits_full.tsv> \\
            <ko00001.keg> <conjunto.tsv> <qualidade_gtdb.tsv> <tips.tsv> \\
            <assinaturas.tsv> <bac120_metadata.tsv.gz> <prefixo_saida> \\
            [--min-compl 90] [--max-cont 5]
"""
import csv
import gzip
import math
import re
import sys
from collections import defaultdict
from statistics import median

VIA = {"09100", "09120", "09130", "09140"}
FAMILIA = {"09180", "09190"}
EXP = {"CAYRFU01", "JADMJV01", "QWHO01", "JAEXNA01"}
CON = {"Xenobium", "CAZQPM01", "JAFSXO01", "RGIG3641", "Bruticola"}
MIN_BL = 1e-7

chave = lambda a: (a or "").strip().rstrip("\r").split("_", 1)[-1]
le = lambda c: [{k: (v or "").strip().rstrip("\r") for k, v in r.items()}
                for r in csv.DictReader(open(c, encoding="utf-8", errors="replace"),
                                        delimiter="\t")]


def parse(nwk):
    s = nwk.strip().rstrip(";")
    pos = 0

    def no():
        nonlocal pos
        if s[pos] == "(":
            pos += 1
            fs = [no()]
            while s[pos] == ",":
                pos += 1
                fs.append(no())
            pos += 1
        else:
            fs = []
        i = pos
        while pos < len(s) and s[pos] not in ",();":
            pos += 1
        rot, _, bl = s[i:pos].partition(":")
        try:
            bl = float(bl)
        except ValueError:
            bl = 0.0
        return {"rot": rot.strip("'\""), "bl": bl, "f": fs}
    return no()


def poda(nd, manter):
    if not nd["f"]:
        return dict(nd) if nd["rot"] in manter else None
    fs = [x for x in (poda(f, manter) for f in nd["f"]) if x]
    if not fs:
        return None
    if len(fs) == 1:
        fs[0] = dict(fs[0]); fs[0]["bl"] += nd["bl"]
        return fs[0]
    return {"rot": nd["rot"], "bl": nd["bl"], "f": fs}


def limpa(nd):
    """Suprime nos de filho unico, somando o comprimento ao filho."""
    if not nd["f"]:
        return dict(nd)
    fs = [limpa(f) for f in nd["f"]]
    if len(fs) == 1:
        f = fs[0]
        f["bl"] = f.get("bl", 0.0) + nd.get("bl", 0.0)
        return f
    return {"rot": nd["rot"], "bl": nd["bl"], "f": fs}


def pontas(nd):
    return [nd["rot"]] if not nd["f"] else [p for f in nd["f"] for p in pontas(f)]


def reenraiza(raiz, alvo):
    """Reenraiza na aresta acima do clado cujo conjunto de pontas e 'alvo'."""
    todas = set(pontas(raiz))
    if alvo == todas or not alvo:
        return None

    def acha(nd, pai_cadeia):
        s = set(pontas(nd))
        if s == alvo or (todas - s) == alvo:
            return nd, pai_cadeia
        for i, f in enumerate(nd["f"]):
            r = acha(f, pai_cadeia + [(nd, i)])
            if r:
                return r
        return None

    r = acha(raiz, [])
    if not r:
        return None
    alvo_nd, cadeia = r
    if not cadeia:
        return raiz
    # reconstroi o "resto" subindo a cadeia, invertendo pai/filho
    pai, idx = cadeia[-1]
    resto = {"rot": pai["rot"], "bl": pai["bl"],
             "f": [f for j, f in enumerate(pai["f"]) if j != idx]}
    for pai2, idx2 in reversed(cadeia[:-1]):
        irmaos = [f for j, f in enumerate(pai2["f"]) if j != idx2]
        resto = {"rot": pai2["rot"], "bl": pai2["bl"], "f": irmaos + [resto]}
    resto = limpa(resto)
    meio = max(alvo_nd["bl"], MIN_BL) / 2.0
    a = dict(alvo_nd); a["bl"] = meio
    b = dict(resto); b["bl"] = meio
    return {"rot": "", "bl": 0.0, "f": [a, b]}


def pic(raiz, valor):
    out = []

    def desce(nd):
        if not nd["f"]:
            return valor[nd["rot"]], max(nd["bl"], MIN_BL), {nd["rot"]}
        dados = [desce(f) for f in nd["f"]]
        if len(dados) == 1:
            x, v, sset = dados[0]
            return x, v + max(nd["bl"], MIN_BL), sset
        while len(dados) > 2:
            (x1, v1, s1), (x2, v2, s2) = dados[0], dados[1]
            out.append(((x1 - x2) / math.sqrt(v1 + v2), s1 | s2))
            dados = [((x1 / v1 + x2 / v2) / (1 / v1 + 1 / v2),
                      (v1 * v2) / (v1 + v2), s1 | s2)] + dados[2:]
        (x1, v1, s1), (x2, v2, s2) = dados
        out.append(((x1 - x2) / math.sqrt(v1 + v2), s1 | s2))
        return ((x1 / v1 + x2 / v2) / (1 / v1 + 1 / v2),
                max(nd["bl"], MIN_BL) + (v1 * v2) / (v1 + v2), s1 | s2)
    desce(raiz)
    return out


def reg0(xs, ys):
    n = len(xs)
    if n < 4:
        return None
    sxx = sum(x * x for x in xs)
    if sxx == 0:
        return None
    b = sum(x * y for x, y in zip(xs, ys)) / sxx
    sse = sum((y - b * x) ** 2 for x, y in zip(xs, ys))
    se = math.sqrt(sse / (n - 1) / sxx) if n > 1 and sse > 0 else 0.0
    return b, se, n


def mlr(ys, Xs):
    """Minimos quadrados com intercepto. Xs = lista de colunas."""
    n = len(ys)
    cols = [[1.0] * n] + Xs
    k = len(cols)
    A = [[sum(cols[i][t] * cols[j][t] for t in range(n)) for j in range(k)] for i in range(k)]
    b = [sum(cols[i][t] * ys[t] for t in range(n)) for i in range(k)]
    for i in range(k):                       # Gauss
        p = max(range(i, k), key=lambda r: abs(A[r][i]))
        A[i], A[p] = A[p], A[i]; b[i], b[p] = b[p], b[i]
        if abs(A[i][i]) < 1e-12:
            return None
        for r in range(i + 1, k):
            f = A[r][i] / A[i][i]
            for c in range(i, k):
                A[r][c] -= f * A[i][c]
            b[r] -= f * b[i]
    coef = [0.0] * k
    for i in reversed(range(k)):
        coef[i] = (b[i] - sum(A[i][j] * coef[j] for j in range(i + 1, k))) / A[i][i]
    yh = [sum(coef[j] * cols[j][t] for j in range(k)) for t in range(n)]
    my = sum(ys) / n
    sse = sum((y - h) ** 2 for y, h in zip(ys, yh))
    sst = sum((y - my) ** 2 for y in ys)
    return coef, (1 - sse / sst if sst else 0.0), n


def pear(xs, ys):
    n = len(xs); mx, my = sum(xs) / n, sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs); syy = sum((y - my) ** 2 for y in ys)
    if sxx == 0 or syy == 0:
        return 0.0
    return sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / math.sqrt(sxx * syy)


def brite(caminho):
    via, fam = {}, {}
    a = b = None
    for ln in open(caminho, encoding="utf-8", errors="replace"):
        if not ln or ln[0] not in "ABCD":
            continue
        corpo = ln[1:].strip().lstrip("<b>").rstrip("</b>").strip()
        if ln[0] == "A":
            m = re.match(r"(\d{5})\s+(.*)", corpo); a, b = (m.group(1) if m else None), None
        elif ln[0] == "B":
            m = re.match(r"(\d{5})\s+(.*)", corpo); b = m.group(2).strip() if m else None
        elif ln[0] == "D" and a and b:
            m = re.match(r"(K\d{5})", corpo)
            if m:
                (via if a in VIA else fam if a in FAMILIA else {}).setdefault(m.group(1), b)
    cat = dict(fam); cat.update(via)
    return cat


def hits(caminho):
    with open(caminho, encoding="utf-8", errors="replace") as fh:
        fh.readline(); prim = fh.readline().rstrip("\n\r").split("\t")
    i_ko = next(i for i, v in enumerate(prim) if re.fullmatch(r"K\d{5}", v.strip()))
    i_ac = next(i for i, v in enumerate(prim) if re.search(r"GC[AF]_\d+\.\d+", v))
    d, c = defaultdict(set), defaultdict(int)
    with open(caminho, encoding="utf-8", errors="replace") as fh:
        fh.readline()
        for ln in fh:
            p = ln.rstrip("\n\r").split("\t")
            if len(p) <= max(i_ko, i_ac):
                continue
            m = re.search(r"GC[AF]_\d+\.\d+", p[i_ac]); k = p[i_ko].strip()
            if m and re.fullmatch(r"K\d{5}", k):
                a = chave(m.group(0)); d[a].add(k); c[a] += 1
    return d, c


def main():
    argv = list(sys.argv[1:])
    min_compl, max_cont = 90.0, 5.0
    for flag in ("--min-compl", "--max-cont"):
        if flag in argv:
            i = argv.index(flag); v = float(argv[i + 1])
            if flag == "--min-compl":
                min_compl = v
            else:
                max_cont = v
            argv = argv[:i] + argv[i + 2:]
    args = [a for a in argv if not a.startswith("--")]
    if len(args) < 9:
        sys.exit(__doc__)
    (arv_f, hits_f, keg_f, conj_f, qual_f, tips_f, assin_f, meta_f, prefixo) = args[:9]

    cat_de = brite(keg_f)
    kos, cop = hits(hits_f)
    conj = {chave(r["Assembly accession"]): r for r in le(conj_f)}
    qual = {}
    for ln in open(qual_f, encoding="utf-8", errors="replace"):
        p = ln.rstrip("\n\r").split("\t")
        if len(p) >= 3:
            try:
                qual[chave(p[0])] = (float(p[1]), float(p[2]))
            except ValueError:
                pass
    tam = {}
    for r in le(tips_f):
        c = next((c for c in r if "corrected size" in c.lower()), None)
        if c and r.get("Assembly accession"):
            try:
                tam[chave(r["Assembly accession"])] = float(r[c])
            except ValueError:
                pass
    cds = {}
    for r in le(assin_f):
        try:
            cds[chave(r["Assembly accession"])] = int(float(r["CDS"]))
        except (KeyError, ValueError):
            pass

    cand = defaultdict(list)
    for k, r in conj.items():
        g = r.get("Genus", "").strip()
        if g not in EXP | CON or k not in qual or k not in kos or k not in tam:
            continue
        c, t = qual[k]
        if c >= min_compl and t <= max_cont:
            cand[(r.get("Species") or g).strip()].append((c - 5 * t, k, g))
    reps = {max(v)[1]: max(v)[2] for v in cand.values()}
    print(f">> {len(reps)} especies  "
          f"({sum(1 for g in reps.values() if g in EXP)} expansao, "
          f"{sum(1 for g in reps.values() if g in CON)} contracao)")

    # ---------- fragmentacao, dos metadados ----------
    alvo = set(reps)
    frag = {}
    with gzip.open(meta_f, "rt", encoding="utf-8", errors="replace") as fh:
        cab = fh.readline().rstrip("\n\r").split("\t")
        i_a = cab.index("accession")
        i_c = next((i for i, c in enumerate(cab) if c == "contig_count"), None)
        i_n = next((i for i, c in enumerate(cab) if c == "n50_contigs"), None)
        print(f"   metadados: contig_count col {i_c}, n50_contigs col {i_n}")
        for ln in fh:
            p = ln.rstrip("\n\r").split("\t")
            if len(p) <= max(i_a, i_c or 0, i_n or 0):
                continue
            k = chave(p[i_a].replace("GB_", "").replace("RS_", ""))
            if k in alvo:
                try:
                    frag[k] = (float(p[i_c]), float(p[i_n]))
                except (ValueError, TypeError):
                    pass
    print(f"   fragmentacao recuperada para {len(frag)}/{len(alvo)} representantes")

    # ---------- arvore enraizada ----------
    raiz = parse(open(arv_f, encoding="utf-8").read())
    mapa = {}

    def anda(nd):
        if not nd["f"]:
            m = re.search(r"GC[AF]_\d+\.\d+", nd["rot"])
            if m and chave(m.group(0)) in reps:
                mapa[nd["rot"]] = chave(m.group(0))
        for f in nd["f"]:
            anda(f)
    anda(raiz)
    pod = limpa(poda(raiz, set(mapa)))
    gen_de = {rot: reps[k] for rot, k in mapa.items()}
    alvo_exp = {rot for rot in mapa if gen_de[rot] in EXP}
    nova = reenraiza(pod, frozenset(alvo_exp))
    if nova is None:
        print("   !! nao achei a aresta que separa os dois ramos; "
              "seguindo com a raiz anterior")
        nova = pod
    else:
        print("   arvore reenraizada na divisao expansao|contracao")
    pod = limpa(nova)

    cx = {rot: math.log10(tam[mapa[rot]]) for rot in mapa}
    cs_x = pic(pod, cx)

    def lado(s):
        gs = {gen_de[p] for p in s}
        return "expanding" if gs <= EXP else "contracting" if gs <= CON else "deep"
    print(f"   contrastes: {len(cs_x)}  "
          f"({sum(1 for _, s in cs_x if lado(s)=='expanding')} expansao, "
          f"{sum(1 for _, s in cs_x if lado(s)=='contracting')} contracao, "
          f"{sum(1 for _, s in cs_x if lado(s)=='deep')} profundos)")

    def exps(v):
        cy = pic(pod, v)
        pares = [(a, b, lado(s)) for (a, s), (b, _) in zip(cs_x, cy)]
        return {nome: reg0([a for a, b, L in pares if nome == "all" or L == nome],
                           [b for a, b, L in pares if nome == "all" or L == nome])
                for nome in ("all", "expanding", "contracting")}

    tot = exps({rot: math.log10(max(len(kos[mapa[rot]]), 1)) for rot in mapa})
    print(f"\n   expoente PIC do TOTAL: {tot['all'][0]:+.2f} +/- {tot['all'][1]:.2f} "
          f"(n={tot['all'][2]})")

    cats = sorted({c for c in cat_de.values()})
    linhas = []
    for cat in cats:
        v = {rot: sum(1 for ko in kos[mapa[rot]] if cat_de.get(ko) == cat) for rot in mapa}
        if sum(1 for x in v.values() if x > 0) < len(mapa) * 0.5:
            continue
        o = exps({rot: math.log10(max(v[rot], 1)) for rot in mapa})
        L = {"Category": cat}
        for nome, tag in (("all", "all"), ("expanding", "exp"), ("contracting", "con")):
            r = o[nome]
            L[f"PIC {tag}"] = f"{r[0]:.2f}" if r else ""
            L[f"PIC {tag} se"] = f"{r[1]:.2f}" if r else ""
            L[f"PIC {tag} n"] = r[2] if r else 0
        a, b = o["expanding"], o["contracting"]
        if a and b and (a[1] or b[1]):
            sed = math.sqrt(a[1] ** 2 + b[1] ** 2)
            L["difference"] = f"{a[0]-b[0]:+.2f}"
            L["z"] = f"{(a[0]-b[0])/sed:+.2f}" if sed > 0 else ""
        else:
            L["difference"] = L["z"] = ""
        linhas.append(L)

    with open(f"{prefixo}_pic_rooted.tsv", "w", newline="", encoding="utf-8") as out:
        w = csv.DictWriter(out, fieldnames=list(linhas[0]), delimiter="\t", lineterminator="\n")
        w.writeheader(); w.writerows(linhas)
    print(f">> escrito {prefixo}_pic_rooted.tsv")

    print(f"\n==== expoentes PIC, arvore enraizada (total = {tot['all'][0]:+.2f}) ====")
    print(f"{'categoria':42s} {'todos':>7} {'exp':>7} {'contr':>7} {'dif':>7} {'z':>6}")
    for L in sorted(linhas, key=lambda L: -abs(float(L["z"]) if L["z"] else 0)):
        print(f"{L['Category'][:42]:42s} {L['PIC all']:>7} {L['PIC exp']:>7} "
              f"{L['PIC con']:>7} {L['difference']:>7} {L['z']:>6}")

    # ---------- fracao anotavel com controle ----------
    print("\n==== fracao anotavel: tamanho contra fragmentacao ====")
    pts = [(reps[k], tam[k], cop[k] / cds[k], frag[k][0], frag[k][1])
           for k in reps if k in cds and cds[k] > 0 and k in frag]
    print(f"   n = {len(pts)}")
    y = [p[2] for p in pts]
    x_tam = [math.log10(p[1]) for p in pts]
    x_ctg = [math.log10(max(p[3], 1)) for p in pts]
    x_n50 = [math.log10(max(p[4], 1)) for p in pts]
    x_dens = [math.log10(max(p[3], 1) / p[1]) for p in pts]
    for nome, xx in (("log tamanho (Mb)", x_tam), ("log n contigs", x_ctg),
                     ("log N50", x_n50), ("log contigs por Mb", x_dens)):
        print(f"   r(fracao anotavel, {nome:20s}) = {pear(xx, y):+.3f}")
    print(f"   r(log tamanho, log n contigs) = {pear(x_tam, x_ctg):+.3f}   "
          f"r(log tamanho, log contigs por Mb) = {pear(x_tam, x_dens):+.3f}")
    for nome, cols in (("so tamanho", [x_tam]),
                       ("tamanho + n contigs", [x_tam, x_ctg]),
                       ("tamanho + contigs por Mb", [x_tam, x_dens]),
                       ("tamanho + N50", [x_tam, x_n50])):
        m = mlr(y, cols)
        if m:
            coef, r2, n = m
            print(f"   {nome:26s} b_tamanho = {coef[1]:+.3f}"
                  + (f"   b_outro = {coef[2]:+.3f}" if len(coef) > 2 else "            ")
                  + f"   R2 = {r2:.3f}")
    print("\n   Se b_tamanho se mantiver perto de -0,32 com a fragmentacao no modelo,")
    print("   a queda da fracao anotavel e do tamanho e nao da montagem.")
    print("---- FIM ----")


if __name__ == "__main__":
    main()
