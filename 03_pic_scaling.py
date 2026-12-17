#!/usr/bin/env python3
"""
03_pic_scaling.py -- escala funcional sob contrastes filogeneticos
independentes, e fracao anotavel do genoma contra tamanho.

POR QUE. O 02 regrediu 47 genomas como se fossem pontos independentes, e 30
deles sao Bruticola. Trinta pontos de um genero sao um ponto filogenetico: a
inclinacao que sai dali pode ser variacao dentro de um genero projetada como se
fosse lei da ordem. Contrastes independentes de Felsenstein resolvem isso --
cada contraste e uma comparacao entre ramos irmaos, e so ha tantos contrastes
quantos nos internos.

DESENHO. Um representante por especie, o de melhor qualidade (completude menos
cinco vezes a contaminacao), para evitar ramos de comprimento ~0 entre
coespecificos, que inflam contrastes. A arvore e podada para esses
representantes, nos de grau 2 sao suprimidos somando comprimentos, e o PIC roda
sobre log10(tamanho) e log10(contagem). A regressao dos contrastes passa pela
ORIGEM, como manda o metodo: contraste nao tem sinal definido.

CADA CONTRASTE E ATRIBUIDO A UM RAMO -- expansao, contracao, ou profundo, se o
no estiver acima da divisao da ordem -- para testar se os dois lados tem
expoentes diferentes com dados independentes.

SEGUNDA PERGUNTA. O expoente do total em KOs distintos deu +0,54: genomas
grandes teriam pouco repertorio anotavel a mais. Isso se verifica direto,
dividindo o numero de proteinas com KO pelo numero de CDS. Se a fracao
anotavel cair com o tamanho, os genomas grandes sao grandes sobretudo em genes
que o KEGG nao classifica, e toda a analise de categorias descreve uma minoria
do genoma.

Uso:
    python3 03_pic_scaling.py <arvore.treefile> <kofam_hits_full.tsv> \\
            <ko00001.keg> <conjunto.tsv> <qualidade_gtdb.tsv> <tips.tsv> \\
            <assinaturas.tsv> <prefixo_saida> [--min-compl 90] [--max-cont 5]
"""
import csv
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


# ---------------- arvore ----------------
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
        bruto = s[i:pos]
        rot, _, bl = bruto.partition(":")
        try:
            bl = float(bl)
        except ValueError:
            bl = 0.0
        return {"rot": rot.strip("'\""), "bl": bl, "f": fs}
    return no()


def poda(nd, manter):
    """Devolve subarvore so com as pontas em 'manter', grau 2 suprimido."""
    if not nd["f"]:
        return dict(nd) if nd["rot"] in manter else None
    fs = [x for x in (poda(f, manter) for f in nd["f"]) if x]
    if not fs:
        return None
    if len(fs) == 1:
        fs[0]["bl"] += nd["bl"]
        return fs[0]
    return {"rot": nd["rot"], "bl": nd["bl"], "f": fs}


def pic(raiz, valor):
    """Felsenstein. Devolve lista de (contraste, no), pos-ordem."""
    out = []

    def desce(nd):
        if not nd["f"]:
            return valor[nd["rot"]], max(nd["bl"], MIN_BL), {nd["rot"]}
        dados = [desce(f) for f in nd["f"]]
        while len(dados) > 2:                      # politomia: resolve arbitrariamente
            (x1, v1, s1), (x2, v2, s2) = dados[0], dados[1]
            c = (x1 - x2) / math.sqrt(v1 + v2)
            out.append((c, s1 | s2))
            xk = (x1 / v1 + x2 / v2) / (1 / v1 + 1 / v2)
            vk = (v1 * v2) / (v1 + v2)
            dados = [(xk, vk, s1 | s2)] + dados[2:]
        (x1, v1, s1), (x2, v2, s2) = dados
        c = (x1 - x2) / math.sqrt(v1 + v2)
        out.append((c, s1 | s2))
        xk = (x1 / v1 + x2 / v2) / (1 / v1 + 1 / v2)
        vk = max(nd["bl"], MIN_BL) + (v1 * v2) / (v1 + v2)
        return xk, vk, s1 | s2
    desce(raiz)
    return out


def reg0(xs, ys):
    """Regressao pela origem: b, se, r2, n."""
    n = len(xs)
    if n < 4:
        return None
    sxx = sum(x * x for x in xs)
    if sxx == 0:
        return None
    b = sum(x * y for x, y in zip(xs, ys)) / sxx
    sse = sum((y - b * x) ** 2 for x, y in zip(xs, ys))
    sst = sum(y * y for y in ys)
    se = math.sqrt(sse / (n - 1) / sxx) if n > 1 and sse > 0 else 0.0
    return b, se, (1 - sse / sst if sst > 0 else 0.0), n


# ---------------- dados ----------------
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
        cab = fh.readline().rstrip("\n\r").split("\t")
        prim = fh.readline().rstrip("\n\r").split("\t")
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
    print(f"   {sum(c.values())} acertos, {len(d)} genomas  (colunas {cab[i_ac]!r}, {cab[i_ko]!r})")
    return d, c


def main():
    argv = [a for a in sys.argv[1:]]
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
    if len(args) < 8:
        sys.exit(__doc__)
    arv_f, hits_f, keg_f, conj_f, qual_f, tips_f, assin_f, prefixo = args[:8]

    cat_de = brite(keg_f)
    print(">> anotacao"); kos, cop = hits(hits_f)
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

    # -------- um representante por especie --------
    cand = defaultdict(list)
    for k, r in conj.items():
        g = r.get("Genus", "").strip()
        if g not in EXP | CON or k not in qual or k not in kos or k not in tam:
            continue
        c, t = qual[k]
        if c < min_compl or t > max_cont:
            continue
        cand[(r.get("Species") or g).strip()].append((c - 5 * t, k, g))
    reps = {max(v)[1]: max(v)[2] for v in cand.values()}
    print(f"\n>> {len(reps)} especies representadas "
          f"({sum(1 for g in reps.values() if g in EXP)} no ramo que expande, "
          f"{sum(1 for g in reps.values() if g in CON)} no que contrai)")

    # -------- arvore podada --------
    raiz = parse(open(arv_f, encoding="utf-8").read())
    def rotulo_para_chave(r):
        m = re.search(r"GC[AF]_\d+\.\d+", r)
        return chave(m.group(0)) if m else None
    mapa = {}
    def anda(nd):
        if not nd["f"]:
            k = rotulo_para_chave(nd["rot"])
            if k in reps:
                mapa[nd["rot"]] = k
        for f in nd["f"]:
            anda(f)
    anda(raiz)
    print(f"   pontas da arvore casadas com representantes: {len(mapa)}")
    pod = poda(raiz, set(mapa))
    if pod is None:
        sys.exit("!! poda vazia")
    gen_de = {rot: reps[k] for rot, k in mapa.items()}
    acc_de = mapa

    cats = sorted({c for c in cat_de.values()})
    def conta(k, cat, copias):
        if copias:
            return sum(1 for _ in ())  # nao usado
        return sum(1 for ko in kos[k] if cat_de.get(ko) == cat)
    por_cat = {}
    for cat in cats:
        por_cat[cat] = {rot: sum(1 for ko in kos[acc_de[rot]] if cat_de.get(ko) == cat)
                        for rot in mapa}
    total_ko = {rot: len(kos[acc_de[rot]]) for rot in mapa}
    tamanho = {rot: tam[acc_de[rot]] for rot in mapa}

    def lado(pontas):
        gs = {gen_de[p] for p in pontas}
        if gs <= EXP:
            return "expanding"
        if gs <= CON:
            return "contracting"
        return "deep"

    cx = {rot: math.log10(tamanho[rot]) for rot in mapa}
    cs_x = pic(pod, cx)
    print(f"   contrastes: {len(cs_x)}  "
          f"({sum(1 for _, s in cs_x if lado(s)=='expanding')} expansao, "
          f"{sum(1 for _, s in cs_x if lado(s)=='contracting')} contracao, "
          f"{sum(1 for _, s in cs_x if lado(s)=='deep')} profundos)")

    def exps(valores):
        cy = pic(pod, valores)
        pares = [(a, b, lado(s)) for (a, s), (b, _s2) in zip(cs_x, cy)]
        out = {}
        for nome in ("all", "expanding", "contracting"):
            sub = [(a, b) for a, b, L in pares if nome == "all" or L == nome]
            out[nome] = reg0([a for a, _ in sub], [b for _, b in sub])
        return out

    o_tot = exps({rot: math.log10(max(total_ko[rot], 1)) for rot in mapa})
    print(f"\n   expoente PIC do TOTAL de KOs: "
          f"{o_tot['all'][0]:+.2f} +/- {o_tot['all'][1]:.2f} (n={o_tot['all'][3]})")

    linhas = []
    for cat in cats:
        v = por_cat[cat]
        if sum(1 for rot in mapa if v[rot] > 0) < len(mapa) * 0.5:
            continue
        o = exps({rot: math.log10(max(v[rot], 1)) for rot in mapa})
        L = {"Category": cat}
        for nome, tag in (("all", "all"), ("expanding", "exp"), ("contracting", "con")):
            r = o[nome]
            L[f"PIC {tag} exponent"] = f"{r[0]:.2f}" if r else ""
            L[f"PIC {tag} se"] = f"{r[1]:.2f}" if r else ""
            L[f"PIC {tag} n"] = r[3] if r else 0
        a, b = o["expanding"], o["contracting"]
        if a and b:
            sed = math.sqrt(a[1] ** 2 + b[1] ** 2)
            L["PIC difference"] = f"{a[0]-b[0]:+.2f}"
            L["PIC z"] = f"{(a[0]-b[0])/sed:+.2f}" if sed > 0 else ""
        else:
            L["PIC difference"] = L["PIC z"] = ""
        L["Median, expanding"] = median([v[r_] for r_ in mapa if gen_de[r_] in EXP])
        L["Median, contracting"] = median([v[r_] for r_ in mapa if gen_de[r_] in CON])
        linhas.append(L)

    with open(f"{prefixo}_pic.tsv", "w", newline="", encoding="utf-8") as out:
        w = csv.DictWriter(out, fieldnames=list(linhas[0]), delimiter="\t", lineterminator="\n")
        w.writeheader(); w.writerows(linhas)
    print(f">> escrito {prefixo}_pic.tsv")

    print(f"\n==== expoentes PIC (referencia: total = {o_tot['all'][0]:+.2f}) ====")
    print(f"{'categoria':42s} {'todos':>7} {'+-':>5} {'exp':>7} {'contr':>7} {'z':>6} {'n':>4}")
    def ord_(L):
        try:
            return -abs(float(L["PIC z"]))
        except ValueError:
            return 0.0
    for L in sorted(linhas, key=ord_):
        print(f"{L['Category'][:42]:42s} {L['PIC all exponent']:>7} {L['PIC all se']:>5} "
              f"{L['PIC exp exponent']:>7} {L['PIC con exponent']:>7} "
              f"{L['PIC z']:>6} {L['PIC all n']:>4}")

    # -------- fracao anotavel --------
    print("\n==== fracao de CDS com KO atribuido, contra tamanho ====")
    pts = [(tam[k], cop[k] / cds[k], conj[k].get("Genus", ""), k)
           for k in reps if k in cds and cds[k] > 0]
    pts.sort()
    for mb, fr, g, k in pts:
        pass
    xs = [math.log10(p[0]) for p in pts]
    ys = [p[1] for p in pts]
    n = len(xs); mx, my = sum(xs) / n, sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs); syy = sum((y - my) ** 2 for y in ys)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    print(f"   n = {n}   inclinacao = {sxy/sxx:+.3f} por decada de Mb   "
          f"r = {sxy/math.sqrt(sxx*syy):+.2f}")
    porg = defaultdict(list)
    for mb, fr, g, k in pts:
        porg[g].append((mb, fr))
    for g in sorted(porg, key=lambda x: -median([m for m, _ in porg[x]])):
        v = porg[g]
        print(f"   {g[:12]:12s} n={len(v):2d}  {median([m for m, _ in v]):5.2f} Mb  "
              f"fracao anotavel {median([f for _, f in v]):.3f}")
    print("---- FIM ----")


if __name__ == "__main__":
    main()
