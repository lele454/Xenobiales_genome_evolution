#!/usr/bin/env python3
"""
11_phylum_wide.py -- a fracao anotavel cai com o tamanho no filo inteiro, ou so
em Xenobiales?

POR QUE IMPORTA. O achado central foi medido em 47 genomas de uma ordem. Se a
mesma relacao aparecer nos genomas de contexto -- um ou dois por genero, ao longo
de todo o filo, portanto linhagens independentes e habitats variados -- ela deixa
de ser idiossincrasia de um clado e passa a ser propriedade do filo. Isso tambem
reduz o dano de nao termos Pfam: a objecao "e vies de banco para esta linhagem"
nao sobrevive a 196 genomas dispersos.

O QUE ESTE SCRIPT FAZ. Mede a fracao de CDS com KO atribuido em todos os genomas
do conjunto, regride contra o tamanho em tres recortes (conjunto todo, so a
ordem, so o contexto), repete com fragmentacao no modelo, e refaz sob contrastes
filogeneticos independentes com um representante por especie.

CUIDADO DE DESENHO: o contexto nao tem habitat controlado nem amostragem
uniforme. A relacao testada e tamanho contra fracao anotavel, e nada sobre
habitat deve ser lido dele.

Uso:
    python3 11_phylum_wide.py <kofam_hits_full.tsv> <conjunto.tsv> \\
            <assinaturas.tsv> <qualidade.tsv> <bac120_metadata.tsv.gz> \\
            <arvore.treefile> <prefixo_saida> [--min-compl 90] [--max-cont 5]
"""
import csv
import gzip
import math
import os
import re
import sys
from collections import defaultdict
from statistics import median

MIN_BL = 1e-7
chave = lambda a: (a or "").strip().rstrip("\r").split("_", 1)[-1]
le = lambda c: [{k: (v or "").strip().rstrip("\r") for k, v in r.items()}
                for r in csv.DictReader(open(c, encoding="utf-8", errors="replace"),
                                        delimiter="\t")]


def reg(xs, ys):
    n = len(xs)
    mx, my = sum(xs) / n, sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs); syy = sum((y - my) ** 2 for y in ys)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    if sxx == 0 or syy == 0:
        return 0.0, 0.0, n
    return sxy / sxx, sxy / math.sqrt(sxx * syy), n


def mlr(ys, Xs):
    n = len(ys); cols = [[1.0] * n] + Xs; k = len(cols)
    A = [[sum(cols[i][t] * cols[j][t] for t in range(n)) for j in range(k)] for i in range(k)]
    b = [sum(cols[i][t] * ys[t] for t in range(n)) for i in range(k)]
    for i in range(k):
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
    return coef, (1 - sse / sst if sst else 0.0)


def parse(nwk):
    s = nwk.strip().rstrip(";"); pos = 0
    def no():
        nonlocal pos
        if s[pos] == "(":
            pos += 1; fs = [no()]
            while s[pos] == ",":
                pos += 1; fs.append(no())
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
        f = dict(fs[0]); f["bl"] += nd["bl"]; return f
    return {"rot": nd["rot"], "bl": nd["bl"], "f": fs}


def limpa(nd):
    if not nd["f"]:
        return dict(nd)
    fs = [limpa(f) for f in nd["f"]]
    if len(fs) == 1:
        f = fs[0]; f["bl"] = f.get("bl", 0.0) + nd.get("bl", 0.0); return f
    return {"rot": nd["rot"], "bl": nd["bl"], "f": fs}


def logit(p, eps=1e-3):
    p = min(max(p, eps), 1 - eps)
    return math.log(p / (1 - p))


def pontas_de(nd):
    return [nd["rot"]] if not nd["f"] else [x for f in nd["f"] for x in pontas_de(f)]


def reenraiza(raiz, alvo):
    """Reenraiza na aresta acima do clado cujo conjunto de pontas e 'alvo'."""
    todas = set(pontas_de(raiz))
    if not alvo or alvo == todas:
        return None

    def acha(nd, cadeia):
        sset = set(pontas_de(nd))
        if sset == alvo or (todas - sset) == alvo:
            return nd, cadeia
        for i, f in enumerate(nd["f"]):
            r = acha(f, cadeia + [(nd, i)])
            if r:
                return r
        return None

    r = acha(raiz, [])
    if not r:
        return None
    alvo_nd, cadeia = r
    if not cadeia:
        return raiz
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


def pic2(raiz, valor):
    """Como pic(), mas devolve (contraste, conjunto de pontas) por no."""
    out = []

    def desce(nd):
        if not nd["f"]:
            return valor[nd["rot"]], max(nd["bl"], MIN_BL), {nd["rot"]}
        d = [desce(f) for f in nd["f"]]
        if len(d) == 1:
            x, v, sset = d[0]
            return x, v + max(nd["bl"], MIN_BL), sset
        while len(d) > 2:
            (x1, v1, s1), (x2, v2, s2) = d[0], d[1]
            out.append(((x1 - x2) / math.sqrt(v1 + v2), s1 | s2))
            d = [((x1 / v1 + x2 / v2) / (1 / v1 + 1 / v2),
                  (v1 * v2) / (v1 + v2), s1 | s2)] + d[2:]
        (x1, v1, s1), (x2, v2, s2) = d
        out.append(((x1 - x2) / math.sqrt(v1 + v2), s1 | s2))
        return ((x1 / v1 + x2 / v2) / (1 / v1 + 1 / v2),
                max(nd["bl"], MIN_BL) + (v1 * v2) / (v1 + v2), s1 | s2)
    desce(raiz)
    return out


def pic(raiz, valor):
    out = []
    def desce(nd):
        if not nd["f"]:
            return valor[nd["rot"]], max(nd["bl"], MIN_BL)
        d = [desce(f) for f in nd["f"]]
        if len(d) == 1:
            return d[0][0], d[0][1] + max(nd["bl"], MIN_BL)
        while len(d) > 2:
            (x1, v1), (x2, v2) = d[0], d[1]
            out.append((x1 - x2) / math.sqrt(v1 + v2))
            d = [((x1 / v1 + x2 / v2) / (1 / v1 + 1 / v2), (v1 * v2) / (v1 + v2))] + d[2:]
        (x1, v1), (x2, v2) = d
        out.append((x1 - x2) / math.sqrt(v1 + v2))
        return ((x1 / v1 + x2 / v2) / (1 / v1 + 1 / v2),
                max(nd["bl"], MIN_BL) + (v1 * v2) / (v1 + v2))
    desce(raiz)
    return out


def main():
    argv = list(sys.argv[1:])
    min_compl, max_cont = 90.0, 5.0
    for flag in ("--min-compl", "--max-cont"):
        if flag in argv:
            i = argv.index(flag)
            if flag == "--min-compl":
                min_compl = float(argv[i + 1])
            else:
                max_cont = float(argv[i + 1])
            argv = argv[:i] + argv[i + 2:]
    args = [a for a in argv if not a.startswith("--")]
    if len(args) < 7:
        sys.exit(__doc__)
    hits_f, conj_f, assin_f, qual_f, meta_f, arv_f, prefixo = args[:7]

    conj = {chave(r["Assembly accession"]): r for r in le(conj_f)}
    cds, gc, mb = {}, {}, {}
    for r in le(assin_f):
        k = chave(r["Assembly accession"])
        try:
            cds[k] = int(float(r["CDS"])); gc[k] = float(r["GC (%)"])
            mb[k] = float(r["Genome size (Mb)"])
        except (KeyError, ValueError):
            pass
    qual = {}
    for ln in open(qual_f, encoding="utf-8", errors="replace"):
        p = ln.rstrip("\n\r").split("\t")
        if len(p) >= 3:
            try:
                qual[chave(p[0])] = (float(p[1]), float(p[2]))
            except ValueError:
                pass
    anot = defaultdict(int)
    with open(hits_f, encoding="utf-8", errors="replace") as fh:
        fh.readline()
        for ln in fh:
            m = re.search(r"GC[AF]_\d+\.\d+", ln)
            if m:
                anot[chave(m.group(0))] += 1
    print(f">> {len(conj)} genomas no conjunto, {len(anot)} com acertos, "
          f"{len(cds)} com CDS")

    tax, frag = {}, {}
    alvo = set(conj)
    with gzip.open(meta_f, "rt", encoding="utf-8", errors="replace") as fh:
        cab = fh.readline().rstrip("\n\r").split("\t")
        i_a = cab.index("accession"); i_t = cab.index("gtdb_taxonomy")
        i_c = cab.index("contig_count"); i_n = cab.index("n50_contigs")
        for ln in fh:
            p = ln.rstrip("\n\r").split("\t")
            if len(p) <= max(i_a, i_t, i_c, i_n):
                continue
            k = chave(p[i_a].replace("GB_", "").replace("RS_", ""))
            if k in alvo:
                t = dict(x.split("__", 1) for x in p[i_t].split(";") if "__" in x)
                tax[k] = t
                try:
                    frag[k] = (float(p[i_c]), float(p[i_n]))
                except ValueError:
                    pass
    print(f"   taxonomia e fragmentacao para {len(tax)} genomas")

    dados = []
    for k, r in conj.items():
        if k not in qual or k not in cds or k not in anot or k not in mb or cds[k] == 0:
            continue
        c, t = qual[k]
        if c < min_compl or t > max_cont:
            continue
        dados.append(dict(Accession=k, Set=r.get("Set", ""),
                          Genus=r.get("Genus", ""),
                          Class=tax.get(k, {}).get("c", "?"),
                          Order=tax.get(k, {}).get("o", "?"),
                          Species=(r.get("Species") or r.get("Genus") or k),
                          Mb=mb[k], GC=gc.get(k, 0), CDS=cds[k], Annotated=anot[k],
                          Fraction=anot[k] / cds[k],
                          Contigs=frag.get(k, (0, 0))[0], N50=frag.get(k, (0, 0))[1],
                          Completeness=c, Contamination=t))
    ordem = [d for d in dados if d["Set"].lower() not in ("contexto", "context")]
    ctx = [d for d in dados if d["Set"].lower() in ("contexto", "context")]
    print(f"\n>> {len(dados)} genomas no padrao: {len(ordem)} da ordem, "
          f"{len(ctx)} de contexto")
    print(f"   contexto: {len({d['Order'] for d in ctx})} ordens, "
          f"{len({d['Class'] for d in ctx})} classes, "
          f"tamanho {min(d['Mb'] for d in ctx):.2f}-{max(d['Mb'] for d in ctx):.2f} Mb")

    print("\n==== fracao anotavel contra tamanho ====")
    for nome, sub in (("conjunto todo ", dados), ("so a ordem    ", ordem),
                      ("so o contexto ", ctx)):
        if len(sub) < 5:
            continue
        b, r, n = reg([math.log10(d["Mb"]) for d in sub], [d["Fraction"] for d in sub])
        print(f"   {nome} inclinacao {b:+.3f}/decada   r = {r:+.3f}   n = {n}")

    print("\n==== com fragmentacao no modelo (conjunto todo) ====")
    sub = [d for d in dados if d["Contigs"] > 0]
    y = [d["Fraction"] for d in sub]
    x1 = [math.log10(d["Mb"]) for d in sub]
    x2 = [math.log10(max(d["Contigs"], 1)) for d in sub]
    x3 = [math.log10(max(d["Contigs"], 1) / d["Mb"]) for d in sub]
    for nome, cols in (("so tamanho              ", [x1]),
                       ("tamanho + n contigs     ", [x1, x2]),
                       ("tamanho + contigs por Mb", [x1, x3])):
        m = mlr(y, cols)
        if m:
            coef, r2 = m
            print(f"   {nome} b_tamanho {coef[1]:+.3f}"
                  + (f"   b_outro {coef[2]:+.3f}" if len(coef) > 2 else "              ")
                  + f"   R2 {r2:.3f}   n {len(sub)}")

    print("\n==== por classe do GTDB (contexto + ordem) ====")
    porc = defaultdict(list)
    for d in dados:
        porc[d["Class"]].append(d)
    print(f"{'classe':22s} {'n':>3} {'Mb med':>7} {'fracao med':>10} "
          f"{'inclinacao':>10} {'r':>6}")
    for c in sorted(porc, key=lambda c: -len(porc[c])):
        v = porc[c]
        if len(v) >= 5:
            b, r, n = reg([math.log10(d["Mb"]) for d in v], [d["Fraction"] for d in v])
            extra = f"{b:+10.3f} {r:+6.2f}"
        else:
            extra = f"{'-':>10} {'-':>6}"
        print(f"{c[:22]:22s} {len(v):3d} {median([d['Mb'] for d in v]):7.2f} "
              f"{median([d['Fraction'] for d in v]):10.3f} {extra}")

    print("\n==== contrastes independentes, um representante por especie ====")
    melhor = {}
    for d in dados:
        q = d["Completeness"] - 5 * d["Contamination"]
        if d["Species"] not in melhor or q > melhor[d["Species"]][0]:
            melhor[d["Species"]] = (q, d)
    reps = {d["Accession"]: d for _, d in melhor.values()}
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
    print(f"   {len(reps)} especies, {len(mapa)} casadas na arvore")

    def corre(rotulos, escala):
        if len(rotulos) < 8:
            return None
        pod = limpa(poda(raiz, set(rotulos)))
        if pod is None or not pod.get("f"):
            return None
        f = (lambda d: d["Fraction"]) if escala == "fracao" else (lambda d: logit(d["Fraction"]))
        cx = pic(pod, {r_: math.log10(reps[mapa[r_]]["Mb"]) for r_ in rotulos})
        cy = pic(pod, {r_: f(reps[mapa[r_]]) for r_ in rotulos})
        sxx = sum(x * x for x in cx)
        if sxx == 0:
            return None
        b = sum(x * y for x, y in zip(cx, cy)) / sxx
        sse = sum((y - b * x) ** 2 for x, y in zip(cx, cy))
        sst = sum(y * y for y in cy)
        n = len(cx)
        se = math.sqrt(sse / (n - 1) / sxx) if n > 1 and sse > 0 else 0.0
        return b, se, (1 - sse / sst if sst else 0.0), n

    da_ordem = {r_ for r_ in mapa
                if reps[mapa[r_]]["Set"].lower() not in ("contexto", "context")}
    do_ctx = set(mapa) - da_ordem
    pbar = median([reps[mapa[r_]]["Fraction"] for r_ in mapa])
    jac = pbar * (1 - pbar)
    print(f"   fracao mediana {pbar:.3f}; fator de conversao logit->fracao {jac:.3f}")
    print(f"\n   {'recorte':16s} {'escala':8s} {'n':>4} {'inclinacao':>11} "
          f"{'+-':>6} {'R2':>6} {'equiv. fracao':>14}")
    for nome, rot in (("filo inteiro", set(mapa)), ("so a ordem", da_ordem),
                      ("so o contexto", do_ctx)):
        for escala in ("fracao", "logit"):
            o = corre(rot, escala)
            if o is None:
                print(f"   {nome:16s} {escala:8s}    -   (poucas pontas)")
                continue
            b, se, r2, n = o
            eq = b if escala == "fracao" else b * jac
            print(f"   {nome:16s} {escala:8s} {n:4d} {b:+11.3f} {se:6.3f} "
                  f"{r2:6.3f} {eq:+14.3f}")

    print("\n   transversal em logit, para comparar:")
    for nome, sub in (("filo inteiro", dados), ("so a ordem", ordem),
                      ("so o contexto", ctx)):
        if len(sub) < 5:
            continue
        b, r, n = reg([math.log10(d["Mb"]) for d in sub],
                      [logit(d["Fraction"]) for d in sub])
        print(f"      {nome:16s} {b:+.3f}/decada em logit  "
              f"({b*jac:+.3f} em fracao)   r = {r:+.3f}   n = {n}")

    # ---------- o contraste profundo da ordem contra a reta do filo ----------
    print("\n==== o contraste profundo da ordem cai sobre a reta do filo? ====")
    GUT = {"Bruticola", "RGIG3641", "JAFSXO01"}

    # reta de referencia: so os contrastes de contexto, na subarvore do contexto
    pod_ctx = limpa(poda(raiz, set(do_ctx)))
    cxc = pic(pod_ctx, {r_: math.log10(reps[mapa[r_]]["Mb"]) for r_ in do_ctx})
    cyc = pic(pod_ctx, {r_: reps[mapa[r_]]["Fraction"] for r_ in do_ctx})
    sxx = sum(x * x for x in cxc)
    b_ctx = sum(x * y for x, y in zip(cxc, cyc)) / sxx if sxx else 0.0
    res = [y - b_ctx * x for x, y in zip(cxc, cyc)]
    sd = (sum(r_ * r_ for r_ in res) / max(len(res) - 1, 1)) ** 0.5
    print(f"   reta ajustada nos {len(cxc)} contrastes de contexto: "
          f"inclinacao {b_ctx:+.3f}, desvio dos residuos {sd:.3f}")

    # subarvore da ordem, enraizada na aresta do clado intestinal
    pod_ord = limpa(poda(raiz, set(da_ordem)))
    gut = {r_ for r_ in da_ordem if reps[mapa[r_]]["Genus"] in GUT}
    print(f"   ordem: {len(da_ordem)} representantes, {len(gut)} do clado intestinal")
    nova = reenraiza(pod_ord, frozenset(gut))
    if nova is None:
        print("   !! o clado intestinal nao forma clado entre os representantes; "
              "bloco abandonado")
    else:
        pod_ord = limpa(nova)
        px = pic2(pod_ord, {r_: math.log10(reps[mapa[r_]]["Mb"]) for r_ in da_ordem})
        py = pic2(pod_ord, {r_: reps[mapa[r_]]["Fraction"] for r_ in da_ordem})
        pares = [(x, y, sx) for (x, sx), (y, _s) in zip(px, py)]
        raizes = [t for t in pares if len(t[2]) == len(da_ordem)]
        if not raizes:
            print("   !! nao achei o contraste da raiz")
        else:
            x, y, sx = raizes[0]
            pred = b_ctx * x
            print(f"\n   contraste intestinal x resto ({len(sx)} pontas):")
            print(f"      contraste em log10(Mb)  = {x:+.4f}")
            print(f"      contraste em fracao     = {y:+.4f}")
            print(f"      inclinacao implicada    = {y/x if x else 0:+.3f}"
                  f"   (reta do filo: {b_ctx:+.3f})")
            print(f"      previsto pela reta      = {pred:+.4f}")
            print(f"      residuo                 = {y - pred:+.4f}  "
                  f"({(y - pred)/sd if sd else 0:+.2f} desvios)")
        internos = sorted([t for t in pares if len(t[2]) < len(da_ordem)],
                          key=lambda t: -len(t[2]))
        print(f"\n   contrastes internos da ordem, do mais profundo ao mais raso:")
        print(f"      {'pontas':>6} {'dlog10Mb':>9} {'dfracao':>8} {'previsto':>9} "
              f"{'residuo':>8} {'desvios':>8}")
        for x, y, sx in internos[:12]:
            pred = b_ctx * x
            print(f"      {len(sx):6d} {x:+9.4f} {y:+8.4f} {pred:+9.4f} "
                  f"{y-pred:+8.4f} {(y-pred)/sd if sd else 0:+8.2f}")
        fora = sum(1 for x, y, sx in internos if abs(y - b_ctx * x) > 2 * sd)
        print(f"      {len(internos)} contrastes internos, {fora} a mais de "
              f"2 desvios da reta do filo")

    # ---------- grava os contrastes para a figura ----------
    try:
        cont = []
        for x, y in zip(cxc, cyc):
            cont.append({"dx": round(x, 6), "dy": round(y, 6), "group": "context"})
        if nova is not None:
            for x, y, sx in pares:
                g = "deep" if len(sx) == len(da_ordem) else "order"
                cont.append({"dx": round(x, 6), "dy": round(y, 6), "group": g})
        with open(f"{prefixo}_contrasts.tsv", "w", newline="",
                  encoding="utf-8") as out:
            w = csv.DictWriter(out, fieldnames=["dx", "dy", "group"],
                               delimiter="\t", lineterminator="\n")
            w.writeheader(); w.writerows(cont)
        print(f">> escrito {prefixo}_contrasts.tsv ({len(cont)} contrastes: "
              + ", ".join(f"{g} {sum(1 for c in cont if c['group']==g)}"
                          for g in ("context", "order", "deep")) + ")")
    except NameError as e:
        print(f"   (contrastes nao gravados: {e})")

    with open(f"{prefixo}_phylum.tsv", "w", newline="", encoding="utf-8") as out:
        w = csv.DictWriter(out, fieldnames=list(dados[0]), delimiter="\t",
                           lineterminator="\n")
        w.writeheader(); w.writerows(sorted(dados, key=lambda d: -d["Mb"]))
    print(f"\n>> escrito {prefixo}_phylum.tsv")
    print("---- FIM ----")


if __name__ == "__main__":
    main()
