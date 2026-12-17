#!/usr/bin/env python3
"""
02_scaling_exponents.py -- expoentes de escala por categoria funcional, em
log-log, no ramo que expande e no que contrai.

POR QUE ESTE SCRIPT EXISTE. O 01 comparou inclinacoes lineares (KOs por Mb)
entre dois ramos cujas faixas de tamanho nao se sobrepoem -- 2,6 a 4,9 Mb de um
lado, 6,8 a 9,5 do outro. Inclinacao e local, entao uma relacao monotona que
satura produz inclinacao pequena na faixa alta e grande na baixa SEM que haja
dois processos. Em log-log isso se resolve: sob uma unica lei de escala
(contagem ~ tamanho^a) o expoente a e o mesmo nas duas faixas, mesmo disjuntas.
Expoentes que diferem sao evidencia de processos distintos; inclinacoes que
diferem, nao.

LEITURA DO EXPOENTE, relativa e nao absoluta: compare cada categoria com o
expoente do total. Acima dele, a categoria cresce mais rapido que o genoma
(escala superlinear, tipica de regulacao); perto de 1, acompanha; perto de 0, e
mantida em numero constante qualquer que seja o tamanho.

DUAS CONTAGENS. KOs distintos ignora paralogos e subestima a expansao; copias
(um acerto por proteina) os conta. As duas sao reportadas lado a lado, porque
divergencia entre elas e ela propria um resultado: significa que a diferenca
entre genomas grandes e pequenos esta em duplicacao, nao em repertorio.

Uso:
    python3 02_scaling_exponents.py <kofam_hits_full.tsv> <ko00001.keg> \\
            <conjunto.tsv> <qualidade_gtdb.tsv> <tips.tsv> <prefixo_saida> \\
            [--min-compl 90] [--max-cont 5] [--min-n 6]
"""
import csv
import math
import re
import sys
from collections import defaultdict
from statistics import median

VIA = {"09100", "09120", "09130", "09140"}
FAMILIA = {"09180", "09190"}

RAMO = {"CAYRFU01": "expanding", "JADMJV01": "expanding",
        "QWHO01": "expanding", "JAEXNA01": "expanding",
        "Xenobium": "contracting", "CAZQPM01": "contracting",
        "JAFSXO01": "contracting", "RGIG3641": "contracting",
        "Bruticola": "contracting"}

chave = lambda a: (a or "").strip().rstrip("\r").split("_", 1)[-1]


def le_tsv(c):
    with open(c, encoding="utf-8", errors="replace") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            yield {k: (v or "").strip().rstrip("\r") for k, v in r.items()}


def carrega_brite(caminho):
    via, fam = {}, {}
    a = b = None
    for ln in open(caminho, encoding="utf-8", errors="replace"):
        if not ln or ln[0] not in "ABCD":
            continue
        corpo = ln[1:].strip().lstrip("<b>").rstrip("</b>").strip()
        if ln[0] == "A":
            m = re.match(r"(\d{5})\s+(.*)", corpo)
            a, b = (m.group(1) if m else None), None
        elif ln[0] == "B":
            m = re.match(r"(\d{5})\s+(.*)", corpo)
            b = m.group(2).strip() if m else None
        elif ln[0] == "D" and a and b:
            m = re.match(r"(K\d{5})", corpo)
            if not m:
                continue
            (via if a in VIA else fam if a in FAMILIA else {}).setdefault(m.group(1), b)
    cat = dict(fam)
    cat.update(via)
    print(f"   BRITE: {len(cat)} KOs classificados")
    return cat


def carrega_hits(caminho):
    """Devolve acesso -> {categoria: [n_kos_distintos, n_copias]} cru em KOs."""
    with open(caminho, encoding="utf-8", errors="replace") as fh:
        cab = fh.readline().rstrip("\n\r").split("\t")
        prim = fh.readline().rstrip("\n\r").split("\t")
    i_ko = next((i for i, v in enumerate(prim) if re.fullmatch(r"K\d{5}", v.strip())), None)
    i_ac = next((i for i, v in enumerate(prim) if re.search(r"GC[AF]_\d+\.\d+", v)), None)
    if i_ko is None or i_ac is None:
        sys.exit(f"!! colunas nao detectadas\n   cabecalho: {cab}\n   linha: {prim}")
    print(f"   acesso={cab[i_ac]!r}, KO={cab[i_ko]!r}")
    dist = defaultdict(set)
    cop = defaultdict(lambda: defaultdict(int))
    n = 0
    with open(caminho, encoding="utf-8", errors="replace") as fh:
        fh.readline()
        for ln in fh:
            p = ln.rstrip("\n\r").split("\t")
            if len(p) <= max(i_ko, i_ac):
                continue
            m = re.search(r"GC[AF]_\d+\.\d+", p[i_ac])
            k = p[i_ko].strip()
            if m and re.fullmatch(r"K\d{5}", k):
                a = chave(m.group(0))
                dist[a].add(k)
                cop[a][k] += 1
                n += 1
    print(f"   {n} acertos, {len(dist)} genomas")
    return dist, cop


def reg(xs, ys):
    """OLS; devolve (b, se_b, r, n)."""
    n = len(xs)
    if n < 4:
        return None
    mx, my = sum(xs) / n, sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    syy = sum((y - my) ** 2 for y in ys)
    if sxx == 0:
        return None
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    b = sxy / sxx
    a = my - b * mx
    sse = sum((y - (a + b * x)) ** 2 for x, y in zip(xs, ys))
    se = math.sqrt(sse / (n - 2) / sxx) if n > 2 and sse > 0 else 0.0
    r = sxy / math.sqrt(sxx * syy) if syy > 0 else 0.0
    return b, se, r, n


def main():
    argv = sys.argv[1:]
    min_compl, max_cont, min_n = 90.0, 5.0, 6
    for flag in ("--min-compl", "--max-cont", "--min-n"):
        if flag in argv:
            i = argv.index(flag)
            v = float(argv[i + 1])
            if flag == "--min-compl":
                min_compl = v
            elif flag == "--max-cont":
                max_cont = v
            else:
                min_n = int(v)
            argv = argv[:i] + argv[i + 2:]
    args = [a for a in argv if not a.startswith("--")]
    if len(args) < 6:
        sys.exit(__doc__)
    hits_tsv, keg, conj_tsv, qual_tsv, tips_tsv, prefixo = args[:6]

    print(">> BRITE");      cat_de = carrega_brite(keg)
    print(">> anotacao");   dist, cop = carrega_hits(hits_tsv)
    conj = {chave(r["Assembly accession"]): r for r in le_tsv(conj_tsv)}
    qual = {}
    for ln in open(qual_tsv, encoding="utf-8", errors="replace"):
        p = ln.rstrip("\n\r").split("\t")
        if len(p) >= 3:
            try:
                qual[chave(p[0])] = (float(p[1]), float(p[2]))
            except ValueError:
                pass
    tam = {}
    if tips_tsv != "-":
        for r in le_tsv(tips_tsv):
            c = next((c for c in r if "corrected size" in c.lower()), None)
            if c and r.get("Assembly accession"):
                try:
                    tam[chave(r["Assembly accession"])] = float(r[c])
                except ValueError:
                    pass

    sel = []
    for k, r in conj.items():
        g = r.get("Genus", "").strip()
        if g not in RAMO or k not in qual or k not in dist:
            continue
        c, t = qual[k]
        if c < min_compl or t > max_cont:
            continue
        mb = tam.get(k)
        if mb is None:
            try:
                mb = float(r["Genome size (Mb)"])
            except (KeyError, ValueError):
                continue
        sel.append((k, g, RAMO[g], mb))
    print(f"\n>> {len(sel)} genomas")
    for ramo in ("expanding", "contracting"):
        s = [x for x in sel if x[2] == ramo]
        print(f"   {ramo:12s} n={len(s):3d}  {min(x[3] for x in s):.2f}-"
              f"{max(x[3] for x in s):.2f} Mb  {sorted({x[1] for x in s})}")

    cats = sorted({c for c in cat_de.values()})
    cont = {}
    for k, g, ramo, mb in sel:
        d = defaultdict(int); p = defaultdict(int)
        for ko in dist[k]:
            c = cat_de.get(ko)
            if c:
                d[c] += 1
                p[c] += cop[k][ko]
        cont[k] = (d, p)

    # total anotado por genoma, por contagem: denominador alternativo
    anot = {k: {0: sum(cont[k][0].values()), 1: sum(cont[k][1].values())}
            for k, g, r_, mb in sel}

    def eixo_x(k, mb, idx, den):
        """den "mb" = log10(Mb); den "ann" = log10(KOs anotados do genoma)."""
        if den == "mb":
            return math.log10(mb) if mb > 0 else None
        v = anot[k][idx]
        return math.log10(v) if v > 0 else None

    def expoentes(idx, cat, den="mb"):
        """idx 0 = KOs distintos, 1 = copias."""
        saida = {}
        for ramo in ("expanding", "contracting", "whole order"):
            pts = []
            for k, g, r_, mb in sel:
                if ramo != "whole order" and r_ != ramo:
                    continue
                y = cont[k][idx].get(cat, 0)
                x = eixo_x(k, mb, idx, den)
                if y > 0 and x is not None:
                    pts.append((x, math.log10(y)))
            saida[ramo] = reg([x for x, _ in pts], [y for _, y in pts]) if len(pts) >= min_n else None
        return saida

    tot = {}
    for idx, nome in ((0, "distinct KOs"), (1, "gene copies")):
        pts = [(math.log10(mb), math.log10(sum(cont[k][idx].values())))
               for k, g, r_, mb in sel if sum(cont[k][idx].values()) > 0]
        o = reg([x for x, _ in pts], [y for _, y in pts])
        tot[idx] = o
        print(f"\n   expoente do TOTAL, {nome}: {o[0]:+.2f} +/- {o[1]:.2f} "
              f"(r={o[2]:+.2f}, n={o[3]})")

    linhas = []
    for cat in cats:
        L = {"Category": cat}
        for idx, tag, den in ((0, "KO", "mb"), (1, "copies", "mb"),
                              (0, "KO-ann", "ann"), (1, "copies-ann", "ann")):
            e = expoentes(idx, cat, den)
            for ramo, chv in (("expanding", "exp"), ("contracting", "con"),
                              ("whole order", "all")):
                o = e[ramo]
                L[f"{tag} {chv} exponent"] = f"{o[0]:.2f}" if o else ""
                L[f"{tag} {chv} se"] = f"{o[1]:.2f}" if o else ""
                L[f"{tag} {chv} n"] = o[3] if o else 0
            a, b = e["expanding"], e["contracting"]
            if a and b:
                sed = math.sqrt(a[1] ** 2 + b[1] ** 2)
                L[f"{tag} difference"] = f"{a[0]-b[0]:+.2f}"
                L[f"{tag} z"] = f"{(a[0]-b[0])/sed:+.2f}" if sed > 0 else ""
            else:
                L[f"{tag} difference"] = L[f"{tag} z"] = ""
        L["Median, expanding"] = median([cont[k][0].get(cat, 0)
                                         for k, g, r_, mb in sel if r_ == "expanding"])
        L["Median, contracting"] = median([cont[k][0].get(cat, 0)
                                           for k, g, r_, mb in sel if r_ == "contracting"])
        linhas.append(L)

    campos = list(linhas[0])
    with open(f"{prefixo}_exponents.tsv", "w", newline="", encoding="utf-8") as out:
        w = csv.DictWriter(out, fieldnames=campos, delimiter="\t", lineterminator="\n")
        w.writeheader(); w.writerows(linhas)
    print(f"\n>> escrito {prefixo}_exponents.tsv")

    ref = tot[0][0]
    print(f"\n==== expoentes em KOs distintos (referencia: total = {ref:+.2f}) ====")
    print(f"{'categoria':42s} {'todos':>7} {'exp':>7} {'contr':>7} {'dif':>7} {'z':>6} "
          f"{'n_e':>4}{'n_c':>4}")
    def ordena(L):
        try:
            return -abs(float(L["KO z"]))
        except ValueError:
            return 0.0
    for L in sorted(linhas, key=ordena):
        if not L["KO all exponent"]:
            continue
        print(f"{L['Category'][:42]:42s} {L['KO all exponent']:>7} "
              f"{L['KO exp exponent']:>7} {L['KO con exponent']:>7} "
              f"{L['KO difference']:>7} {L['KO z']:>6} "
              f"{L['KO exp n']:>4}{L['KO con n']:>4}")

    print(f"\n==== o mesmo em copias (referencia: total = {tot[1][0]:+.2f}) ====")
    print(f"{'categoria':42s} {'todos':>7} {'exp':>7} {'contr':>7} {'dif':>7} {'z':>6}")
    for L in sorted(linhas, key=lambda L: -abs(float(L["copies z"]) if L["copies z"] else 0))[:14]:
        if not L["copies all exponent"]:
            continue
        print(f"{L['Category'][:42]:42s} {L['copies all exponent']:>7} "
              f"{L['copies exp exponent']:>7} {L['copies con exponent']:>7} "
              f"{L['copies difference']:>7} {L['copies z']:>6}")

    print("\n==== denominador: Mb contra KOs anotados ====")
    print("   com denominador anotado a media das categorias fica presa perto")
    print("   de 1 por construcao; e essa coluna que compara com a literatura.")
    print(f"{'categoria':38s} {'exp/Mb':>8}{'exp/ann':>8}{'dif':>7}   "
          f"{'con/Mb':>8}{'con/ann':>8}{'dif':>7}")
    def val(L, c):
        try:
            return float(L[c])
        except (KeyError, ValueError, TypeError):
            return None
    discord = 0
    for L in linhas:
        a1, a2 = val(L, "KO exp exponent"), val(L, "KO-ann exp exponent")
        b1, b2 = val(L, "KO con exponent"), val(L, "KO-ann con exponent")
        if a1 is None or a2 is None:
            continue
        d1 = a2 - a1
        d2 = (b2 - b1) if (b1 is not None and b2 is not None) else None
        if abs(d1) > 0.3 or (d2 is not None and abs(d2) > 0.3):
            discord += 1
        print(f"{L['Category'][:38]:38s} {a1:>+8.2f}{a2:>+8.2f}{d1:>+7.2f}   "
              + (f"{b1:>+8.2f}{b2:>+8.2f}{d2:>+7.2f}" if d2 is not None else " " * 23))
    print(f"\n   categorias com diferenca acima de 0,30 em algum ramo: {discord}")
    print("   poucas: o gradiente de anotabilidade nao dirige o resultado.")
    print("   muitas: a diferenca e um resultado, e precisa de paragrafo proprio.")

    print("\n==== leitura ====")
    print("   z e a diferenca entre os dois expoentes em erros-padrao somados.")
    print("   |z| abaixo de 2 nao distingue os ramos: com n de 14 e 33 o teste")
    print("   tem pouca potencia, entao ausencia de diferenca aqui NAO e prova")
    print("   de lei unica. |z| acima de 2 e evidencia de processos distintos.")
    print("---- FIM ----")


if __name__ == "__main__":
    main()
