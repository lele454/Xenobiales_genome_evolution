#!/usr/bin/env python3
"""
01_category_scaling.py -- composicao funcional contra tamanho de genoma, ao
longo da ordem Xenobiales, separando o ramo que expande do que contrai.

A pergunta: os genes que a expansao ganha sao os mesmos que a reducao perde?
Se as categorias que escalam com o tamanho forem as mesmas nos dois ramos, o
tamanho do genoma neste grupo e reversivel e governado por poucas classes
funcionais; se forem diferentes, expansao e contracao sao processos distintos.

Uso:
    python3 01_category_scaling.py <kofam_hits_full.tsv> <ko00001.keg> \\
            <conjunto.tsv> <qualidade_gtdb.tsv> <tips.tsv> <prefixo_saida> \\
            [--min-compl 90] [--max-cont 5]

    <tips.tsv>    o *_tips.tsv do script 25, de onde vem o tamanho corrigido
                  por completude. Se nao existir, passe '-' e o script usa o
                  tamanho observado do conjunto.tsv.

FILTRO DE QUALIDADE, SEM O QUAL A CONTA NAO VALE: o numero de KOs de um genoma
cresce com a completude, entao um conjunto com completude heterogenea produz
correlacao entre "tamanho" e "numero de genes" que e artefato de montagem. O
padrao e completude >= 90% e contaminacao <= 5%. O script tambem reporta a
contagem corrigida por completude, como sensibilidade.

DUAS CAMADAS DO BRITE, com prioridade: cada KO entra na categoria de nivel 2 da
via a que pertence; se nao pertencer a nenhuma via, entra na sua categoria de
familia de proteina (A09180/A09190). As categorias humanas (A09150 Organismal
Systems, A09160 Human Diseases) sao excluidas: nao se aplicam a bacteria.
"""
import csv
import re
import sys
from collections import defaultdict
from statistics import median

VIA = {"09100", "09120", "09130", "09140"}        # metabolismo, informacao, ambiente, processos
FAMILIA = {"09180", "09190"}                       # hierarquias BRITE, fora de via
HUMANO = {"09150", "09160"}                        # organismal systems, human diseases

RAMO = {
    "CAYRFU01": "expanding", "JADMJV01": "expanding",
    "QWHO01": "expanding", "JAEXNA01": "expanding",
    "Xenobium": "sister", "CAZQPM01": "sister",
    "JAFSXO01": "gut", "RGIG3641": "gut", "Bruticola": "gut",
}

chave = lambda a: (a or "").strip().rstrip("\r").split("_", 1)[-1]


def le_tsv(caminho):
    with open(caminho, encoding="utf-8", errors="replace") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            yield {k: (v or "").strip().rstrip("\r") for k, v in r.items()}


def carrega_brite(caminho):
    """KO -> categoria de nivel 2, pela regra de prioridade."""
    via, fam = {}, {}
    a_atual = b_atual = None
    with open(caminho, encoding="utf-8", errors="replace") as fh:
        for ln in fh:
            if not ln or ln[0] not in "ABCD":
                continue
            corpo = ln[1:].strip().lstrip("<b>").rstrip("</b>").strip()
            if ln[0] == "A":
                m = re.match(r"(\d{5})\s+(.*)", corpo)
                a_atual = m.group(1) if m else None
                b_atual = None
            elif ln[0] == "B":
                m = re.match(r"(\d{5})\s+(.*)", corpo)
                b_atual = m.group(2).strip() if m else None
            elif ln[0] == "D" and b_atual and a_atual:
                m = re.match(r"(K\d{5})", corpo)
                if not m:
                    continue
                ko = m.group(1)
                if a_atual in VIA:
                    via.setdefault(ko, b_atual)
                elif a_atual in FAMILIA:
                    fam.setdefault(ko, b_atual)
    cat = dict(fam)
    cat.update(via)                                 # via tem prioridade
    print(f"   BRITE: {len(via)} KOs em via, {len(fam)} so em familia, "
          f"{len(cat)} no total")
    return cat


def carrega_hits(caminho):
    """Acesso -> conjunto de KOs. Detecta as colunas pelo conteudo."""
    with open(caminho, encoding="utf-8", errors="replace") as fh:
        cab = fh.readline().rstrip("\n").rstrip("\r").split("\t")
        prim = fh.readline().rstrip("\n").rstrip("\r").split("\t")
    i_ko = next((i for i, v in enumerate(prim) if re.fullmatch(r"K\d{5}", v.strip())), None)
    i_ac = next((i for i, v in enumerate(prim)
                 if re.search(r"GC[AF]_\d+\.\d+", v)), None)
    if i_ko is None or i_ac is None:
        sys.exit(f"!! nao achei coluna de KO ou de acesso em {caminho}\n"
                 f"   cabecalho: {cab}\n   primeira linha: {prim}")
    print(f"   colunas detectadas: acesso={cab[i_ac]!r} (col {i_ac+1}), "
          f"KO={cab[i_ko]!r} (col {i_ko+1})")
    kos = defaultdict(set)
    n = 0
    with open(caminho, encoding="utf-8", errors="replace") as fh:
        fh.readline()
        for ln in fh:
            p = ln.rstrip("\n").rstrip("\r").split("\t")
            if len(p) <= max(i_ko, i_ac):
                continue
            m = re.search(r"GC[AF]_\d+\.\d+", p[i_ac])
            k = p[i_ko].strip()
            if m and re.fullmatch(r"K\d{5}", k):
                kos[chave(m.group(0))].add(k)
                n += 1
    print(f"   {n} acertos em {len(kos)} genomas")
    return kos


def ols(xs, ys):
    n = len(xs)
    if n < 4:
        return None
    mx, my = sum(xs) / n, sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    if sxx == 0:
        return None
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    syy = sum((y - my) ** 2 for y in ys)
    b = sxy / sxx
    r = sxy / (sxx * syy) ** 0.5 if syy > 0 else 0.0
    return b, r, n


def main():
    argv = sys.argv[1:]
    min_compl, max_cont = 90.0, 5.0
    for flag, nome in (("--min-compl", "min_compl"), ("--max-cont", "max_cont")):
        if flag in argv:
            i = argv.index(flag)
            val = float(argv[i + 1])
            if nome == "min_compl":
                min_compl = val
            else:
                max_cont = val
            argv = argv[:i] + argv[i + 2:]
    args = [a for a in argv if not a.startswith("--")]
    if len(args) < 6:
        sys.exit(__doc__)
    hits_tsv, keg, conj_tsv, qual_tsv, tips_tsv, prefixo = args[:6]

    print(">> BRITE")
    cat_de = carrega_brite(keg)
    print(">> anotacao")
    kos_de = carrega_hits(hits_tsv)

    print(">> conjunto e qualidade")
    conj = {chave(r["Assembly accession"]): r for r in le_tsv(conj_tsv)}
    qual = {}
    for ln in open(qual_tsv, encoding="utf-8", errors="replace"):
        p = ln.rstrip("\n").rstrip("\r").split("\t")
        if len(p) >= 3:
            try:
                qual[chave(p[0])] = (float(p[1]), float(p[2]))
            except ValueError:
                pass
    tam_corr = {}
    if tips_tsv != "-":
        for r in le_tsv(tips_tsv):
            col = next((c for c in r if "corrected size" in c.lower()), None)
            if col and r.get("Assembly accession"):
                try:
                    tam_corr[chave(r["Assembly accession"])] = float(r[col])
                except ValueError:
                    pass
    print(f"   {len(conj)} genomas no conjunto, {len(qual)} com qualidade, "
          f"{len(tam_corr)} com tamanho corrigido")

    # ---- selecao ----
    sel = []
    descarte = defaultdict(int)
    for k, r in conj.items():
        g = r.get("Genus", "").strip()
        if g not in RAMO:
            descarte["fora da ordem"] += 1
            continue
        if k not in qual:
            descarte["sem qualidade"] += 1
            continue
        c, t = qual[k]
        if c < min_compl or t > max_cont:
            descarte[f"abaixo do padrao (<{min_compl:g}% ou >{max_cont:g}%)"] += 1
            continue
        if k not in kos_de:
            descarte["sem anotacao"] += 1
            continue
        tam = tam_corr.get(k)
        if tam is None:
            try:
                tam = float(r["Genome size (Mb)"])
            except (KeyError, ValueError):
                descarte["sem tamanho"] += 1
                continue
        sel.append((k, g, RAMO[g], tam, c, kos_de[k]))
    print(f"\n>> selecionados {len(sel)} genomas")
    for m, n in sorted(descarte.items()):
        print(f"   descartados, {m}: {n}")
    por_ramo = defaultdict(list)
    for s in sel:
        por_ramo[s[2]].append(s)
    for ramo in ("expanding", "sister", "gut"):
        sub = por_ramo[ramo]
        if not sub:
            print(f"   {ramo:10s} n=0")
            continue
        gs = sorted({x[1] for x in sub})
        print(f"   {ramo:10s} n={len(sub):3d}  {median([x[3] for x in sub]):5.2f} Mb "
              f"mediana  {gs}")

    # ---- contagem por categoria ----
    cats = sorted({c for c in cat_de.values()})
    linhas = []
    for k, g, ramo, tam, compl, kos in sel:
        cont = defaultdict(int)
        semcat = 0
        for ko in kos:
            c = cat_de.get(ko)
            if c:
                cont[c] += 1
            else:
                semcat += 1
        linhas.append(dict(acc=k, genus=g, branch=ramo, size=tam, compl=compl,
                           total=len(kos), unclassified=semcat, cont=cont))

    with open(f"{prefixo}_by_genome.tsv", "w", newline="", encoding="utf-8") as out:
        w = csv.writer(out, delimiter="\t", lineterminator="\n")
        w.writerow(["Assembly accession", "Genus", "Branch", "Genome size (Mb)",
                    "Completeness (%)", "KOs total", "Unclassified", *cats])
        for L in linhas:
            w.writerow([L["acc"], L["genus"], L["branch"], f"{L['size']:.3f}",
                        f"{L['compl']:.1f}", L["total"], L["unclassified"],
                        *[L["cont"].get(c, 0) for c in cats]])
    print(f"\n>> escrito {prefixo}_by_genome.tsv  ({len(linhas)} genomas, {len(cats)} categorias)")

    # ---- regressao por categoria, em cada ramo ----
    def subset(nomes):
        return [L for L in linhas if L["branch"] in nomes]

    grupos = {"expanding": subset({"expanding"}),
              "contracting": subset({"sister", "gut"}),
              "whole order": linhas}
    res = []
    for c in cats:
        linha = {"Category": c}
        for nome, sub in grupos.items():
            xs = [L["size"] for L in sub]
            ys = [L["cont"].get(c, 0) for L in sub]
            o = ols(xs, ys)
            linha[f"{nome} slope"] = f"{o[0]:.1f}" if o else ""
            linha[f"{nome} r"] = f"{o[1]:+.2f}" if o else ""
            linha[f"{nome} n"] = o[2] if o else 0
        linha["Median, expanding"] = median([L["cont"].get(c, 0) for L in grupos["expanding"]]) \
            if grupos["expanding"] else ""
        linha["Median, contracting"] = median([L["cont"].get(c, 0) for L in grupos["contracting"]]) \
            if grupos["contracting"] else ""
        res.append(linha)

    campos = list(res[0]) if res else []
    with open(f"{prefixo}_scaling.tsv", "w", newline="", encoding="utf-8") as out:
        w = csv.DictWriter(out, fieldnames=campos, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(res)
    print(f">> escrito {prefixo}_scaling.tsv")

    # ---- resumo na tela ----
    def key(L):
        try:
            return -abs(float(L["whole order slope"]))
        except ValueError:
            return 0.0
    print("\n==== categorias que mais escalam com o tamanho (ordem inteira) ====")
    print(f"{'categoria':44s} {'exp.':>7} {'contr.':>7} {'ordem':>7}   "
          f"{'med.exp':>7} {'med.contr':>9}")
    for L in sorted(res, key=key)[:22]:
        print(f"{L['Category'][:44]:44s} {L['expanding slope']:>7} "
              f"{L['contracting slope']:>7} {L['whole order slope']:>7}   "
              f"{str(L['Median, expanding']):>7} {str(L['Median, contracting']):>9}")

    print("\n==== leitura ====")
    print("   Coeficiente = KOs ganhos por Mb. Se a coluna 'exp.' e a 'contr.'")
    print("   forem parecidas, as mesmas classes funcionais governam a expansao")
    print("   e a contracao; se divergirem, sao processos distintos.")
    print("---- FIM ----")


if __name__ == "__main__":
    main()
