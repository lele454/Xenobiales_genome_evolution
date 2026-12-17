#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""13_module_completeness.py -- modulos KEGG por genero, normalizados.

POR QUE MODULO E NAO MAPA. O mapa do KEGG mistura biossintese e degradacao no
mesmo numero: "Tryptophan metabolism" cobre as duas, e as duas tem significado
ecologico oposto. Modulo e um bloco de passos com um sentido so, entao
"M00023 tryptophan biosynthesis" e uma afirmacao sobre auxotrofia e
"M00038 tryptophan degradation" e uma sobre catabolismo.

NORMALIZACAO. O clado intestinal tem um terco do genoma do ramo que expande,
entao perde KO em tudo por tamanho. A linha de base e medida nos proprios
dados: a razao entre o total de KOs dos dois grupos. Um modulo com retencao
relativa de 1,0 encolheu como o genoma; abaixo de 1,0 foi perdido alem do
esperado; acima, foi retido preferencialmente.

LIMITE. A completude aqui e a fracao de KOs do modulo presentes, nao a
completude por passo: modulos com rota alternativa aparecem mais baixos do que
sao. Para as candidatas que importarem, confira a estrutura de passos na
pagina do modulo antes de afirmar.

Uso:
    python3 13_module_completeness.py <kofam_hits_full.tsv> <conjunto.tsv> \\
            <qualidade_gtdb.tsv> <prefixo_saida> [--db ~/db/kegg]
"""

import csv
import os
import re
import sys
import urllib.request
from collections import defaultdict
from statistics import median

RAMO = {"CAYRFU01": "expanding", "JADMJV01": "expanding",
        "QWHO01": "expanding", "JAEXNA01": "expanding",
        "Xenobium": "contracting", "CAZQPM01": "contracting",
        "JAFSXO01": "contracting", "RGIG3641": "contracting",
        "Bruticola": "contracting"}
INTESTINAL = {"JAFSXO01", "Bruticola", "RGIG3641"}

RESP = ("atp synthase", "nadh", "cytochrome", "ubiquinone", "menaquinone",
        "succinate dehydrogenase", "f-type", "v-type", "quinol")

chave = lambda a: (a or "").strip().rstrip("\r").split("_", 1)[-1]


def baixa(url, destino):
    if os.path.exists(destino) and os.path.getsize(destino) > 0:
        return True
    print("   baixando %s" % os.path.basename(destino))
    try:
        with urllib.request.urlopen(url, timeout=60) as r, open(destino, "wb") as f:
            f.write(r.read())
        return os.path.getsize(destino) > 0
    except Exception as e:
        print("   !! falhou: %s" % e)
        return False


def main():
    argv = sys.argv[1:]
    db = os.path.expanduser("~/db/kegg")
    if "--db" in argv:
        i = argv.index("--db")
        db = os.path.expanduser(argv[i + 1])
        argv = argv[:i] + argv[i + 2:]
    args = [a for a in argv if not a.startswith("--")]
    if len(args) < 4:
        sys.exit(__doc__)
    hits_tsv, conj_tsv, qual_tsv, prefixo = args[:4]

    os.makedirs(db, exist_ok=True)
    f_lista = os.path.join(db, "module_list.tsv")
    f_link = os.path.join(db, "module_ko.tsv")
    print(">> modulos KEGG")
    ok = baixa("https://rest.kegg.jp/list/module", f_lista)
    ok = baixa("https://rest.kegg.jp/link/ko/module", f_link) and ok
    if not ok:
        sys.exit("!! nao consegui obter os modulos. Baixe a mao:\n"
                 "   curl -o %s https://rest.kegg.jp/list/module\n"
                 "   curl -o %s https://rest.kegg.jp/link/ko/module" % (f_lista, f_link))

    nome_mod = {}
    for ln in open(f_lista, encoding="utf-8", errors="replace"):
        p = ln.rstrip("\n").split("\t")
        if len(p) >= 2:
            nome_mod[p[0].replace("md:", "").strip()] = p[1].strip()
    mod_ko = defaultdict(set)
    for ln in open(f_link, encoding="utf-8", errors="replace"):
        p = ln.rstrip("\n").split("\t")
        if len(p) >= 2:
            mod_ko[p[0].replace("md:", "").strip()].add(p[1].replace("ko:", "").strip())
    print("   %d modulos, %d com KOs" % (len(nome_mod), len(mod_ko)))
    if len(nome_mod) < 100 or len(mod_ko) < 100:
        print("   !! o KEGG tem cerca de 500 modulos; isto parece truncado.")
        print("      Apague %s e %s e rode de novo." % (f_lista, f_link))

    print(">> anotacao")
    with open(hits_tsv, encoding="utf-8", errors="replace") as fh:
        cab = fh.readline().rstrip("\n\r").split("\t")
        prim = fh.readline().rstrip("\n\r").split("\t")
    i_ko = next((i for i, v in enumerate(prim) if re.fullmatch(r"K\d{5}", v.strip())), None)
    i_ac = next((i for i, v in enumerate(prim) if re.search(r"GC[AF]_\d+\.\d+", v)), None)
    if i_ko is None or i_ac is None:
        sys.exit("!! colunas nao detectadas\n   %s\n   %s" % (cab, prim))
    dist = defaultdict(set)
    with open(hits_tsv, encoding="utf-8", errors="replace") as fh:
        fh.readline()
        for ln in fh:
            p = ln.rstrip("\n\r").split("\t")
            if len(p) <= max(i_ko, i_ac):
                continue
            m = re.search(r"GC[AF]_\d+\.\d+", p[i_ac])
            k = p[i_ko].strip()
            if m and re.fullmatch(r"K\d{5}", k):
                dist[chave(m.group(0))].add(k)
    print("   %d genomas" % len(dist))

    conj = {}
    with open(conj_tsv, encoding="utf-8", errors="replace") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            conj[chave(r.get("Assembly accession"))] = r
    qual = {}
    for ln in open(qual_tsv, encoding="utf-8", errors="replace"):
        p = ln.rstrip("\n\r").split("\t")
        if len(p) >= 3:
            try:
                qual[chave(p[0])] = (float(p[1]), float(p[2]))
            except ValueError:
                pass

    por_genero = defaultdict(list)
    for k, r in conj.items():
        g = (r.get("Genus") or "").strip()
        if g in RAMO and k in qual and k in dist:
            c, t = qual[k]
            if c >= 90.0 and t <= 5.0:
                por_genero[g].append(k)
    print("\n>> %d genomas" % sum(len(v) for v in por_genero.values()))
    for ramo in ("expanding", "contracting"):
        gg = sorted(g for g in por_genero if RAMO[g] == ramo)
        print("   %-12s %s" % (ramo, ", ".join("%s(%d)" % (g, len(por_genero[g]))
                                               for g in gg)))

    # Genomas agrupados, nao mediana de medianas de genero: JAFSXO01 e
    # RGIG3641 tem um genoma cada, e a mediana de tres medianas deixava esses
    # dois decidirem o clado inteiro, anulando os 28 de Bruticola.
    exp_gen = [k for g in por_genero if RAMO[g] == "expanding"
               for k in por_genero[g]]
    gut_gen = [k for g in por_genero if g in INTESTINAL for k in por_genero[g]]
    if not exp_gen or not gut_gen:
        sys.exit("!! um dos grupos ficou vazio")
    exp_tot = median([len(dist[k]) for k in exp_gen])
    gut_tot = median([len(dist[k]) for k in gut_gen])
    base = gut_tot / exp_tot if exp_tot else 1.0
    print("\n>> linha de base sobre genomas, nao sobre generos")
    print("   expande: %d genomas, mediana %.0f KOs" % (len(exp_gen), exp_tot))
    print("   intestinal: %d genomas, mediana %.0f KOs" % (len(gut_gen), gut_tot))
    print("   razao %.3f -- a queda esperada so por tamanho" % base)

    linhas = []
    for mod, kos in mod_ko.items():
        if len(kos) < 3:
            continue
        v_exp = [len(dist[k] & kos) for k in exp_gen]
        v_gut = [len(dist[k] & kos) for k in gut_gen]
        exp, gut = median(v_exp), median(v_gut)
        if exp < 2:
            continue
        rel = (gut / exp) / base if exp and base else None
        # prevalencia: e isso, e nao a mediana, que sustenta uma afirmacao de
        # ausencia. "zero de 30 genomas" e um fato; "mediana zero" pode ser
        # um gradiente com metade dos genomas positivos.
        tem_exp = sum(1 for v in v_exp if v > 0)
        tem_gut = sum(1 for v in v_gut if v > 0)
        meio_exp = sum(1 for v in v_exp if v >= 0.5 * len(kos))
        meio_gut = sum(1 for v in v_gut if v >= 0.5 * len(kos))
        med_g = {g: median([len(dist[k] & kos) for k in v])
                 for g, v in por_genero.items()}
        linhas.append({
            "Module": mod, "Name": nome_mod.get(mod, "?"),
            "KOs in module": len(kos),
            "Median expanding": exp, "Median gut clade": gut,
            "Fraction expanding": "%.2f" % (exp / len(kos)),
            "Fraction gut clade": "%.2f" % (gut / len(kos)),
            "Relative retention": "%.3f" % rel if rel is not None else "",
            "Genomes with any KO, expanding": "%d/%d" % (tem_exp, len(v_exp)),
            "Genomes with any KO, gut": "%d/%d" % (tem_gut, len(v_gut)),
            "Genomes with half, expanding": "%d/%d" % (meio_exp, len(v_exp)),
            "Genomes with half, gut": "%d/%d" % (meio_gut, len(v_gut)),
            **{"Median %s" % g: med_g[g] for g in sorted(med_g)},
        })
    if not linhas:
        sys.exit("!! nenhum modulo utilizavel")

    saida = "%s_modules.tsv" % prefixo
    with open(saida, "w", newline="", encoding="utf-8") as out:
        w = csv.DictWriter(out, fieldnames=list(linhas[0]), delimiter="\t",
                           lineterminator="\n")
        w.writeheader(); w.writerows(linhas)
    print(">> escrito %s (%d modulos)" % (saida, len(linhas)))

    def ret(L):
        try:
            return float(L["Relative retention"])
        except (ValueError, TypeError):
            return 9.9

    def mostra(titulo, sel, n=16):
        print("\n==== %s ====" % titulo)
        if not sel:
            print("   (nenhum)")
            return
        print("%-9s %-40s %5s %5s %7s %9s %9s" % (
            "modulo", "nome", "exp", "gut", "retencao", "tem|exp", "tem|gut"))
        for L in sel[:n]:
            print("%-9s %-40s %5.1f %5.1f %7s %9s %9s" % (
                L["Module"], L["Name"][:40], L["Median expanding"],
                L["Median gut clade"], L["Relative retention"],
                L["Genomes with any KO, expanding"],
                L["Genomes with any KO, gut"]))

    ordenado = sorted(linhas, key=ret)
    mostra("perdidos alem do esperado (retencao abaixo de 1)",
           [L for L in ordenado if ret(L) < 0.6])
    mostra("retidos preferencialmente (retencao acima de 1,3)",
           [L for L in sorted(linhas, key=ret, reverse=True) if 9 > ret(L) > 1.3])

    bios = [L for L in ordenado if "biosynthesis" in L["Name"].lower() and ret(L) < 0.6]
    mostra("biossintese perdida -- candidatas a auxotrofia", bios)
    degr = [L for L in ordenado
            if "degradation" in L["Name"].lower() and ret(L) < 0.6]
    mostra("degradacao perdida -- perda de amplitude catabolica", degr)
    resp = [L for L in ordenado if any(t in L["Name"].lower() for t in RESP)]
    mostra("cadeia respiratoria e sintese de ATP", resp, n=20)

    print("\n==== leitura ====")
    print("   Retencao relativa ja desconta o tamanho do genoma: 1,0 significa")
    print("   que o modulo encolheu na mesma proporcao que o genoma inteiro.")
    print("   So valores bem abaixo de 1 sao perda dirigida.")
    print("   Biossintese perdida e previsao de dependencia; degradacao perdida")
    print("   e estreitamento de nicho. Sao afirmacoes ecologicas diferentes e o")
    print("   texto precisa separa-las.")
    print("")
    print("   As colunas tem|exp e tem|gut contam genomas com ao menos um KO do")
    print("   modulo, e sao elas que sustentam uma afirmacao de ausencia. Uma")
    print("   mediana zero com 12 de 30 genomas positivos nao e ausencia, e")
    print("   heterogeneidade dentro do clado.")
    print("   E ausencia de KO nao e ausencia de gene: num grupo com 45% de")
    print("   anotabilidade o limiar do KofamScan derruba homologo divergente.")
    print("   Antes de afirmar auxotrofia, confirme no Pfam.")
    print("---- FIM ----")


if __name__ == "__main__":
    main()
