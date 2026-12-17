#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""26_classe_pfam.py -- a classe funcional escala desproporcionalmente?

POR QUE. O percentil das 14 familias de sinalizacao e circular: elas foram
escolhidas por terem expoente alto. Aqui a classe e definida por FUNCAO, pela
descricao do HMM do Pfam, sem olhar o expoente -- e TODAS as classes sao
testadas, nao so a sinalizacao, para que a posicao dela no ranking signifique
alguma coisa.

AUDITORIA OBRIGATORIA. Classificar por expressao regular foi exatamente onde
o KEGG me enganou (rpoE, amt, alkB, sat). Por isso o script imprime, para cada
classe, quantas familias casaram e uma amostra dos nomes com a descricao. LEIA
essa amostra antes de acreditar em qualquer linha da tabela.

Uso:
    python3 26_classe_pfam.py <fundo.tsv> <prefixo> [--hmm ~/db/pfam/Pfam-A.hmm]
            [--amostra 6] [--coluna pic|exp] [--excluir FAM,FAM,...]
            [--juntar "classe A+classe B=novo nome"]
"""

import csv
import gzip
import io
import math
import os
import re
import sys
from collections import defaultdict

# Classe -> (padroes na descricao, padroes no nome). Ordem importa: a primeira
# classe que casar leva a familia, entao as mais especificas vem antes.
CLASSES = [
    ("mobile element",
     r"transposas|integrase|recombinase|insertion sequence|transposon|"
     r"phage integr|relaxase|conjugat",
     r"^rve$|^DDE_|^Transpos|^Integrase"),
    ("signal transduction",
     r"histidine kinase|response regulator|two.component|signal transduc|"
     r"PAS domain|GAF domain|diguanylate|c-di-GMP|chemotaxis|sensor|"
     r"phosphoacceptor|cyclic nucleotide.binding|anti.sigma",
     r"^HisKA|^HATPase_c$|^Response_reg$|^Hpt$|^PAS|^GAF|^GGDEF$|^EAL$|"
     r"^cNMP_binding$|^MCPsignal$|^CheW$"),
    ("transcriptional regulation",
     r"transcriptional regulator|transcription factor|helix.turn.helix|"
     r"DNA.binding|sigma.?70|sigma factor|transcriptional activator",
     r"^HTH_|^TetR_N$|^GntR$|^LysR|^MarR$|^Sigma70|^BTAD$|^AraC"),
    ("transport",
     r"transporter|permease|ABC transport|channel|symport|antiport|efflux|"
     r"periplasmic binding|substrate.binding|TonB.dependent",
     r"^ABC_|^MFS_|^BPD_transp|^SBP_bac|^TonB"),
    ("peptidase and protease",
     r"peptidase|protease|proteinase|zinc.dependent protease",
     r"^Peptidase_|^Trypsin$|^Lon_"),
    ("secondary metabolism",
     r"polyketide|non.ribosomal peptide|NRPS|lantibiotic|lanthipeptide|"
     r"bacteriocin|siderophore|condensation domain|thioesterase|"
     r"acyl carrier",
     r"^PKS_|^Condensation$|^AMP-binding$|^ACP|^Lant|^Thiopept"),
    ("redox and respiration",
     r"oxidoreductase|dehydrogenase|cytochrome|ferredoxin|iron.sulfur|"
     r"flavin|NAD\(P\)|reductase|oxidase|4Fe-4S|2Fe-2S",
     r"^Fer4|^Fer2|^NAD_binding|^Oxidored|^Cyt"),
    ("central metabolism",
     r"synthase|synthetase|transferase|kinase|hydrolase|lyase|isomerase|"
     r"mutase|carboxylase|aminotransferase|phosphatase|glycosyl",
     r"^Glyco_|^Methyltransf|^Aminotran"),
    ("translation and replication",
     r"ribosomal protein|tRNA|rRNA|aminoacyl|translation|DNA polymerase|"
     r"DNA repair|helicase|primase|gyrase|elongation factor",
     r"^Ribosomal_|^tRNA|^RNA_pol|^DEAD$|^Helicase"),
    ("cell envelope and motility",
     r"flagell|pilus|pili |fimbri|peptidoglycan|lipopolysaccharide|"
     r"outer membrane|S.layer|capsul|murein",
     r"^Flg|^Fli|^OMP|^Pil|^Big_"),
]


def fim():
    print("=== 26_classe_pfam.py terminou ===")
    sys.exit(0)


def main():
    argv = sys.argv[1:]

    def opt(n, p):
        if n in argv:
            i = argv.index(n)
            if len(argv) > i + 1:
                v = argv[i + 1]
                del argv[i:i + 2]
                return v
        return p

    HMM = os.path.expanduser(opt("--hmm", "~/db/pfam/Pfam-A.hmm"))
    EXCL = set(f.strip() for f in opt("--excluir", "").split(",") if f.strip())
    JUNTAR = opt("--juntar", "")
    AMO = int(opt("--amostra", "6"))
    COL = opt("--coluna", "pic")
    args = [a for a in argv if not a.startswith("--")]
    if len(args) < 2:
        sys.exit(__doc__)
    fundo_tsv, prefixo = args[:2]

    # ------------------------------------------------- expoentes do fundo
    b = open(fundo_tsv, encoding="utf-8", errors="replace").read()
    linhas = list(csv.DictReader(io.StringIO(b), delimiter="\t"))
    exp = {}
    for L in linhas:
        fam = (L.get("Pfam family") or "").strip()
        if not fam:
            continue
        v = {}
        for chave, col in (("exp", "Exponent (all genomes)"), ("pic", "PIC exponent")):
            try:
                v[chave] = float(L.get(col, "NA"))
            except (TypeError, ValueError):
                v[chave] = None
        exp[fam] = v
    print(">> %d familias no fundo" % len(exp))
    n_col = sum(1 for v in exp.values() if v.get(COL) is not None)
    print("   %d com a coluna '%s'" % (n_col, COL))
    if n_col < 50:
        print("!! poucas familias com essa coluna")
        fim()

    # ------------------------------------------------ descricoes do Pfam
    if not os.path.exists(HMM) and os.path.exists(HMM + ".gz"):
        HMM = HMM + ".gz"
    if not os.path.exists(HMM):
        print("!! nao achei %s" % HMM)
        fim()
    abrir = gzip.open if HMM.endswith(".gz") else open
    desc = {}
    nome = None
    with abrir(HMM, "rt", encoding="utf-8", errors="replace") as fh:
        for ln in fh:
            if ln.startswith("NAME "):
                nome = ln[5:].strip()
            elif ln.startswith("DESC ") and nome:
                desc[nome] = ln[5:].strip()
                nome = None
    print("   %d descricoes lidas de %s" % (len(desc), os.path.basename(HMM)))
    sem = [f for f in exp if f not in desc]
    if sem:
        print("   %d familias do fundo sem descricao (ficam em 'unclassified')"
              % len(sem))

    # ------------------------------------------------------ classificacao
    classe = {}
    for fam in exp:
        d = desc.get(fam, "")
        for rot, p_desc, p_nome in CLASSES:
            if (d and re.search(p_desc, d, re.I)) or re.search(p_nome, fam):
                classe[fam] = rot
                break
        else:
            classe[fam] = "unclassified"

    # --juntar "classe A+classe B=novo nome": funde classes ANTES de qualquer
    # teste, para que a classe fundida siga pre-especificada por funcao.
    ORDEM = [c[0] for c in CLASSES]
    if JUNTAR:
        if "=" not in JUNTAR:
            print("!! --juntar precisa da forma 'A+B=novo nome'")
            fim()
        partes, novo_nome = JUNTAR.rsplit("=", 1)
        alvo = [x.strip() for x in partes.split("+") if x.strip()]
        novo_nome = novo_nome.strip()
        desconhecidas = [x for x in alvo if x not in ORDEM]
        if desconhecidas:
            print("!! classe nao existe: %s" % ", ".join(desconhecidas))
            print("   classes validas: %s" % "; ".join(ORDEM))
            fim()
        n_antes = {x: sum(1 for f in classe if classe[f] == x) for x in alvo}
        for f in list(classe):
            if classe[f] in alvo:
                classe[f] = novo_nome
        ORDEM = [x for x in ORDEM if x not in alvo] + [novo_nome]
        print("\n>> fundidas em '%s': %s"
              % (novo_nome, ", ".join("%s (%d)" % (x, n_antes[x]) for x in alvo)))

    por_classe = defaultdict(list)
    for fam, rot in classe.items():
        por_classe[rot].append(fam)

    print("\n-- AUDITE: o que casou em cada classe --")
    for rot in ORDEM:
        fams = sorted(por_classe.get(rot, []))
        if not fams:
            print("\n   %s: NENHUMA familia casou" % rot)
            continue
        print("\n   %s: %d familias" % (rot, len(fams)))
        passo = max(1, len(fams) // AMO)
        for f in fams[::passo][:AMO]:
            print("      %-22s %s" % (f[:22], (desc.get(f, "(sem descricao)"))[:52]))
    print("\n   unclassified: %d familias" % len(por_classe.get("unclassified", [])))

    # -------------------------------------------------------- estatistica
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

    def mann_whitney(a, c):
        na, nc = len(a), len(c)
        if na < 3 or nc < 3:
            return None
        todos = list(a) + list(c)
        r = postos(todos)
        u = sum(r[:na]) - na * (na + 1) / 2.0
        mu = na * nc / 2.0
        cont = defaultdict(int)
        for v in todos:
            cont[v] += 1
        n = na + nc
        tie = sum(x ** 3 - x for x in cont.values())
        s2 = (na * nc / 12.0) * ((n + 1) - tie / float(n * (n - 1)))
        return (u - mu) / math.sqrt(s2) if s2 > 0 else None

    def p_normal(z):
        return math.erfc(abs(z) / math.sqrt(2.0))

    val = {f: exp[f][COL] for f in exp if exp[f].get(COL) is not None}
    if EXCL:
        achou = [f for f in EXCL if f in val]
        val = {f: v for f, v in val.items() if f not in EXCL}
        print("\n>> excluidas %d das %d familias pedidas: %s"
              % (len(achou), len(EXCL), ", ".join(sorted(achou))))
        faltou = sorted(EXCL - set(achou))
        if faltou:
            print("   nao estavam no fundo: %s" % ", ".join(faltou))
    todos_v = sorted(val.values())
    med_geral = todos_v[len(todos_v) // 2]
    print("\n   mediana geral das %d familias: %.3f" % (len(todos_v), med_geral))

    def tabela(rotulo, so_caract):
        """so_caract: compara apenas contra familias de classe conhecida.

        'unclassified' domina o fundo e esta deplecionada, entao 'contra todas
        as outras' mede em parte caracterizada vs nao caracterizada. A segunda
        tabela remove esse confundidor.
        """
        base = {f: v for f, v in val.items()
                if not so_caract or classe[f] != "unclassified"}
        print("\n-- %s (coluna '%s') --" % (rotulo, COL))
        print("   %-28s %5s %8s %8s %9s"
              % ("class", "n", "median", "MW z", "p"))
        res = []
        for rot in ORDEM + ["unclassified"]:
            if so_caract and rot == "unclassified":
                continue
            dentro = [base[f] for f in por_classe.get(rot, []) if f in base]
            fora = [base[f] for f in base if classe[f] != rot]
            if len(dentro) < 5 or len(fora) < 5:
                continue
            z = mann_whitney(dentro, fora)
            d = sorted(dentro)
            res.append({"classe": rot, "n": len(d), "med": d[len(d) // 2],
                        "z": z, "p": p_normal(z) if z is not None else None})
        res.sort(key=lambda r: -(r["z"] if r["z"] is not None else -9))
        m = sum(1 for r in res if r["p"] is not None) or 1
        for r in res:
            r["q"] = min(1.0, r["p"] * m) if r["p"] is not None else None
            print("   %-28s %5d %8.3f %8s %9s"
                  % (r["classe"][:28], r["n"], r["med"],
                     "%+.2f" % r["z"] if r["z"] is not None else "-",
                     "%.2g" % r["q"] if r["q"] is not None else "-"))
        print("   p x %d classes (Bonferroni). z positivo = escala acima." % m)
        return res

    res = tabela("escala por classe, contra todas as outras", False)
    res2 = tabela("o mesmo, SO contra familias caracterizadas", True)
    for r in res:
        for r2 in res2:
            if r2["classe"] == r["classe"]:
                r["z2"], r["q2"], r["n2"] = r2["z"], r2["q"], r2["n"]

    arq = "%s_classe_pfam.tsv" % prefixo
    with open(arq, "w", newline="", encoding="utf-8") as out:
        w = csv.writer(out, delimiter="\t")
        w.writerow(["Class", "Families tested", "Median exponent",
                    "Mann-Whitney z (vs all)", "p (Bonferroni, vs all)",
                    "Mann-Whitney z (vs characterized)",
                    "p (Bonferroni, vs characterized)"])
        for r in res:
            g = lambda v, s2="%.3f": (s2 % v) if v is not None else "NA"
            w.writerow([r["classe"], r["n"], "%.4f" % r["med"],
                        g(r["z"]), g(r.get("q"), "%.3g"),
                        g(r.get("z2")), g(r.get("q2"), "%.3g")])
    arq2 = "%s_classe_familias.tsv" % prefixo
    with open(arq2, "w", newline="", encoding="utf-8") as out:
        w = csv.writer(out, delimiter="\t")
        w.writerow(["Pfam family", "Class", "Description",
                    "Exponent (all genomes)", "PIC exponent"])
        for fam in sorted(exp):
            w.writerow([fam, classe[fam], desc.get(fam, ""),
                        "%.4f" % exp[fam]["exp"] if exp[fam]["exp"] is not None else "NA",
                        "%.4f" % exp[fam]["pic"] if exp[fam]["pic"] is not None else "NA"])
    print("\n>> escrito %s e %s" % (arq, arq2))
    fim()


if __name__ == "__main__":
    main()
