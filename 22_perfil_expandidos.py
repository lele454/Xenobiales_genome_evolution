#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""22_perfil_expandidos.py -- retrato metabolico dos genomas expandidos.

POR QUE. O trabalho caracterizou em detalhe o que o clado reduzido PERDEU e
nunca perguntou o que os expandidos TEM. Nos resultados atuais os genomas
grandes aparecem so como "maiores" e "menos anotaveis", o que deixa o artigo
sem retrato ecologico. Este script e o espelho do 14_marker_kos.py.

SALVAGUARDA. Os KOs nao sao escritos a mao: o script resolve cada gene pelo
SIMBOLO na lista do KEGG e imprime o nome completo ao lado da prevalencia.
Simbolo que nao resolve e reportado. Confira os nomes antes de usar qualquer
numero -- e para isso que eles estao impressos.

TRES PARTES.
 A. Marcadores por eixo fisiologico, com prevalencia nos tres grupos.
 B. Varredura sem curadoria: todo KO presente em >=80% de um grupo e <=20% do
    outro, que e onde aparece o que eu nao pensei em procurar.
 C. Capacidade de aquisicao, por classe funcional, normalizada por mil genes:
    receptor dependente de TonB, transportador ABC, sistema de dois
    componentes, fator sigma, glicosil hidrolase, peptidase. Aqui a diferenca
    e quantitativa, nao de presenca.

Uso:
    python3 22_perfil_expandidos.py <prefixo> [--kofam DIR] [--faa DIR]
            [--sizes tabelas/phylum_phylum.tsv] [--corte-mb 5,7]
            [--gen-pequeno Bruticola]
"""

import csv
import glob
import io
import os
import re
import sys
from collections import defaultdict

# Pastas de dados, configuraveis por variavel de ambiente (ver README).
# Os padroes supoem execucao a partir da raiz do projeto.
CASA = os.path.expanduser("~")
BRU = os.environ.get("BRUTICOLA_DIR", "Bruticola")
ACC = re.compile(r"GC[AF]_\d+\.\d+")
NU = re.compile(r"\d{6,}\.\d+")


def nucleo(x):
    m = ACC.search(x or "")
    if m:
        return m.group(0).split("_", 1)[1]
    m = NU.search(x or "")
    return m.group(0) if m else None


argv = sys.argv[1:]


def opt(nome, padrao):
    if nome in argv:
        i = argv.index(nome)
        if len(argv) > i + 1:
            v = argv[i + 1]
            del argv[i:i + 2]
            return v
    return padrao


KOFAM = os.path.expanduser(opt("--kofam", os.path.join(BRU, "anotacao_full", "kofam")))
FAA = os.path.expanduser(opt("--faa", os.path.join(BRU, "anotacao", "faa")))
TAB = os.path.expanduser(opt("--sizes", "tabelas/phylum_phylum.tsv"))
CORTE = opt("--corte-mb", "5,7")
GEN_PEQ = [g.strip() for g in opt("--gen-pequeno", "Bruticola").split(",") if g.strip()]
argv = [a for a in argv if not a.startswith("--")]
if not argv:
    sys.exit(__doc__)
PREFIXO = argv[0]


def fim(msg=""):
    if msg:
        print(msg)
    print("=== 22_perfil_expandidos.py terminou ===")
    sys.exit(0)


# ----------------------------------------------------- marcadores por eixo
# Cada entrada e (simbolo, padrao esperado na descricao). O padrao existe
# porque simbolo sozinho resolve para o KO errado com frequencia: 'rpoE' da a
# subunidade delta da RNA polimerase e nao o fator sigma ECF; 'amt' da gcvT do
# sistema da glicina; 'alkB' da a demetilase de DNA. Com o padrao, o script
# pega o KO cujo nome confere, e avisa quando o simbolo existe mas nenhum dos
# seus KOs bate com o esperado.
# Simbolo vazio significa buscar so pela descricao.
BLOCOS = [
 ("Oxigenio e cadeia respiratoria", [
  ("coxA", "cytochrome c oxidase subunit I"),
  ("coxB", "cytochrome c oxidase subunit II"),
  ("cydA", "cytochrome bd"), ("cydB", "cytochrome bd"),
  ("ccoN", "cbb3"), ("ndh", "NADH"),
  ("nuoA", "NADH-quinone"), ("nuoD", "NADH-quinone"),
  ("sdhA", "succinate dehydrogenase.*flavoprotein"),
  ("sdhB", "succinate dehydrogenase.*iron-sulfur"),
  ("atpA", "ATP synthase"), ("atpD", "ATP synthase"),
  ("petA", "ubiquinol-cytochrome c reductase"),
  ("", "cytochrome c oxidase cbb3-type subunit II")]),
 ("Aceptores alternativos de eletron", [
  ("narG", "nitrate reductase"), ("napA", "nitrate reductase"),
  ("nirK", "nitrite reductase"), ("nirS", "nitrite reductase"),
  ("norB", "nitric oxide reductase"), ("nosZ", "nitrous"),
  ("frdA", "fumarate reductase"), ("nrfA", "nitrite reductase"),
  ("dsrA", "sulfite reductase"), ("sat", "sulfate adenylyltransferase"),
  ("sqr", "sulfide"), ("soxB", "sulfo")]),
 ("Carbono central", [
  ("gltA", "citrate synthase"), ("icd", "isocitrate dehydrogenase"),
  ("mdh", "malate dehydrogenase"), ("fumC", "fumarate hydratase"),
  ("pfkA", "phosphofructokinase"), ("pyk", "pyruvate kinase"),
  ("zwf", "glucose-6-phosphate"), ("edd", "phosphogluconate dehydratase"),
  ("eda", "deoxyphosphogluconate aldolase"), ("aceA", "isocitrate lyase"),
  ("aceB", "malate synthase"), ("ppc", "phosphoenolpyruvate carboxylase"),
  ("pckA", "phosphoenolpyruvate carboxykinase")]),
 ("Degradacao de substrato complexo", [
  ("bglX", "glucosidase"), ("chiA", "chitinase"), ("catA", "catechol"),
  ("pcaG", "protocatechuate"), ("boxA", "benzoyl"),
  ("paaK", "phenylacetate"), ("paaX", "phenylacetic"),
  ("alkB", "alkane"), ("flK", "fluoroacet"),
  ("nagZ", "hexosaminidase"), ("abmG", "aminobenzoate")]),
 ("Anaerobiose e fermentacao", [
  ("", "superoxide reductase"), ("citF", "citrate lyase"),
  ("citE", "citrate lyase"), ("oadB", "carboxybiotin"),
  ("adhE", "alcohol dehydrogenase"),
  ("", "2-oxoglutarate ferredoxin oxidoreductase subunit alpha"),
  ("", "2-oxoisovalerate ferredoxin oxidoreductase"),
  ("", "pyruvate ferredoxin oxidoreductase"),
  ("cobS", "cobinamide"), ("btuC", "cobalamin transport")]),
 ("Nitrogenio e enxofre", [
  ("nifH", "nitrogenase"), ("glnA", "glutamine synthetase"),
  ("gdhA", "glutamate dehydrogenase"), ("amt", "ammonium transporter"),
  ("nasA", "nitrate reductase"), ("cysK", "cysteine synthase"),
  ("cysD", "sulfate adenylyltransferase"), ("nirB", "nitrite reductase")]),
 ("Motilidade, adesao e quimiotaxia", [
  ("fliC", "flagellin"), ("flgB", "flagellar"), ("flhA", "flagellar"),
  ("cheA", "chemotaxis"), ("cheY", "chemotaxis"), ("pilA", "pilus"),
  ("pilT", "twitching"), ("mcp", "methyl-accepting")]),
 ("Regulacao e estresse", [
  ("", "RNA polymerase sigma-70 factor, ECF"),
  ("katE", "catalase"), ("katG", "catalase-peroxidase"),
  ("", "superoxide dismutase"), ("oxyR", "oxidative stress"),
  ("prkC", "serine/threonine"), ("crp", "CRP/FNR")]),
]

# ----------------------------------------------------- classes para contagem
# Padroes largos: o KEGG escreve receptor dependente de TonB como "iron
# complex outermembrane recepter protein" (com a grafia errada que esta no
# proprio banco), e transportador ABC como "transport system permease".
CLASSES = [
 ("receptor de membrana externa", r"outermembrane recepter|outer membrane receptor|TonB"),
 ("transportador ABC",           r"transport system (permease|ATP-binding|substrate-binding)"),
 ("sistema de dois componentes", r"two-component system"),
 ("fator sigma",                 r"RNA polymerase sigma|sigma-70 factor|sigma factor"),
 ("glicosil hidrolase",          r"glycoside hydrolase|glucosidase|glucanase|"
                                 r"xylanase|chitinase|amylase|galactosidase"),
 ("peptidase e protease",        r"peptidase|protease"),
 ("quimiotaxia (MCP)",           r"methyl-accepting chemotaxis"),
 ("regulador transcricional",    r"family transcriptional regulator"),
]


def nomes_ko():
    arq = os.path.join(os.environ.get("KEGG_DIR", os.environ.get("KEGG_DIR", os.path.join(CASA, "db", "kegg"))), "ko_list.txt")
    if not os.path.exists(arq):
        try:
            os.makedirs(os.path.dirname(arq), exist_ok=True)
            import urllib.request
            urllib.request.urlretrieve("https://rest.kegg.jp/list/ko", arq)
        except Exception as e:
            fim("sem a lista de KO (%s); sem ela este script nao resolve nada"
                % type(e).__name__)
    d = {}
    for ln in open(arq, encoding="utf-8", errors="replace"):
        p = ln.rstrip("\n").split("\t")
        if len(p) > 1:
            d[p[0].replace("ko:", "")] = p[1]
    return d


NOME = nomes_ko()
print(">> %d KOs na lista do KEGG" % len(NOME))

# simbolo -> KO. O campo e "simb1, simb2; descricao".
POR_SIMB = defaultdict(list)
SIMB_EXATO = defaultdict(set)      # KO -> simbolos na caixa original
for k, v in NOME.items():
    simb = v.split(";")[0] if ";" in v else ""
    for s in simb.split(","):
        s = s.strip()
        if s:
            POR_SIMB[s.lower()].append(k)
            SIMB_EXATO[k].add(s)


def resolve(simbolo, padrao):
    """Devolve (ko, aviso). Prefere KO cujo nome bate com o padrao."""
    rx = re.compile(padrao, re.I) if padrao else None
    if simbolo:
        ks = POR_SIMB.get(simbolo.lower()) or []
        if rx:
            bons = [k for k in ks if rx.search(NOME.get(k, ""))]
            if bons:
                # desempate pela caixa: 'sdhA' bacteriano contra 'SDHA'
                # eucariotico casam o mesmo padrao e o mesmo simbolo
                exatos = [k for k in bons if simbolo in SIMB_EXATO.get(k, ())]
                return (exatos[0] if exatos else bons[0]), None
            if ks:
                return None, ("simbolo '%s' existe mas nenhum dos %d KOs bate "
                              "com '%s' (ex.: %s)"
                              % (simbolo, len(ks), padrao, NOME.get(ks[0], "")[:40]))
            return None, "simbolo '%s' nao existe na lista" % simbolo
        if ks:
            exatos = [k for k in ks if simbolo in SIMB_EXATO.get(k, ())]
            return (exatos[0] if exatos else ks[0]), None
        return None, "simbolo '%s' nao existe" % simbolo
    bons = [k for k in sorted(NOME) if rx.search(NOME[k])]
    if not bons:
        return None, "nada com a descricao '%s'" % padrao
    return bons[0], None


# ----------------------------------------------------------------- grupos
def ler_tab(cam):
    b = open(cam, encoding="utf-8", errors="replace").read()
    sep = "\t" if "\t" in b.splitlines()[0] else ","
    return list(csv.DictReader(io.StringIO(b), delimiter=sep))


def campo(L, alvo):
    for k, v in L.items():
        if k and k.strip().lower() == alvo.lower():
            return (v or "").strip()
    return ""


if not os.path.exists(TAB):
    fim("nao achei %s" % TAB)
lo, hi = (5.0, 7.0)
if "," in CORTE:
    lo, hi = [float(x) for x in CORTE.split(",")[:2]]

info = {}
for L in ler_tab(TAB):
    k = nucleo(campo(L, "Accession"))
    if not k:
        continue
    if campo(L, "Order") and "Xenobiales" not in campo(L, "Order"):
        continue
    try:
        mb = float(campo(L, "Mb"))
        cp = float(campo(L, "Completeness"))
    except ValueError:
        continue
    if mb <= 0 or cp <= 0:
        continue
    info[k] = {"mb": mb * 100.0 / cp, "gen": campo(L, "Genus")}

grupo = {}
for k, d in info.items():
    if d["mb"] >= hi:
        grupo[k] = "expandido"
    elif d["gen"] in GEN_PEQ:
        grupo[k] = GEN_PEQ[0]
    elif d["mb"] <= lo:
        grupo[k] = "outros pequenos"
GRUPOS = ["expandido", GEN_PEQ[0], "outros pequenos"]
n_gr = {g: sum(1 for v in grupo.values() if v == g) for g in GRUPOS}
print(">> grupos: " + " | ".join("%s %d" % (g, n_gr[g]) for g in GRUPOS))
if n_gr["expandido"] < 5:
    fim("grupo expandido pequeno demais")

# --------------------------------------------------------- le o kofam
def kos_do_genoma(k):
    arqs = [x for pat in (k + "*", "GCA_" + k + "*", "GCF_" + k + "*")
            for x in glob.glob(os.path.join(KOFAM, pat)) if os.path.isfile(x)]
    if not arqs:
        return None
    pres, cont = set(), defaultdict(int)
    for x in arqs:
        for ln in open(x, encoding="utf-8", errors="replace"):
            if ln.startswith("*"):
                p = ln.rstrip("\n").split("\t")
                if len(p) > 2 and p[2].strip():
                    pres.add(p[2].strip())
                    cont[p[2].strip()] += 1
    return pres, cont


def n_genes(k):
    for pat in ("GCA_" + k + ".faa", "GCF_" + k + ".faa", "*" + k + "*.faa"):
        for x in glob.glob(os.path.join(FAA, pat)):
            n = 0
            for ln in open(x, encoding="utf-8", errors="replace"):
                if ln.startswith(">"):
                    n += 1
            return n
    return 0


dados = {}
for k in sorted(grupo):
    r = kos_do_genoma(k)
    if r is None:
        continue
    dados[k] = {"pres": r[0], "cont": r[1], "n": n_genes(k), "g": grupo[k]}
print(">> %d genomas com kofam lido" % len(dados))
usados = {g: sum(1 for d in dados.values() if d["g"] == g) for g in GRUPOS}
print("   " + " | ".join("%s %d" % (g, usados[g]) for g in GRUPOS))
if not dados:
    fim("nenhum genoma com kofam")


def prev(ko, g):
    tot = usados[g]
    if not tot:
        return None
    return 100.0 * sum(1 for d in dados.values()
                       if d["g"] == g and ko in d["pres"]) / tot


# ------------------------------------------------------------- parte A
linhas = []
print("\n" + "=" * 74)
print("A. MARCADORES POR EIXO FISIOLOGICO")
print("   prevalencia (% dos genomas do grupo). CONFIRA O NOME de cada KO.")
nao_resolvidos = []
for bloco, entradas in BLOCOS:
    print("\n-- %s --" % bloco)
    print("   %-7s %-9s %6s %6s %6s  %s"
          % ("gene", "KO", "exp", GEN_PEQ[0][:6], "outros", "nome no KEGG"))
    for simb, padrao in entradas:
        ko, aviso = resolve(simb, padrao)
        s = simb or padrao[:7]
        if not ko:
            nao_resolvidos.append(aviso or s)
            continue
        ps = [prev(ko, g) for g in GRUPOS]
        nm = NOME.get(ko, "")
        nm = nm[:44] + "..." if len(nm) > 47 else nm
        print("   %-7s %-9s %5.0f%% %5.0f%% %5.0f%%  %s"
              % (s, ko, ps[0] or 0, ps[1] or 0, ps[2] or 0, nm))
        linhas.append({"Block": bloco, "Symbol": s, "KO": ko,
                       "Name": NOME.get(ko, ""),
                       "Pct expanded": "%.1f" % (ps[0] or 0),
                       "Pct %s" % GEN_PEQ[0]: "%.1f" % (ps[1] or 0),
                       "Pct other small": "%.1f" % (ps[2] or 0)})
if nao_resolvidos:
    print("\n   NAO RESOLVIDOS (%d):" % len(nao_resolvidos))
    for a in nao_resolvidos:
        print("     %s" % a)

# ------------------------------------------------------------- parte B
print("\n" + "=" * 74)
print("B. VARREDURA SEM CURADORIA")
print("   KO em >= 80% de um grupo e <= 20% do outro.")
todos_ko = set()
for d in dados.values():
    todos_ko |= d["pres"]
so_exp, so_peq = [], []
for ko in todos_ko:
    pe, pp = prev(ko, "expandido"), prev(ko, GEN_PEQ[0])
    if pe is None or pp is None:
        continue
    if pe >= 80 and pp <= 20:
        so_exp.append((pe - pp, ko, pe, pp))
    elif pp >= 80 and pe <= 20:
        so_peq.append((pp - pe, ko, pe, pp))
for rot, lst in (("presentes nos EXPANDIDOS, ausentes em %s" % GEN_PEQ[0], so_exp),
                 ("presentes em %s, ausentes nos expandidos" % GEN_PEQ[0], so_peq)):
    lst.sort(reverse=True)
    print("\n-- %s: %d KOs --" % (rot, len(lst)))
    for d_, ko, pe, pp in lst[:30]:
        nm = NOME.get(ko, "")
        nm = nm[:50] + "..." if len(nm) > 53 else nm
        print("   %-9s %5.0f%% vs %5.0f%%  %s" % (ko, pe, pp, nm))
    if len(lst) > 30:
        print("   (%d a mais no TSV)" % (len(lst) - 30))

# ------------------------------------------------------------- parte C
print("\n" + "=" * 74)
print("C. CAPACIDADE DE AQUISICAO, por mil genes")
print("   mediana de copias por mil genes preditos. Diferenca quantitativa.")
print("   %-28s %5s %8s %8s %8s" % ("classe", "KOs", "exp",
                                           GEN_PEQ[0][:7], "outros"))
linhas_c = []
for rot, pad in CLASSES:
    rx = re.compile(pad, re.I)
    kos = {k for k, v in NOME.items() if rx.search(v)}
    med = {}
    for g in GRUPOS:
        vs = []
        for d in dados.values():
            if d["g"] != g or not d["n"]:
                continue
            vs.append(1000.0 * sum(d["cont"].get(k, 0) for k in kos) / d["n"])
        vs.sort()
        med[g] = vs[len(vs) // 2] if vs else 0.0
    print("   %-28s %5d %8.2f %8.2f %8.2f"
          % (rot, len(kos), med[GRUPOS[0]], med[GRUPOS[1]], med[GRUPOS[2]]))
    if not kos:
        print("      ^ nenhum KO casou este padrao: o zero e do padrao, nao do dado")
    linhas_c.append({"Class": rot, "KOs matched": len(kos),
                     "Per 1000 genes expanded": "%.2f" % med[GRUPOS[0]],
                     "Per 1000 genes %s" % GEN_PEQ[0]: "%.2f" % med[GRUPOS[1]],
                     "Per 1000 genes other small": "%.2f" % med[GRUPOS[2]]})
print("\n   Por mil genes, nao em contagem bruta: genoma maior tem mais de")
print("   tudo. So razao acima de 1 nesta tabela e enriquecimento de verdade.")

# ------------------------------------------------------------------ saida
import csv as _c
for nome_arq, dados_l in (("%s_marcadores.tsv" % PREFIXO, linhas),
                          ("%s_classes.tsv" % PREFIXO, linhas_c)):
    if not dados_l:
        continue
    with open(nome_arq, "w", newline="", encoding="utf-8") as out:
        w = _c.DictWriter(out, fieldnames=list(dados_l[0].keys()), delimiter="\t")
        w.writeheader()
        for L in dados_l:
            w.writerow(L)
    print(">> escrito %s" % nome_arq)

with open("%s_exclusivos.tsv" % PREFIXO, "w", newline="", encoding="utf-8") as out:
    w = _c.writer(out, delimiter="\t")
    w.writerow(["KO", "Name", "Pct expanded", "Pct %s" % GEN_PEQ[0], "Side"])
    for lado, lst in (("expanded", so_exp), (GEN_PEQ[0], so_peq)):
        for d_, ko, pe, pp in sorted(lst, reverse=True):
            w.writerow([ko, NOME.get(ko, ""), "%.1f" % pe, "%.1f" % pp, lado])
print(">> escrito %s_exclusivos.tsv" % PREFIXO)
fim()
