#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""dnds_saturacao.py -- as duplas abaixo da linha de identidade sao saturacao?

POR QUE. Na Figura 5 algumas duplas tem dN/dS dos genes dark MENOR que o dos
anotados, contra a tendencia das demais. A suspeita e metodologica, nao
biologica: NG86 corrige distancia sinonima por Jukes-Cantor, e quando dS se
aproxima de 1 a correcao explode e o quociente dN/dS perde sentido. Se as
excecoes forem justamente as duplas de dS alto, elas sao artefato e devem sair
do grafico com justificativa, em vez de ficar como excecoes inexplicadas.

O QUE FAZ. Separa as duplas pelo lado da linha, compara a distribuicao de dS
dos dois grupos, mede a associacao entre dS e a razao, e mostra o que cada
limiar de corte faria com o resultado.

Uso:
    python3 dnds_saturacao.py <dnds_classes_pares.tsv>
"""

import csv
import math
import sys

TAB = sys.argv[1] if len(sys.argv) > 1 else "dnds_classes_pares.tsv"


def fim(msg=""):
    if msg:
        print(msg)
    print("=== dnds_saturacao.py terminou ===")
    sys.exit(0)


def num(v):
    try:
        f = float(v)
    except (TypeError, ValueError):
        return None
    return f if f == f else None


def col(linhas, *nomes):
    for alvo in nomes:
        for c in linhas[0]:
            if (c or "").strip().lower() == alvo.lower():
                return c
    return None


def mediana(v):
    v = sorted(v)
    n = len(v)
    if not n:
        return None
    return v[n // 2] if n % 2 else (v[n // 2 - 1] + v[n // 2]) / 2.0


def spearman(a, b):
    def rk(v):
        o = sorted(range(len(v)), key=lambda i: v[i])
        r = [0.0] * len(v)
        i = 0
        while i < len(o):
            j = i
            while j + 1 < len(o) and v[o[j + 1]] == v[o[i]]:
                j += 1
            m = (i + j) / 2.0
            for t in range(i, j + 1):
                r[o[t]] = m
            i = j + 1
        return r
    ra, rb = rk(a), rk(b)
    n = len(a)
    ma, mb = sum(ra) / n, sum(rb) / n
    num_ = sum((x - ma) * (y - mb) for x, y in zip(ra, rb))
    den = math.sqrt(sum((x - ma) ** 2 for x in ra) * sum((y - mb) ** 2 for y in rb))
    return num_ / den if den else 0.0


try:
    with open(TAB, encoding="utf-8", errors="replace") as fh:
        linhas = list(csv.DictReader(fh, delimiter="\t"))
except OSError as e:
    fim("nao consegui abrir %s (%s)" % (TAB, e))
if not linhas:
    fim("tabela vazia: %s" % TAB)

c_gen = col(linhas, "Genus")
c_sp = col(linhas, "Species")
c_ads = col(linhas, "annotated dS")
c_dds = col(linhas, "dark dS")
c_aw = col(linhas, "annotated dN/dS")
c_dw = col(linhas, "dark dN/dS")
if not all((c_ads, c_dds, c_aw, c_dw)):
    print("colunas de dS e/ou dN/dS nao encontradas")
    print("presentes: %s" % ", ".join(linhas[0]))
    fim()

pares = []
for r in linhas:
    ads, dds = num(r[c_ads]), num(r[c_dds])
    aw, dw = num(r[c_aw]), num(r[c_dw])
    if None in (ads, dds, aw, dw) or aw <= 0 or dw <= 0:
        continue
    pares.append({
        "gen": (r.get(c_gen) or "?").strip(),
        "sp": (r.get(c_sp) or "?").strip(),
        "ads": ads, "dds": dds, "dsmax": max(ads, dds),
        "aw": aw, "dw": dw, "razao": dw / aw,
    })

if not pares:
    fim("nenhuma dupla utilizavel em %s" % TAB)

acima = [p for p in pares if p["razao"] > 1.0]
abaixo = [p for p in pares if p["razao"] <= 1.0]
print("duplas utilizaveis: %d  (acima da linha %d, abaixo %d)"
      % (len(pares), len(acima), len(abaixo)))

print("\n==== as duplas abaixo da linha ====")
print("%-12s %-26s %8s %8s %8s %8s %7s" % (
    "genero", "especie", "dS anot", "dS dark", "w anot", "w dark", "razao"))
for p in sorted(abaixo, key=lambda p: -p["dsmax"]):
    print("%-12s %-26s %8.4f %8.4f %8.4f %8.4f %7.3f" % (
        p["gen"][:12], p["sp"][:26], p["ads"], p["dds"], p["aw"], p["dw"],
        p["razao"]))

print("\n==== dS dos dois grupos ====")
for nome, grupo in (("acima da linha", acima), ("abaixo da linha", abaixo)):
    if not grupo:
        continue
    ds = [p["dsmax"] for p in grupo]
    print("%-16s n=%-3d  dS mediano %.4f   faixa %.4f a %.4f"
          % (nome, len(grupo), mediana(ds), min(ds), max(ds)))

rho = spearman([p["dsmax"] for p in pares], [p["razao"] for p in pares])
print("\nSpearman entre dS e a razao dark/anotado: %+.3f" % rho)
print("   negativo e forte: quanto maior o dS, menor a razao -- o padrao que")
print("   a saturacao produz. Perto de zero: as excecoes nao sao saturacao.")

print("\n==== efeito de cada limiar de dS ====")
print("%8s %6s %6s %8s %9s" % ("limiar", "fica", "sai", "acima", "razao med"))
for lim in (0.3, 0.5, 0.75, 1.0, 1.5, None):
    sel = pares if lim is None else [p for p in pares if p["dsmax"] <= lim]
    if not sel:
        continue
    ac = sum(1 for p in sel if p["razao"] > 1.0)
    print("%8s %6d %6d %8s %9.3f" % (
        "sem corte" if lim is None else "%.2f" % lim,
        len(sel), len(pares) - len(sel),
        "%d/%d" % (ac, len(sel)),
        mediana([p["razao"] for p in sel])))

print("\n==== leitura ====")
print("   Se as duplas abaixo da linha tiverem dS claramente maior que as")
print("   demais e o Spearman for negativo, o corte e justificado e deve ser")
print("   declarado no metodo. Se nao, as excecoes sao reais e o texto precisa")
print("   dizer que a diferenca entre classes nao vale para todas as duplas.")
print("=== dnds_saturacao.py terminou ===")
