#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Figure 3 - PIC scaling exponents by KEGG BRITE category.

Usage:
    python3 fig3_exponents.py [exponents.tsv] [out.pdf] [ko|copies|KO-ann|...]
                              [--ref V | --ref V_expanding,V_contracting]

Defaults: tabelas/scaling_exponents.tsv -> figuras/fig3_exponents.pdf

The table must be one row per category, with one column for the category
name and, for each branch compared, an exponent column and (optionally) a
standard-error column with the same suffix, e.g.

    category  exp_expanding  se_expanding  exp_other  se_other  z

If the table is not found the script lists every .tsv in tabelas/ with its
header, so the right file and column names can be identified, and stops.
"""

import csv
import glob
import os
import re
import sys

argv = list(sys.argv[1:])
ref_arg = None
if "--ref" in argv:
    _i = argv.index("--ref")
    ref_arg = argv[_i + 1] if len(argv) > _i + 1 else None
    argv = argv[:_i] + argv[_i + 2:]

TAB = argv[0] if len(argv) > 0 else "tabelas/scaling_exponents.tsv"
OUT = argv[1] if len(argv) > 1 else "figuras/fig3_exponents.pdf"

INK = "#1a1a1a"
CINZA = "#9a9a9a"
LARANJA = "#d1600a"
AZUL = "#2a6ebb"


def fim(msg=""):
    if msg:
        print(msg)
    print("=== fig3_exponents.py terminou ===")
    sys.exit(0)


def diagnostico():
    print("tabela nao encontrada: %s" % TAB)
    alvos = sorted(glob.glob("tabelas/*.tsv")) or sorted(glob.glob("*.tsv"))
    if not alvos:
        print("nenhum .tsv encontrado em tabelas/ nem no diretorio atual")
        fim()
    print("")
    print("arquivos disponiveis (%d):" % len(alvos))
    for a in alvos:
        try:
            with open(a, encoding="utf-8", errors="replace") as fh:
                cab = fh.readline().rstrip("\n")
                n = sum(1 for _ in fh)
        except OSError as e:
            print("  %-46s  [erro: %s]" % (a, e))
            continue
        print("  %-46s  %5d linhas" % (a, n))
        print("      %s" % (cab[:300] if cab else "(vazio)"))
    print("")
    print("a figura precisa de: categoria + expoente por ramo (+ erro padrao)")
    fim()


if not os.path.exists(TAB):
    diagnostico()

with open(TAB, encoding="utf-8") as fh:
    linhas = list(csv.DictReader(fh, delimiter="\t"))
if not linhas:
    fim("tabela vazia: %s" % TAB)

cols = list(linhas[0].keys())


def num(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


# ---- identificar colunas -------------------------------------------------
# esquema esperado: "<metrica> <grupo> exponent" / " se" / " n", "<metrica> z"
# grupos: exp (ramo em expansao), con (ramo em contracao), all (tudo)
cat_col = None
for c in cols:
    k = c.strip().lower()
    if any(t in k for t in ("categ", "brite", "level2", "level_2", "funcao")):
        cat_col = c
        break
if cat_col is None:
    cat_col = cols[0]

PAD = re.compile(r"^(?P<m>.+?)\s+(?P<g>exp|con|all)\s+exponent$", re.I)

achados = {}
for c in cols:
    m = PAD.match(c.strip())
    if m:
        achados.setdefault(m.group("m").strip(), {})[m.group("g").lower()] = c

if not achados:
    print("nao identifiquei coluna de expoente em %s" % TAB)
    print("colunas presentes: %s" % ", ".join(cols))
    fim()

metricas = sorted(achados)
alvo = (argv[2].lower() if len(argv) > 2 else "ko")
metrica = next((m for m in metricas if alvo in m.lower()), None)
if metrica is None:
    metrica = next((m for m in metricas if "ko" in m.lower()), metricas[0])
    if len(argv) > 2:
        print("metrica '%s' nao encontrada; usando '%s'" % (argv[2], metrica))

grupos = achados[metrica]
sufixos, exp_cols, se_cols = [], {}, {}
for g, rot in (("exp", "expanding"), ("con", "contracting")):
    if g in grupos:
        sufixos.append(rot)
        exp_cols[rot] = grupos[g]
        alvo_se = grupos[g][:-len("exponent")] + "se"
        se_cols[rot] = next((c for c in cols
                             if c.strip().lower() == alvo_se.strip().lower()), None)
        if se_cols[rot] is None:
            del se_cols[rot]
if not sufixos:
    sufixos = ["all"]
    exp_cols["all"] = grupos["all"]

z_col = next((c for c in cols
              if c.strip().lower() == (metrica + " z").lower()), None)
if z_col is None:
    z_col = next((c for c in cols if c.strip().lower() in
                  ("z", "z_score", "zscore", "z_diff")), None)

print("metricas disponiveis: %s" % ", ".join(metricas))
print("metrica usada: %s" % metrica)

if ref_arg:
    try:
        refs = [float(v) for v in ref_arg.replace(";", ",").split(",") if v.strip()]
    except ValueError:
        fim("--ref aceita um numero, ou dois separados por virgula")
elif "ann" in metrica.lower():
    refs = [1.0]
else:
    refs = []
print("referencia: %s" % (", ".join("%g" % v for v in refs) or "nenhuma"))
if not refs:
    print("   com denominador em Mb a proporcionalidade NAO e 1: ela vale o")
    print("   expoente do total, que o 02 imprime por contagem. Passe")
    print("   --ref <expansao>,<contracao> para desenhar as duas linhas.")
print("tabela: %s" % TAB)
print("categoria: %s" % cat_col)
print("expoentes: %s" % ", ".join(exp_cols[k] for k in sufixos))
print("erros    : %s" % ", ".join(se_cols.get(k, "-") for k in sufixos))
print("z        : %s" % (z_col or "-"))

# ---- montar os dados -----------------------------------------------------
dados = []
for r in linhas:
    nome = (r[cat_col] or "").strip()
    if not nome:
        continue
    vals, erros = [], []
    for s in sufixos:
        vals.append(num(r[exp_cols[s]]))
        erros.append(num(r[se_cols[s]]) if s in se_cols else None)
    if all(v is None for v in vals):
        continue
    z = num(r[z_col]) if z_col else None
    dados.append((nome, vals, erros, z))

if not dados:
    fim("nenhuma linha utilizavel em %s" % TAB)

def chave(d):
    for v in d[1]:
        if v is not None:
            return v
    return 0.0


dados.sort(key=chave)
print("categorias: %d" % len(dados))
for k, rot in enumerate(sufixos):
    faltam = sum(1 for d in dados if d[1][k] is None)
    if faltam:
        print("  sem valor em %s: %d" % (rot, faltam))

# ---- desenhar ------------------------------------------------------------
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

plt.rcParams.update({
    "font.size": 8, "axes.labelsize": 9, "xtick.labelsize": 8,
    "ytick.labelsize": 8, "legend.fontsize": 8,
    "axes.edgecolor": INK, "axes.linewidth": 0.8,
    "xtick.direction": "out", "ytick.direction": "out",
    "pdf.fonttype": 42, "ps.fonttype": 42,
})

alt = max(2.6, 0.26 * len(dados) + 1.3)
maxrot = max(len(d[0]) for d in dados)
larg = min(9.5, max(5.6, 3.9 + 0.062 * maxrot))
fig, ax = plt.subplots(figsize=(larg, alt))

ys = list(range(len(dados)))
ax.axvline(0.0, color=CINZA, lw=0.8, zorder=1)
if len(refs) == 1:
    ax.axvline(refs[0], color=CINZA, lw=0.8, ls=(0, (4, 3)), zorder=1)
else:
    for v, cor in zip(refs[:2], (LARANJA, AZUL)):
        ax.axvline(v, color=cor, lw=0.9, ls=(0, (4, 3)), zorder=1, alpha=0.8)

dois = len(sufixos) > 1
for y, (_, vals, erros, _) in zip(ys, dados):
    if dois and vals[0] is not None and vals[1] is not None:
        ax.plot([vals[0], vals[1]], [y, y], color=CINZA, lw=1.0, zorder=2)

for idx, (cor, marc, face) in enumerate(
        ((LARANJA, "o", LARANJA), (AZUL, "o", "white"))[:len(sufixos)]):
    pts = [(y, d[1][idx], d[2][idx]) for y, d in zip(ys, dados)
           if d[1][idx] is not None]
    if not pts:
        continue
    yy = [p[0] for p in pts]
    xs = [p[1] for p in pts]
    es = [p[2] if p[2] is not None else 0.0 for p in pts]
    if any(e > 0 for e in es):
        ax.errorbar(xs, yy, xerr=es, fmt="none", ecolor=cor, elinewidth=0.9,
                    capsize=1.8, zorder=3)
    ax.scatter(xs, yy, s=30, marker=marc, facecolor=face, edgecolor=cor,
               lw=1.1, zorder=4)

rot = []
for nome, _, _, z in dados:
    rot.append(nome + ("  *" if z is not None and abs(z) > 2 else ""))
ax.set_yticks(ys)
ax.set_yticklabels(rot)
ax.set_ylim(-0.8, len(dados) - 0.2)
ax.set_xlabel("scaling exponent (log-log regression across genomes)")
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.tick_params(axis="y", length=0)
ax.margins(x=0.06)

leg = [Line2D([], [], color=LARANJA, marker="o", ls="none", ms=5.5,
              markerfacecolor=LARANJA, label=sufixos[0] + " branch")]
if dois:
    leg.append(Line2D([], [], color=AZUL, marker="o", ls="none", ms=5.5,
                      markerfacecolor="white", label=sufixos[1] + " branch"))
if len(refs) == 1:
    leg.append(Line2D([], [], color=CINZA, ls=(0, (4, 3)), lw=0.8,
                      label="proportional (exponent %g)" % refs[0]))
else:
    for v, cor, rot in zip(refs[:2], (LARANJA, AZUL), sufixos):
        leg.append(Line2D([], [], color=cor, ls=(0, (4, 3)), lw=0.9,
                          label="proportional, %s (%g)" % (rot, v)))
ax.legend(handles=leg, loc="upper center", bbox_to_anchor=(0.5, -0.055 - 26.0 / (alt * 100)),
          ncol=len(leg), frameon=False, handletextpad=0.6, columnspacing=2.0,
          borderaxespad=0.0)

fig.tight_layout()
os.makedirs(os.path.dirname(OUT) or ".", exist_ok=True)
fig.savefig(OUT, bbox_inches="tight")
plt.close(fig)
print("escrito: %s" % OUT)
fim()
