#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""37_suplementar_xlsx.py -- as tabelas suplementares num unico arquivo Excel

Reaproveita o MAPA de curadoria do 36_suplementar.py, para que os dois nunca
divirjam: uma tabela descartada la nao aparece aqui.

Uma aba por tabela, mais uma aba de indice na frente com numero, tema,
legenda, origem e dimensoes. Tudo em ingles. Sem formulas, entao nao ha o que
recalcular.

Uso:
    python3 37_suplementar_xlsx.py <pasta das tabelas> <arquivo.xlsx>
            [--mapa scripts/36_suplementar.py]
"""

import csv
import importlib.util
import os
import re
import sys

try:
    import openpyxl
    from openpyxl.styles import Alignment, Font, PatternFill
    from openpyxl.utils import get_column_letter
except ImportError:
    sys.exit("!! falta openpyxl: pip install openpyxl")



# Traducao de rotulos que sairam dos scripts em portugues. A planilha vai para
# revisores, entao nada pode ficar em portugues -- nem cabecalho, nem valor de
# celula. Qualquer string que sobrar e sinalizada ao fim, em vez de passar.
TRADUZ = {
    # cabecalhos
    "Pct com KO": "Pct with KO",
    "Pct so Pfam": "Pct Pfam only",
    "Pct nenhum": "Pct neither",
    # valores de grupo
    "TODOS": "ALL", "fora": "outside", "dentro": "inside",
    "nao-RiPP": "non-RiPP", "grande": "large", "pequeno": "small",
    "outro": "other", "expansao": "expanding", "contracao": "contracting",
    # vereditos do teste de denominador
    "igual": "same",
    "MUDA (so um dos dois e significativo)":
        "CHANGES (significant under one denominator only)",
    "INVERTE": "REVERSES",
    # classes funcionais
    "receptor de membrana externa": "outer membrane receptor",
    "transportador ABC": "ABC transporter",
    "sistema de dois componentes": "two-component system",
    "fator sigma": "sigma factor",
    "glicosil hidrolase": "glycoside hydrolase",
    "peptidase e protease": "peptidase and protease",
    "quimiotaxia (MCP)": "chemotaxis (MCP)",
    "regulador transcricional": "transcriptional regulator",
    # blocos fisiologicos do perfil
    "Oxigenio e cadeia respiratoria": "Oxygen and respiratory chain",
    "Aceptores alternativos de eletron": "Alternative electron acceptors",
    "Anaerobiose e fermentacao": "Anaerobiosis and fermentation",
    "Carbono central": "Central carbon metabolism",
    "Degradacao de substrato complexo": "Complex substrate degradation",
    "Nitrogenio e enxofre": "Nitrogen and sulfur",
    "Regulacao e estresse": "Regulation and stress",
    "Motilidade, adesao e quimiotaxia": "Motility, adhesion and chemotaxis",
}
# palavras que denunciam portugues restante; nomes do KEGG trazem ';' ou '[EC:'
SOBROU = re.compile(r"[\u00e3\u00f5\u00e7\u00e2\u00ea\u00f4\u00e1\u00e9\u00ed\u00f3\u00fa]|"
                    r"\b(nao|nenhum|todos|fora|dentro|igual|muda|inverte|classe|"
                    r"grande|pequeno|ramo|expansao|contracao|familia|familias|"
                    r"tamanho|genoma|oxigenio|nitrogenio|enxofre|carbono|"
                    r"regulacao|motilidade|degradacao|anaerobiose)\b", re.I)
KEGGISH = re.compile(r";|\[EC:")


def fim(msg=""):
    if msg:
        print(msg)
    print("=== 37_suplementar_xlsx.py terminou ===")
    sys.exit(0)


def carrega_mapa(cam):
    """Importa MAPA do 36 sem executar o main dele."""
    if not os.path.exists(cam):
        return None
    spec = importlib.util.spec_from_file_location("_s36", cam)
    mod = importlib.util.module_from_spec(spec)
    guarda = sys.argv
    sys.argv = ["36_suplementar.py"]
    try:
        spec.loader.exec_module(mod)
    except SystemExit:
        pass
    finally:
        sys.argv = guarda
    return getattr(mod, "MAPA", None)


def nome_aba(n, base):
    """Excel: no maximo 31 caracteres e sem [ ] : * ? / \\ ."""
    b = re.sub(r"[\[\]:*?/\\]", "_", base)
    b = re.sub(r"^(Table_S\d+_)", "", b)
    pref = "S%02d_" % n
    return (pref + b)[:31].rstrip("_")


def main():
    argv = sys.argv[1:]

    def opt(k, p):
        if k in argv:
            i = argv.index(k)
            if len(argv) > i + 1:
                v = argv[i + 1]
                del argv[i:i + 2]
                return v
        return p

    MAPA_CAM = os.path.expanduser(opt("--mapa", "scripts/36_suplementar.py"))
    args = [a for a in argv if not a.startswith("--")]
    if len(args) < 2:
        sys.exit(__doc__)
    origem, saida = os.path.expanduser(args[0]), os.path.expanduser(args[1])

    MAPA = carrega_mapa(MAPA_CAM)
    if not MAPA:
        fim("!! nao consegui ler o MAPA de %s" % MAPA_CAM)
    print(">> mapa com %d tabelas, de %s" % (len(MAPA), os.path.basename(MAPA_CAM)))

    ARIAL = "Arial"
    wb = openpyxl.Workbook()
    idx = wb.active
    idx.title = "Index"
    cab = ["Table", "Theme", "Sheet", "Rows", "Columns", "Source file", "Caption"]
    idx.append(cab)
    plano, n, ausentes = [], 0, []
    trocas, restos = {}, {}
    for nome, tema, leg in MAPA:
        cam = os.path.join(origem, nome)
        if not os.path.exists(cam):
            ausentes.append(nome)
            continue
        n += 1
        aba = nome_aba(n, os.path.splitext(nome)[0])
        b = open(cam, encoding="utf-8", errors="replace").read().splitlines()
        if not b:
            ausentes.append(nome + " (vazio)")
            n -= 1
            continue
        sep = "\t" if "\t" in b[0] else ","
        linhas = list(csv.reader(b, delimiter=sep))
        ws = wb.create_sheet(aba)
        for r in linhas:
            nova = []
            for v in r:
                t = (v or "").strip()
                if t in TRADUZ:
                    trocas[t] = trocas.get(t, 0) + 1
                    nova.append(TRADUZ[t])
                else:
                    if t and len(t) <= 60 and not KEGGISH.search(t) \
                            and SOBROU.search(t):
                        restos.setdefault(t, set()).add(aba)
                    nova.append(v)
            ws.append(nova)
        # numeros como numeros, nao texto
        for row in ws.iter_rows(min_row=2):
            for c in row:
                if isinstance(c.value, str):
                    t = c.value.strip()
                    if re.fullmatch(r"[+-]?\d+", t):
                        c.value = int(t)
                    elif re.fullmatch(r"[+-]?(\d+\.?\d*|\.\d+)([eE][+-]?\d+)?", t):
                        c.value = float(t)
        for c in ws[1]:
            c.font = Font(name=ARIAL, bold=True)
            c.fill = PatternFill("solid", fgColor="DDDDDD")
            c.alignment = Alignment(vertical="center", wrap_text=True)
        for row in ws.iter_rows(min_row=2):
            for c in row:
                c.font = Font(name=ARIAL)
        ws.freeze_panes = "A2"
        for j, col in enumerate(zip(*linhas[:200]), start=1):
            larg = max(len(str(x)) for x in col) + 2
            ws.column_dimensions[get_column_letter(j)].width = min(44, max(9, larg))
        idx.append(["S%d" % n, tema, aba, len(linhas) - 1,
                    len(linhas[0]) if linhas else 0, nome, leg])
        plano.append((n, aba, len(linhas) - 1))
        print("   S%-3d %-31s %6d linhas" % (n, aba, len(linhas) - 1))

    if trocas:
        print("\n   %d rotulos traduzidos, %d ocorrencias:"
              % (len(trocas), sum(trocas.values())))
        for k in sorted(trocas):
            print("      %-44s -> %s" % (k[:44], TRADUZ[k]))
    if restos:
        print("\n   !! %d strings possivelmente em portugues NAO traduzidas:"
              % len(restos))
        for k in sorted(restos):
            print("      %-50s  %s" % (k[:50], ", ".join(sorted(restos[k]))[:40]))
        print("      Acrescente-as a TRADUZ e rode de novo.")
    else:
        print("\n   nenhuma string em portugues restante")
    if ausentes:
        print("\n   %d do mapa nao estavam na pasta: %s"
              % (len(ausentes), ", ".join(ausentes)))
    if not plano:
        fim("!! nenhuma tabela encontrada em %s" % origem)

    for c in idx[1]:
        c.font = Font(name=ARIAL, bold=True)
        c.fill = PatternFill("solid", fgColor="DDDDDD")
        c.alignment = Alignment(vertical="center")
    for row in idx.iter_rows(min_row=2):
        for c in row:
            c.font = Font(name=ARIAL)
            c.alignment = Alignment(vertical="top", wrap_text=True)
    for col, larg in zip("ABCDEFG", (8, 22, 31, 8, 9, 38, 86)):
        idx.column_dimensions[col].width = larg
    idx.freeze_panes = "A2"
    idx.auto_filter.ref = "A1:G%d" % (len(plano) + 1)

    os.makedirs(os.path.dirname(saida) or ".", exist_ok=True)
    wb.save(saida)
    print("\n>> escrito %s" % saida)
    print("   %d abas de dados mais o indice, %d linhas no total, %.1f MB"
          % (len(plano), sum(p[2] for p in plano),
             os.path.getsize(saida) / 1e6))
    fim()


if __name__ == "__main__":
    main()
