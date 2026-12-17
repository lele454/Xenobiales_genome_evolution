#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""28_le_antismash.py -- le os resultados baixados do antiSMASH, sem transcricao

POR QUE. As contagens de regiao dos nove genomas foram transcritas a mao de
capturas de tela e nunca conferidas. Este script le os arquivos baixados e, se
achar a tabela transcrita, compara linha a linha e aponta cada divergencia.

O QUE ACEITA. Nao sei de antemao o que o download traz, entao descobre: tenta
o JSON do antiSMASH, depois regions.js, depois os .gbk de regiao. Diz qual
usou para cada genoma. O JSON e lido por descoberta de estrutura -- procura
objetos que tenham inicio, fim e produto -- para nao quebrar entre versoes.

Uso:
    python3 28_le_antismash.py <pasta> <prefixo> [--sizes tabelas/phylum_phylum.tsv]
            [--conferir regioes_antismash.tsv] [--listar]

<pasta> e a pasta que contem os downloads; cada genoma pode estar numa
subpasta, num .zip ja extraido, ou solto. --listar so mostra o que achou.
"""

import csv
import io
import json
import os
import re
import sys
import zipfile
from collections import defaultdict

RIPP = re.compile(
    r"ripp|lanthi|lasso|thiopept|^lap$|sacti|linaridin|glycocin|microviridin|"
    r"cyanobactin|bottromycin|proteusin|azol|head_to_tail|ranthipept|epipept|"
    r"spliceotide|crocagin|darobactin|triceptide|guanidinotide|rre|"
    r"thioamitide|lipolanthine|bacteriocin|thiazolylpept", re.I)
ACC = re.compile(r"GC[AF]_\d+\.\d+")
NU = re.compile(r"\d{6,}\.\d+")


def nucleo(x):
    m = ACC.search(x or "")
    if m:
        return m.group(0).split("_", 1)[1]
    m = NU.search(x or "")
    return m.group(0) if m else None


def fim():
    print("=== 28_le_antismash.py terminou ===")
    sys.exit(0)


# ------------------------------------------------- leitura do JSON por descoberta
def acha_regioes(obj, rec=None, achados=None):
    """Percorre o JSON e recolhe todo objeto com inicio, fim e produto."""
    if achados is None:
        achados = []
    if isinstance(obj, dict):
        novo_rec = rec
        for k in ("id", "name", "record_id", "contig"):
            if k in obj and isinstance(obj[k], str) and (
                    "areas" in obj or "features" in obj or "regions" in obj):
                novo_rec = obj[k]
                break
        tem_ini = next((k for k in ("start", "from", "begin") if k in obj), None)
        tem_fim = next((k for k in ("end", "to", "stop") if k in obj), None)
        prod = next((k for k in ("products", "product", "type", "types")
                     if k in obj), None)
        if tem_ini and tem_fim and prod:
            try:
                ini = int(obj[tem_ini])
                f = int(obj[tem_fim])
            except (TypeError, ValueError):
                ini = f = None
            if ini is not None and f > ini:
                p = obj[prod]
                p = [p] if isinstance(p, str) else [str(x) for x in (p or [])]
                achados.append({"rec": novo_rec or "?", "ini": ini, "fim": f,
                                "prod": p})
        for v in obj.values():
            acha_regioes(v, novo_rec, achados)
    elif isinstance(obj, list):
        for v in obj:
            acha_regioes(v, rec, achados)
    return achados


def do_json(cam):
    try:
        with open(cam, encoding="utf-8", errors="replace") as fh:
            d = json.load(fh)
    except (ValueError, OSError):
        return None
    r = acha_regioes(d)
    return r or None


def do_regions_js(cam):
    try:
        txt = open(cam, encoding="utf-8", errors="replace").read()
    except OSError:
        return None
    # 'var recordData = [...];' -> pega o primeiro [ ou { ate o fim
    i = min([j for j in (txt.find("["), txt.find("{")) if j >= 0] or [-1])
    if i < 0:
        return None
    txt = txt[i:].rstrip().rstrip(";")
    try:
        d = json.loads(txt)
    except ValueError:
        return None
    r = acha_regioes(d)
    return r or None


def do_gbks(cams):
    """Le os .gbk de regiao: contig do LOCUS/DEFINITION, produto de /product."""
    out = []
    for cam in cams:
        rec = os.path.basename(cam).split(".region")[0]
        ini = f = None
        prods = []
        try:
            txt = open(cam, encoding="utf-8", errors="replace").read()
        except OSError:
            continue
        m = re.search(r"/region_number=\"?(\d+)", txt)
        for mm in re.finditer(r"/product=\"([^\"]+)\"", txt):
            prods.append(mm.group(1))
        # coordenadas da regiao no genoma original
        mm = re.search(r"/(?:region_)?(?:start|orig_start)=\"?(\d+)", txt)
        if mm:
            ini = int(mm.group(1))
        mm = re.search(r"/(?:region_)?(?:end|orig_end)=\"?(\d+)", txt)
        if mm:
            f = int(mm.group(1))
        if ini is None or f is None:
            mm = re.search(r"^\s*region\s+(\d+)\.\.(\d+)", txt, re.M)
            if mm:
                ini, f = int(mm.group(1)), int(mm.group(2))
        if ini is None or f is None:
            mm = re.search(r"^LOCUS\s+\S+\s+(\d+) bp", txt, re.M)
            if mm:
                ini, f = 1, int(mm.group(1))
        if ini is not None and f is not None and f > ini:
            out.append({"rec": rec, "ini": ini, "fim": f,
                        "prod": prods or ["?"], "n": m.group(1) if m else None})
    return out or None


# ------------------------------------------------------ descoberta dos genomas
def acha_fontes(raiz):
    """Devolve {chave_do_genoma: {'tipo':..., 'cam':...}} varrendo a pasta."""
    fontes = {}
    for dirpath, dirnames, filenames in os.walk(raiz):
        jsons = [f for f in filenames if f.endswith(".json")]
        jsv = [f for f in filenames if f == "regions.js"]
        gbks = sorted(f for f in filenames if re.search(r"\.region\d+\.gbk$", f))
        zips = [f for f in filenames if f.endswith(".zip")]
        alvos = jsons + jsv + gbks + zips
        if not alvos:
            continue
        k = nucleo(dirpath) or nucleo(" ".join(alvos))
        if not k:
            continue
        if k in fontes:
            continue
        if jsons:
            jsons.sort(key=lambda f: -os.path.getsize(os.path.join(dirpath, f)))
            fontes[k] = {"tipo": "json", "cam": os.path.join(dirpath, jsons[0]),
                         "pasta": dirpath}
        elif jsv:
            fontes[k] = {"tipo": "regions.js",
                         "cam": os.path.join(dirpath, "regions.js"), "pasta": dirpath}
        elif gbks:
            fontes[k] = {"tipo": "gbk", "cam": [os.path.join(dirpath, f) for f in gbks],
                         "pasta": dirpath}
        else:
            fontes[k] = {"tipo": "zip", "cam": os.path.join(dirpath, zips[0]),
                         "pasta": dirpath}
    return fontes


def do_zip(cam):
    """Le o .zip sem extrair: procura json, depois regions.js."""
    try:
        z = zipfile.ZipFile(cam)
    except (OSError, zipfile.BadZipFile):
        return None
    nomes = z.namelist()
    alvos = [n for n in nomes if n.endswith(".json")]
    alvos.sort(key=lambda n: -z.getinfo(n).file_size)
    for n in alvos + [n for n in nomes if n.endswith("regions.js")]:
        try:
            txt = z.read(n).decode("utf-8", "replace")
        except (OSError, KeyError):
            continue
        i = min([j for j in (txt.find("["), txt.find("{")) if j >= 0] or [-1])
        if i < 0:
            continue
        try:
            d = json.loads(txt[i:].rstrip().rstrip(";"))
        except ValueError:
            continue
        r = acha_regioes(d)
        if r:
            return r
    return None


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

    TAB = os.path.expanduser(opt("--sizes", "tabelas/phylum_phylum.tsv"))
    CONF = os.path.expanduser(opt("--conferir", "regioes_antismash.tsv"))
    LISTAR = "--listar" in argv
    argv = [a for a in argv if not a.startswith("--")]
    if len(argv) < 2:
        sys.exit(__doc__)
    raiz, prefixo = os.path.expanduser(argv[0]), argv[1]

    fontes = acha_fontes(raiz)
    if not fontes:
        print("!! nao achei nenhum resultado em %s" % raiz)
        print("   procurei por *.json, regions.js, *.region*.gbk e *.zip")
        print("   veja o que ha com:  find %s -maxdepth 3 | head -40" % raiz)
        fim()
    print(">> %d genomas encontrados" % len(fontes))
    for k in sorted(fontes):
        print("   %-16s %-10s %s" % (k, fontes[k]["tipo"],
                                     os.path.basename(fontes[k]["pasta"])[:44]))
    if LISTAR:
        fim()

    # tamanhos
    tam = {}
    if os.path.exists(TAB):
        b = open(TAB, encoding="utf-8", errors="replace").read()
        sep = "\t" if "\t" in b.splitlines()[0] else ","
        for L in csv.DictReader(io.StringIO(b), delimiter=sep):
            def c(a):
                for kk, vv in L.items():
                    if kk and kk.strip().lower() == a:
                        return (vv or "").strip()
                return ""
            k = nucleo(c("accession"))
            try:
                mb = float(c("mb"))
            except ValueError:
                continue
            if k and mb > 0:
                tam[k] = mb

    leitores = {"json": do_json, "regions.js": do_regions_js, "gbk": do_gbks,
                "zip": do_zip}
    dados = {}
    for k in sorted(fontes):
        r = leitores[fontes[k]["tipo"]](fontes[k]["cam"])
        if not r:
            print("   !! %s: nao consegui ler (%s)" % (k, fontes[k]["tipo"]))
            continue
        # remove duplicatas exatas, que a descoberta pode gerar
        vistos = set()
        limpo = []
        for x in r:
            ch = (x["rec"], x["ini"], x["fim"])
            if ch in vistos:
                continue
            vistos.add(ch)
            limpo.append(x)
        dados[k] = limpo
    if not dados:
        print("!! nenhum genoma pode ser lido")
        fim()

    # ------------------------------------------------------------- resumo
    # O comprimento e fim - inicio, que e a convencao do JSON (inicio em 0).
    # Para regiao vinda de .gbk, que e 1-based inclusivo, isso fica 1 pb curto
    # por regiao: 27 pb em 762 kb, irrelevante, mas fica dito.
    print("\n-- por genoma --")
    print("   %-16s %5s %5s %5s %9s %7s %7s"
          % ("genome", "reg", "RiPP", "othr", "total bp", "% gen", "Mb"))
    resumo = {}
    for k in sorted(dados, key=lambda k: -(tam.get(k) or 0)):
        rs = dados[k]
        bp = sum(x["fim"] - x["ini"] for x in rs)
        nr = sum(1 for x in rs if any(RIPP.search(p) for p in x["prod"]))
        mb = tam.get(k)
        pc = 100.0 * bp / (mb * 1e6) if mb else None
        resumo[k] = {"n": len(rs), "ripp": nr, "bp": bp, "mb": mb}
        print("   %-16s %5d %5d %5d %9d %7s %7s"
              % (k, len(rs), nr, len(rs) - nr, bp,
                 "%.2f" % pc if pc is not None else "-",
                 "%.2f" % mb if mb else "-"))
    maus = [k for k in resumo if resumo[k]["mb"] and
            resumo[k]["bp"] > 0.5 * resumo[k]["mb"] * 1e6]
    if maus:
        print("   !! %s: regioes somam mais de metade do genoma; coordenadas"
              % ", ".join(maus))
        print("      provavelmente nao sao do genoma inteiro. Nao use.")

    # ----------------------------------------------------- conferencia
    if os.path.exists(CONF):
        b = open(CONF, encoding="utf-8", errors="replace").read()
        sep = "\t" if "\t" in b.splitlines()[0] else ","
        mao = defaultdict(lambda: {"n": 0, "ripp": 0})
        for L in csv.DictReader(io.StringIO(b), delimiter=sep):
            vals = {(kk or "").strip().lower(): (vv or "").strip()
                    for kk, vv in L.items()}
            kk = None
            for campo in ("accession", "genome", "genoma"):
                if vals.get(campo):
                    kk = nucleo(vals[campo])
                    break
            if not kk:
                kk = nucleo(" ".join(vals.values()))
            if not kk:
                continue
            mao[kk]["n"] += 1
            texto = " ".join(vals.values())
            if RIPP.search(texto):
                mao[kk]["ripp"] += 1
        print("\n-- conferencia contra %s --" % os.path.basename(CONF))
        print("   %-16s %13s %13s %s"
              % ("genome", "regions m/f", "RiPP m/f", "status"))
        div = 0
        for k in sorted(set(mao) | set(resumo)):
            m = mao.get(k, {"n": 0, "ripp": 0})
            f = resumo.get(k)
            if f is None:
                print("   %-16s %13s %13s %s"
                      % (k, "%d/-" % m["n"], "%d/-" % m["ripp"],
                         "so na transcricao"))
                div += 1
                continue
            if k not in mao:
                print("   %-16s %13s %13s %s"
                      % (k, "-/%d" % f["n"], "-/%d" % f["ripp"], "so no arquivo"))
                div += 1
                continue
            ok = (m["n"] == f["n"]) and (m["ripp"] == f["ripp"])
            if not ok:
                div += 1
            print("   %-16s %13s %13s %s"
                  % (k, "%d/%d" % (m["n"], f["n"]),
                     "%d/%d" % (m["ripp"], f["ripp"]),
                     "confere" if ok else "DIVERGE"))
        print("\n   %d genomas divergem (m = a mao, f = do arquivo)." % div)
        if div:
            print("   Onde divergir, o arquivo manda. Refaca a seccao 11 com")
            print("   as contagens novas.")
    else:
        print("\n   (sem %s: nada a conferir)" % CONF)

    # ------------------------------------------------------------ saidas
    arq = "%s_regioes.tsv" % prefixo
    with open(arq, "w", newline="", encoding="utf-8") as out:
        w = csv.writer(out, delimiter="\t")
        w.writerow(["Accession", "Record", "Start", "End", "Length (bp)",
                    "Products", "RiPP"])
        for k in sorted(dados):
            for x in sorted(dados[k], key=lambda x: (x["rec"], x["ini"])):
                w.writerow([k, x["rec"], x["ini"], x["fim"], x["fim"] - x["ini"],
                            ";".join(x["prod"]),
                            "yes" if any(RIPP.search(p) for p in x["prod"]) else "no"])
    arq2 = "%s_resumo.tsv" % prefixo
    with open(arq2, "w", newline="", encoding="utf-8") as out:
        w = csv.writer(out, delimiter="\t")
        w.writerow(["Accession", "Genome size (Mb)", "Regions", "RiPP regions",
                    "Non-RiPP regions", "Total region bp", "Percent of genome"])
        for k in sorted(resumo, key=lambda k: -(resumo[k]["mb"] or 0)):
            r = resumo[k]
            w.writerow([k, "%.2f" % r["mb"] if r["mb"] else "NA", r["n"],
                        r["ripp"], r["n"] - r["ripp"], r["bp"],
                        "%.2f" % (100.0 * r["bp"] / (r["mb"] * 1e6))
                        if r["mb"] else "NA"])
    print("\n>> escrito %s e %s" % (arq, arq2))
    print("   O %s substitui a transcricao manual: alimente o 23 e a analise" % arq2)
    print("   de escala de RiPP com ele.")
    fim()


if __name__ == "__main__":
    main()
