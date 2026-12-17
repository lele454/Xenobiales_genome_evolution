#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""36_suplementar.py -- organiza as tabelas num suplemento numerado

O QUE FAZ. Copia para <saida>/ as tabelas que vao ao suplemento, renomeadas
como Table_S1..Sn, e escreve um indice com a legenda de cada uma. Imprime
TODAS as decisoes, inclusive o motivo de cada descarte.

POR QUE CURAR. A pasta tem varias corridas do mesmo passo. Mandar tudo e pior
que mandar pouco: o revisor abre a versao errada. As finais sao:
  vizinhanca  -> vizfinal_*   (191 genomas, nulo por permutacao, grupos finais)
  classes     -> classe_reg_* (regulacao fundida, n = 30, familias de
                               descoberta excluidas)
As anteriores ficam de fora e o motivo vai impresso.

UM ARQUIVO QUE NAO ESTEJA NO MAPA NAO E IGNORADO EM SILENCIO: sai listado como
'nao classificado, decida'. Edite MAPA e DESCARTE para mudar qualquer decisao.

Uso:
    python3 36_suplementar.py <pasta das tabelas> <pasta de saida>
            [--copiar | --listar]

--listar (padrao) so mostra o plano. --copiar escreve de fato.
"""

import csv
import os
import shutil
import sys

# nome do arquivo -> (tema, legenda em ingles)
MAPA = [
 ("phylum_phylum.tsv", "Genomes",
  "Genome set with assembly statistics, completeness, contamination and "
  "taxonomy, as retrieved."),
 ("genus_overview.tsv", "Genomes",
  "Summary by genus: number of genomes, size range and habitat composition."),

 ("category_by_genome.tsv", "Functional scaling",
  "Distinct KOs and copy numbers per KEGG category, per genome."),
 ("category_scaling.tsv", "Functional scaling",
  "Ordinary least squares scaling exponent per KEGG category, by branch."),
 ("scaling_exponents.tsv", "Functional scaling",
  "Scaling exponents with both denominators, genome size and annotated "
  "repertoire."),
 ("pic_pic_categories.tsv", "Functional scaling",
  "Phylogenetically independent contrasts per KEGG category, genome size as "
  "denominator. Source of Figure 3."),
 ("pic_total_pic_categories.tsv", "Functional scaling",
  "The same, with annotated repertoire as denominator."),
 ("pic_cepas_pic_categories.tsv", "Functional scaling",
  "Sensitivity: the same contrasts without reducing to one genome per species."),
 ("pic_pic.tsv", "Functional scaling",
  "Contrast values used in the regressions."),
 ("pic_pic_rooted.tsv", "Functional scaling",
  "Contrasts after rerooting at the order stem."),
 ("phylum_contrasts.tsv", "Functional scaling",
  "Contrasts computed across the phylum, used as context in Figure 2d."),

 ("clado_fundo_pfam.tsv", "Pfam families",
  "Scaling exponent and phylogenetically corrected exponent for every Pfam "
  "family that varies in copy number. Background distribution of Figure 4a."),
 ("classe_reg_classe_familias.tsv", "Pfam families",
  "Functional class assigned to each Pfam family, with its HMM description "
  "and exponents."),
 ("classe_reg_classe_pfam.tsv", "Pfam families",
  "Scaling by functional class, both against all other families and against "
  "characterized families only."),
 ("clado_clado_sinalizacao.tsv", "Pfam families",
  "The fourteen signalling families: exponents, percentiles, within-branch "
  "rank correlations, presence and Fisher tests."),
 ("ganho_ganho_perda.tsv", "Pfam families",
  "Ancestral state reconstruction: share of change on the trunk branch, "
  "within-clade share and reconstructed jump, per family."),

 ("vizfinal_vizinhanca.tsv", "Unannotated genes",
  "Per genome: unannotated gene counts, observed and expected runs under the "
  "permutation null, z, islands and island content."),
 ("vizfinal_flancos.tsv", "Unannotated genes",
  "Enrichment of each KO flanking an unannotated island, against the "
  "permutation null."),
 ("vizfinal_flancos_grupos.tsv", "Unannotated genes",
  "The same enrichment computed separately for expanded and reduced genomes."),
 ("vizfinal_ilhas.tsv", "Unannotated genes",
  "Every unannotated island with its contig, size and flanking KOs."),
 ("dark_dark_reality.tsv", "Unannotated genes",
  "Evidence that unannotated genes are real coding sequences."),
 ("dark_dark_runs.tsv", "Unannotated genes",
  "Run-length statistics of unannotated genes."),
 ("dark_dark_signal.tsv", "Unannotated genes",
  "Coding signal of unannotated genes against annotated ones."),
 ("dark_dark_breadth.tsv", "Unannotated genes",
  "Taxonomic breadth of unannotated gene clusters."),
 ("pfam_pfam_layers.tsv", "Unannotated genes",
  "The three annotation layers per genome: with a KO, Pfam only, neither."),
 ("loc_localizacao.tsv", "Unannotated genes",
  "Predicted cellular localisation of unannotated proteins, by length band."),
 ("mge_mge.tsv", "Unannotated genes",
  "Mobile element census per genome."),
 ("mge_adjacency.tsv", "Unannotated genes",
  "Adjacency between unannotated genes and mobile element genes."),
 ("ice_ice.tsv", "Unannotated genes",
  "Integrative and conjugative element regions detected per genome."),

 ("mod_modules.tsv", "Metabolism",
  "KEGG module completeness per genome."),
 ("loss_pathways.tsv", "Metabolism",
  "Pathway presence and loss across the order."),
 ("mark_markers.tsv", "Metabolism",
  "Marker KO prevalence by group."),
 ("perfil_marcadores.tsv", "Metabolism",
  "Curated physiological markers with KEGG names and prevalence per group."),
 ("perfil_exclusivos.tsv", "Metabolism",
  "KOs present in one group and absent in the other, uncurated scan."),
 ("perfil_classes.tsv", "Metabolism",
  "Acquisition capacity by functional class, per thousand genes."),
 ("denom_classes_por_mb.tsv", "Metabolism",
  "The same classes with both denominators, per thousand genes and per Mb, "
  "with the verdict for each."),

 ("codon_codon.tsv", "Codon usage",
  "Effective number of codons per gene set and per genome."),
 ("piccodon_pic_codon.tsv", "Codon usage",
  "Phylogenetically independent contrasts for the codon bias difference."),

 ("antismash_regioes_verificadas.tsv", "Biosynthetic clusters",
  "Every biosynthetic region with coordinates, products and RiPP "
  "classification, read from the antiSMASH output files."),
 ("cruza_camadas.tsv", "Biosynthetic clusters",
  "Annotation layers inside and outside biosynthetic regions."),
 ("cruza_ilhas_regioes.tsv", "Biosynthetic clusters",
  "Unannotated islands inside biosynthetic regions, against the expectation "
  "from gene counts."),

 ("gt_clado_fundo_pfam.tsv", "Tree sensitivity",
  "Background Pfam exponents recomputed on the alternative tree."),
 ("gt_clado_clado_sinalizacao.tsv", "Tree sensitivity",
  "The fourteen signalling families on the alternative tree."),
 ("gt_ganho_ganho_perda.tsv", "Tree sensitivity",
  "Ancestral state reconstruction on the alternative tree."),
 ("frag_fragmentacao.tsv", "Assembly quality",
  "Assembly fragmentation diagnostics: proteins per Mb, median protein "
  "length and regulatory density against contig number."),
]

DESCARTE = {
 "viz_vizinhanca.tsv": "corrida inicial, 196 genomas, sem filtro de contig e sem nulo por permutacao",
 "viz_flancos.tsv": "idem; o cabecalho nao traz o nulo por permutacao",
 "viz_ilhas.tsv": "idem",
 "viz30_vizinhanca.tsv": "mesma corrida que vizfinal, prefixo antigo",
 "viz30_flancos.tsv": "mesma corrida que vizfinal, prefixo antigo",
 "viz30_ilhas.tsv": "identico a vizfinal_ilhas.tsv",
 "viz30_flancos_grupos.tsv": "divisao de grupos anterior a --corte-mb 5,7",
 "vizgen_vizinhanca.tsv": "mesma corrida que vizfinal, prefixo antigo",
 "vizgen_flancos.tsv": "mesma corrida que vizfinal, prefixo antigo",
 "vizgen_ilhas.tsv": "identico a vizfinal_ilhas.tsv",
 "classe_classe_pfam.tsv": "sem excluir as familias de descoberta: o teste e circular",
 "classe_classe_familias.tsv": "idem",
 "classe_limpa_classe_pfam.tsv": "coluna PIC com n=5 em sinalizacao, sem poder",
 "classe_limpa_classe_familias.tsv": "idem",
 "classe_exp_classe_pfam.tsv": "superado por classe_reg, que funde as duas classes de regulacao",
 "classe_exp_classe_familias.tsv": "idem",
 "escala_escala_pfam.tsv": "nulo de 1 errado para familias do nucleo; a metade sublinear e artefato do piso de copia unica",
 "escala_eng_escala_pfam.tsv": "13 genomas em 0,29 decadas com x bimodal: expoentes de alavancagem",
 "regioes_antismash.tsv": "transcricao manual das capturas, substituida pela leitura dos arquivos",
 "lista_engineered.txt": "lista de trabalho, nao e resultado",
 "T_tabela1_genomes.tsv": "e a Tabela 1 do corpo do texto",
 "T_tabela2_classes.tsv": "e a Tabela 2 do corpo do texto",
 "T_tabela3_bgc.tsv": "e a Tabela 3 do corpo do texto",
}


def fim(msg=""):
    if msg:
        print(msg)
    print("=== 36_suplementar.py terminou ===")
    sys.exit(0)


def main():
    argv = sys.argv[1:]
    COPIAR = "--copiar" in argv
    argv = [a for a in argv if not a.startswith("--")]
    if len(argv) < 2:
        sys.exit(__doc__)
    origem, saida = os.path.expanduser(argv[0]), os.path.expanduser(argv[1])
    if not os.path.isdir(origem):
        fim("!! %s nao e uma pasta" % origem)

    tem = {f for f in os.listdir(origem)
           if os.path.isfile(os.path.join(origem, f))}
    no_mapa = {m[0] for m in MAPA}
    conhecidos = no_mapa | set(DESCARTE)

    faltam = [m for m in MAPA if m[0] not in tem]
    usar = [m for m in MAPA if m[0] in tem]
    descartados = [f for f in sorted(tem) if f in DESCARTE]
    orfaos = sorted(tem - conhecidos)

    print(">> %d arquivos na pasta" % len(tem))
    print("   %d vao ao suplemento, %d descartados, %d nao classificados"
          % (len(usar), len(descartados), len(orfaos)))
    if faltam:
        print("\n-- no mapa mas AUSENTES da pasta --")
        for m in faltam:
            print("   %s" % m[0])

    print("\n-- descartados, com o motivo --")
    for f in descartados:
        print("   %-34s %s" % (f, DESCARTE[f]))

    if orfaos:
        print("\n-- NAO CLASSIFICADOS: decida antes de submeter --")
        for f in orfaos:
            print("   %s" % f)

    # numeracao por tema, na ordem em que os temas aparecem no MAPA
    temas, ordem_t = {}, []
    for nome, tema, leg in usar:
        if tema not in temas:
            temas[tema] = []
            ordem_t.append(tema)
        temas[tema].append((nome, leg))

    plano, n = [], 0
    for tema in ordem_t:
        for nome, leg in temas[tema]:
            n += 1
            base = os.path.splitext(nome)[0]
            novo = "Table_S%02d_%s.tsv" % (n, base)
            plano.append({"S": "S%d" % n, "Theme": tema, "File": novo,
                          "Source": nome, "Caption": leg,
                          "KB": "%.1f" % (os.path.getsize(
                              os.path.join(origem, nome)) / 1024.0)})

    print("\n-- plano do suplemento --")
    tema_atual = None
    for L in plano:
        if L["Theme"] != tema_atual:
            tema_atual = L["Theme"]
            print("\n   %s" % tema_atual.upper())
        print("   %-5s %-46s %8s KB" % (L["S"], L["File"][:46], L["KB"]))

    if not COPIAR:
        print("\n   (isto e so o plano; rode de novo com --copiar para escrever)")
        fim()

    os.makedirs(saida, exist_ok=True)
    for L in plano:
        shutil.copy2(os.path.join(origem, L["Source"]),
                     os.path.join(saida, L["File"]))
    idx = os.path.join(saida, "Supplementary_tables_index.tsv")
    with open(idx, "w", newline="", encoding="utf-8") as out:
        w = csv.DictWriter(out, fieldnames=["S", "Theme", "File", "Source",
                                            "KB", "Caption"], delimiter="\t",
                           lineterminator="\n")
        w.writeheader()
        for L in plano:
            w.writerow({k: L[k] for k in
                        ("S", "Theme", "File", "Source", "KB", "Caption")})
    md = os.path.join(saida, "Supplementary_tables.md")
    with open(md, "w", encoding="utf-8") as out:
        out.write("# Supplementary tables\n\n")
        tema_atual = None
        for L in plano:
            if L["Theme"] != tema_atual:
                tema_atual = L["Theme"]
                out.write("\n## %s\n\n" % tema_atual)
            out.write("**Table %s.** %s  \n`%s`\n\n" % (L["S"], L["Caption"],
                                                        L["File"]))
    tot = sum(float(L["KB"]) for L in plano)
    print("\n>> %d tabelas copiadas para %s (%.1f MB)" % (len(plano), saida,
                                                          tot / 1024.0))
    print("   indice em %s" % os.path.basename(idx))
    print("   legendas em %s" % os.path.basename(md))
    fim()


if __name__ == "__main__":
    main()
