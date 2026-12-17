#!/usr/bin/env bash
# 38_gera_figuras.sh -- regenera todas as figuras nas duas pastas
#
# Os scripts nao tem convencao unica: uns recebem o caminho do PDF, outros um
# prefixo e acrescentam o proprio sufixo. Este executor trata as duas e
# renomeia tudo para o nome final da figura.
#
# Cada figura e verificada ANTES de rodar: se faltar entrada, ela e reportada
# como FALTA e as outras seguem. Nada falha em silencio.
#
# Uso:  bash scripts/38_gera_figuras.sh [--so-principais | --so-suplementar]

set -u
cd "${XENOBIALES_DIR:-$PWD}" || exit 1
BRU="${BRUTICOLA_DIR:-../Bruticola}"

# ---------------------------------------------------------------- caminhos
ARVORE="$BRU/arvore/iqtree_xeno.treefile"
HABITAT="$BRU/tamanho_iqtree_tips.tsv"
TAB=tabelas
SCR=scripts
MAIN=figuras_principais
SUPP=figuras_suplementar

SO="${1:-}"
mkdir -p "$MAIN" "$SUPP" .fig_tmp
OK=(); FALTA=(); ERRO=()

checa() {  # checa <rotulo> <arquivo...>
  local rot="$1"; shift
  local f
  for f in "$@"; do
    if [ ! -e "$f" ]; then
      FALTA+=("$rot: nao achei $(basename "$f")")
      return 1
    fi
  done
  return 0
}

roda() {  # roda <rotulo> <destino.pdf> <comando...>
  local rot="$1" dest="$2"; shift 2
  if "$@" > ".fig_tmp/$rot.log" 2>&1; then
    OK+=("$rot -> $dest")
  else
    ERRO+=("$rot (veja .fig_tmp/$rot.log)")
  fi
}

mover() {  # mover <rotulo> <gerado> <destino>
  if [ -e "$2" ]; then mv -f "$2" "$3"; else
    ERRO+=("$1: o script terminou mas nao gerou $(basename "$2")"); fi
}

echo "=============== FIGURAS PRINCIPAIS ==============="
if [ "$SO" != "--so-suplementar" ]; then

  if checa "Fig 1" "$SCR/fig1_tree.py" "$ARVORE" "$TAB/phylum_phylum.tsv" "$HABITAT"; then
    roda "fig1" "$MAIN/Figure_1_tree.pdf" \
      python3 "$SCR/fig1_tree.py" "$ARVORE" "$TAB/phylum_phylum.tsv" "$HABITAT" \
              "$MAIN/Figure_1_tree.pdf"
  fi

  if checa "Fig 2" "$SCR/fig2_annotatable.py" "$TAB/phylum_phylum.tsv" \
           "$TAB/phylum_contrasts.tsv" "$TAB/dark_dark_reality.tsv"; then
    roda "fig2" "$MAIN/Figure_2_annotation_layers.pdf" \
      python3 "$SCR/fig2_annotatable.py" "$TAB/phylum_phylum.tsv" \
              "$TAB/phylum_contrasts.tsv" "$TAB/dark_dark_reality.tsv" \
              "$MAIN/Figure_2_annotation_layers.pdf"
  fi

  if checa "Fig 3" "$SCR/32_fig3_pic.py" "$TAB/pic_pic_categories.tsv"; then
    roda "fig3" "$MAIN/Figure_3_category_scaling.pdf" \
      python3 "$SCR/32_fig3_pic.py" "$TAB/pic_pic_categories.tsv" ".fig_tmp/f3" \
              --proporcional 0.54,0.62
    mover "fig3" ".fig_tmp/f3_fig3_pic.pdf" "$MAIN/Figure_3_category_scaling.pdf"
  fi

  if checa "Fig 4" "$SCR/29_fig4_regulacao.py" \
           "$TAB/classe_reg_classe_familias.tsv" \
           "$TAB/clado_clado_sinalizacao.tsv" "$TAB/ganho_ganho_perda.tsv"; then
    roda "fig4" "$MAIN/Figure_4_regulation.pdf" \
      python3 "$SCR/29_fig4_regulacao.py" ".fig_tmp/f4"
    mover "fig4" ".fig_tmp/f4_fig4_regulacao.pdf" "$MAIN/Figure_4_regulation.pdf"
  fi

  if checa "Fig 5" "$SCR/34_fig5_ripp.py" "$TAB/antismash_regioes_verificadas.tsv"; then
    roda "fig5" "$MAIN/Figure_5_RiPP_scaling.pdf" \
      python3 "$SCR/34_fig5_ripp.py" "$TAB/antismash_regioes_verificadas.tsv" ".fig_tmp/f5"
    mover "fig5" ".fig_tmp/f5_fig5_ripp.pdf" "$MAIN/Figure_5_RiPP_scaling.pdf"
  fi

  # as tabelas de dN/dS ficam na pasta do Bruticola, nao na deste projeto
  DN1="$BRU/dnds_classes_pares.tsv"
  DN2="$BRU/dnds_largura_pares.tsv"
  [ -e "$DN1" ] || DN1=$(ls "$TAB"/*dnds*classes*pares*.tsv 2>/dev/null | head -1)
  [ -e "$DN2" ] || DN2=$(ls "$TAB"/*dnds*largura*pares*.tsv 2>/dev/null | head -1)
  if checa "Fig 6" "$SCR/fig5_dnds.py" "${DN1:-/nao/existe}" "${DN2:-/nao/existe}"; then
    roda "fig6" "$MAIN/Figure_6_dNdS.pdf" \
      python3 "$SCR/fig5_dnds.py" "$DN1" "$DN2" "$MAIN/Figure_6_dNdS.pdf"
  fi
fi

echo
echo "=============== FIGURAS SUPLEMENTARES ==============="
if [ "$SO" != "--so-principais" ]; then

  if checa "Fig S1" "$SCR/fig3_exponents.py" "$TAB/scaling_exponents.tsv"; then
    roda "figS1" "$SUPP/Figure_S1_category_scaling_OLS.pdf" \
      python3 "$SCR/fig3_exponents.py" "$TAB/scaling_exponents.tsv" \
              "$SUPP/Figure_S1_category_scaling_OLS.pdf" --ref 0.54,0.62
  fi

  if checa "Fig S2" "$SCR/32_fig3_pic.py" "$TAB/pic_total_pic_categories.tsv"; then
    roda "figS2" "$SUPP/Figure_S2_category_scaling_annotated.pdf" \
      python3 "$SCR/32_fig3_pic.py" "$TAB/pic_total_pic_categories.tsv" \
              ".fig_tmp/s2" --proporcional 1
    mover "figS2" ".fig_tmp/s2_fig3_pic.pdf" \
          "$SUPP/Figure_S2_category_scaling_annotated.pdf"
  fi

  if checa "Fig S3" "$SCR/33_fig5_escuros.py" "$TAB/vizfinal_vizinhanca.tsv" \
           "$TAB/vizfinal_flancos.tsv"; then
    roda "figS3" "$SUPP/Figure_S3_dark_gene_architecture.pdf" \
      python3 "$SCR/33_fig5_escuros.py" "$TAB/vizfinal" ".fig_tmp/s3"
    mover "figS3" ".fig_tmp/s3_fig5_escuros.pdf" \
          "$SUPP/Figure_S3_dark_gene_architecture.pdf"
  fi

  DN1="${DN1:-$BRU/dnds_classes_pares.tsv}"
  DN2="${DN2:-$BRU/dnds_largura_pares.tsv}"
  if checa "Fig S4" "$SCR/fig5_dnds.py" "$DN1" "$DN2"; then
    roda "figS4" "$SUPP/Figure_S4_dNdS_unfiltered.pdf" \
      python3 "$SCR/fig5_dnds.py" "$DN1" "$DN2" \
              "$SUPP/Figure_S4_dNdS_unfiltered.pdf" --min-ds 0
  fi
fi

echo
echo "=============== RESUMO ==============="
printf '%s\n' "${OK[@]:-}"   | sed '/^$/d;s/^/  OK    /'
printf '%s\n' "${FALTA[@]:-}" | sed '/^$/d;s/^/  FALTA /'
printf '%s\n' "${ERRO[@]:-}"  | sed '/^$/d;s/^/  ERRO  /'
echo
for d in "$MAIN" "$SUPP"; do
  echo "-- $d"
  ls -1 "$d"/*.pdf 2>/dev/null | while read -r f; do
    printf '   %-46s %6s KB\n' "$(basename "$f")" \
      "$(( $(stat -c%s "$f") / 1024 ))"
  done || echo "   (vazia)"
done
echo
echo "=== 38_gera_figuras.sh terminou ==="
