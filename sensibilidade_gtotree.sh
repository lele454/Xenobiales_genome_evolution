#!/usr/bin/env bash
# Sensibilidade a arvore: refaz tudo que usa filogenia com gtotree.tre.
# Os quatro scripts tomam a arvore como SEGUNDO argumento posicional.
set -u
cd "${XENOBIALES_DIR:-$PWD}" || exit 1
BRU="${BRUTICOLA_DIR:-../Bruticola}"
ALT="$BRU/arvore/gtotree.tre"
[ -f "$ALT" ] || ALT="$BRU/gtotree.tre"

echo "=== 0. a arvore alternativa e compativel? ==="
if [ ! -f "$ALT" ]; then
  echo "!! nao achei gtotree.tre; procure com:"
  echo "   find $BRU -name 'gtotree*' "
  exit 1
fi
echo "arquivo: $ALT"
for T in "$BRU/arvore/iqtree_xeno.treefile" "$ALT"; do
  N=$(grep -o "GC[AF]_[0-9]*\.[0-9]*" "$T" | sort -u | wc -l)
  M=$(grep -o "_ORDER_" "$T" | wc -l)
  echo "  $(basename "$T"): $N acessos unicos, $M marcadores _ORDER_"
done
echo "  acessos presentes numa e nao na outra:"
comm -3 <(grep -o "GC[AF]_[0-9]*\.[0-9]*" "$BRU/arvore/iqtree_xeno.treefile" | sort -u) \
        <(grep -o "GC[AF]_[0-9]*\.[0-9]*" "$ALT" | sort -u) | head -20
echo

echo "=== 1. clado de sinalizacao (25) ==="
nice -n 19 ionice -c3 python3 scripts/25_clado_sinalizacao.py \
  tabelas/phylum_phylum.tsv "$ALT" tabelas/gt_clado \
  --familias Response_reg,HisKA,HATPase_c,Hpt,PAS,PAS_3,PAS_4,PAS_8,PAS_9,GAF,GAF_2,GGDEF,cNMP_binding,BTAD \
  2>&1 | tee logs_gt_25.txt | sed -n '/distribuicao de fundo/,$p'
echo

echo "=== 2. ganho e perda (27) ==="
nice -n 19 ionice -c3 python3 scripts/27_ganho_perda.py \
  tabelas/phylum_phylum.tsv "$ALT" tabelas/gt_ganho --verifica \
  --familias Response_reg,HisKA,HATPase_c,Hpt,PAS,PAS_3,PAS_4,PAS_8,PAS_9,GAF,GAF_2,GGDEF,cNMP_binding,BTAD \
  2>&1 | tee logs_gt_27.txt | sed -n '/verificacao/,$p'
echo

echo "=== 3. codon (20) e categorias (15): aponte as mesmas tabelas de antes ==="
ls -1 tabelas/*codon*.tsv tabelas/*categor*.tsv tabelas/*category*.tsv 2>/dev/null
echo "entao rode, trocando so o nome da tabela:"
echo "  python3 scripts/20_pic_codon.py tabelas/<a de codon>.tsv \"\$ALT\" tabelas/gt_codon"
echo "  python3 scripts/15_pic_categories.py tabelas/<a de categorias>.tsv \"\$ALT\" tabelas/gt_cat --x total"
echo
echo "=== sensibilidade_gtotree.sh terminou ==="
