# CKQN8P · Transcriptômica da resposta à doxorrubicina em H9c2 com silenciamento de *Bclaf1*

Análise de RNA-seq 3′ de cardiomioblastos H9c2 em um desenho fatorial 2 × 2: shRNA controle (shCT) ou contra *Bclaf1* (shBclaf1), sem (CT) ou com doxorrubicina (DOX, 1 µM, 12 h), com 4 réplicas por grupo (16 amostras).

Trabalho final de F590 (IFGW/UNICAMP, 2º semestre de 2026), realizado no Laboratório de Física Biológica e Sinalização Celular (IB/UNICAMP).

- **Autor:** Arthur de Melo Pelozo
- **Orientador:** Prof. Dr. André Alexandre de Thomaz
- **Vídeo de divulgação:** https://youtu.be/j9LCabu6qgM

## Principais resultados

- A DOX altera a expressão de 84–85% dos 12.232 genes testados, e a resposta é majoritariamente compartilhada entre os constructos: 97,7% dos genes que respondem nos dois mudam na mesma direção.
- Sob DOX, células shBclaf1 expressam menos vias de matriz extracelular, adesão (eixo integrina–FAK–RHO) e contração, e mais vias de tradução e respiração mitocondrial. São 125 vias robustas (GSEA + ssGSEA), reunidas em 68 grupos não redundantes.
- A contaminação por *Mycoplasma hyorhinis* aparece apenas nas amostras shCT e é discutida como limitação no artigo.

O artigo está em [`artigo_overleaf/main.tex`](artigo_overleaf/main.tex).

## Estrutura do repositório

```text
analise_Rstudio/            Análise estatística completa (R 4.5.1)
  etapa1.R … etapa10.R      Scripts de cada etapa, executados em ordem
  step2_QC/                 QC, TMM, PCA, correlações, mapeamento
  step3_edgeR/              Expressão diferencial (edgeR QL), 5 contrastes
  step4_Bclaf1_DOX_C5/      Alvo Bclaf1, resposta à DOX (C1 × C4), interação
  step5_vendor_validation/  Comparação com os resultados do fornecedor
  step6_Hallmark_GSEA/      GSEA Hallmark (fgsea)
  step7_Hallmark_decomposition/  Decomposição da interação C5
  step8_Reactome_KEGG/      GSEA Reactome e KEGG MEDICUS
  step9_pathway_activity/   ssGSEA (GSVA) + limma
  step10_final_synthesis/   Vias robustas, redundância, módulos e tabelas finais
  figuras_artigo/           Figuras do artigo (script, PDF e PNG)
  figuras_apresentacao/     Figuras da apresentação
  figuras_video/            Figura do vídeo de divulgação
  planilha_vias_genes/      Planilha de consulta vias × genes (xlsx) e scripts
artigo_overleaf/            Artigo em LaTeX (REVTeX 4.2) e figuras
Raw_Data/                   Relatórios e matriz do fornecedor (FASTQ/BAM não incluídos)
reference/                  Anotação e BED (FASTA e GTF completos não incluídos)
galaxy/, audit/, metadata/  Processamento piloto no Galaxy, auditorias e metadados
config/                     Amostras e contrastes
docs/                       Protocolo, mapa dos dados e README da fase de preparação
archive/local_pipeline/     Pipeline local anterior (arquivado)
```

## Contrastes

| Contraste | Definição | Pergunta |
|---|---|---|
| C1 | shCT·DOX − shCT·CT | Efeito da DOX nas células controle |
| C2 | shBclaf1·CT − shCT·CT | Diferença entre constructos sem DOX |
| C3 | shBclaf1·DOX − shCT·DOX | Diferença entre constructos sob DOX (principal) |
| C4 | shBclaf1·DOX − shBclaf1·CT | Efeito da DOX com *Bclaf1* reduzido |
| C5 | C4 − C1 = C3 − C2 | Interação: a resposta à DOX difere entre os constructos? |

## Métodos, em resumo

1. **Processamento:** fastp, STAR (GRCr8, Ensembl 114 + ERCC), UMI-tools e featureCounts. Uma amostra piloto foi reprocessada no Galaxy e comparada com a matriz do fornecedor (Plasmidsaurus): r = 0,9994.
2. **Expressão diferencial:** edgeR 4.8, com GLM binomial negativo e quase-verossimilhança (`glmQLFit(robust = TRUE)`), normalização TMM, `filterByExpr` (12.232 genes) e FDR de Benjamini–Hochberg < 0,05.
3. **Vias:** MSigDB 2025.1 (Hallmark, Reactome, KEGG MEDICUS; 1.059 vias), GSEA com fgsea e ssGSEA com GSVA + limma. Uma via é robusta quando é significativa nos dois métodos e na mesma direção.
4. **Síntese:** agrupamento hierárquico das vias robustas pelo índice de Jaccard dos genes de *leading edge* (≥ 0,25) e organização em módulos biológicos.

Versões dos pacotes: arquivos `sessionInfo.txt` em cada etapa.

## Como reproduzir

1. Abra `analise_Rstudio/analise_Rstudio.Rproj` no RStudio (R 4.5.1).
2. Execute `etapa1.R` a `etapa10.R`, em ordem. Cada etapa lê os objetos da anterior (`*_state.rds`) e grava seus resultados na pasta `stepN_*`.
3. Figuras: `figuras_artigo/figuras_artigo.R` e `figuras_apresentacao/figuras_apresentacao.R`.
4. Planilha de consulta: `Rscript planilha_vias_genes/exportar_vias_genes.R`, seguido de `python planilha_vias_genes/montar_planilha.py planilha_vias_genes`.

## Dados não incluídos

Os FASTQ (16 arquivos, cerca de 13 GB), os BAM do fornecedor e o genoma de referência completo (FASTA e GTF) excedem o limite do GitHub e ficaram fora do repositório (ver `.gitignore`). Os checksums dos FASTQ estão em `galaxy/input_checksums.tsv`, e as fontes da referência estão descritas em `docs/DATA_MAP.md`. A análise estatística parte da matriz de contagens `analise_Rstudio/CKQN8P-expression-matrix.tsv`, que está incluída.

## Aviso

Dados de pesquisa não publicada do laboratório. Não redistribuir sem autorização dos autores.
