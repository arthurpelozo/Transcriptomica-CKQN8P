# CKQN8P — Protocolo científico e computacional para reconstrução do RNA-seq e análise de resposta a DOX

**Versão do protocolo:** 1.0  
**Data:** 2026-09-01  
**Experimento:** CKQN8P  
**Organismo:** *Rattus norvegicus*  
**Desenho:** 2 × 2, 4 réplicas biológicas por condição, 16 amostras no total  
**Ambiente de execução previsto:** VS Code + terminal Linux/WSL2 + R + auxílio de Codex  
**Objetivo deste documento:** servir simultaneamente como protocolo científico para os pesquisadores e como especificação de implementação para o agente de programação.

---

## 0. Resumo executivo

Este projeto **não utilizará a matriz de expressão ou os resultados de expressão diferencial da Plasmidsaurus como entrada da análise biológica**. A análise principal será reconstruída a partir dos FASTQ brutos.

Os resultados processados fornecidos pela Plasmidsaurus serão usados exclusivamente como **benchmark técnico independente**, para responder à pergunta:

> O nosso processamento dos FASTQ reproduz, com concordância aceitável, as propriedades técnicas e quantitativas esperadas para essas bibliotecas?

O pipeline científico será:

```text
FASTQ bruto
    ↓
inventário + integridade + metadados
    ↓
FastQC / MultiQC
    ↓
fastp
    ↓
STAR
    ↓
UMI deduplication
    ↓
BAM QC
    ↓
featureCounts
    ↓
matriz de contagens construída por nós
    ↓
benchmark técnico contra Plasmidsaurus
    ↓
QC entre amostras + normalização TMM
    ↓
edgeR quasi-likelihood
    ↓
4 contrastes principais + 1 interação
    ↓
análise gene-level
    ↓
GSEA + CAMERA
    ↓
síntese da resposta de pathways a DOX
    ↓
GSVA direcionado para visualização de pathways prioritários
    ↓
interpretação biológica e relatório final
```

Os quatro contrastes solicitados serão preservados, mas a análise incluirá também uma **interação shRNA × DOX**, porque comparar visualmente os dois efeitos de DOX não testa estatisticamente se eles são diferentes.

### Contrastes principais

Por convenção, todos os nomes abaixo indicam explicitamente a direção do efeito. Isso evita a ambiguidade de nomes como `A_vs_B`.

1. **DOX em shCT**

   \[
   C_1 = shCT_{DOX} - shCT_{CT}
   \]

2. **Diferença basal shBclaf1 vs shCT**

   \[
   C_2 = shBclaf1_{CT} - shCT_{CT}
   \]

3. **Diferença shBclaf1 vs shCT sob DOX**

   \[
   C_3 = shBclaf1_{DOX} - shCT_{DOX}
   \]

4. **DOX em shBclaf1**

   \[
   C_4 = shBclaf1_{DOX} - shBclaf1_{CT}
   \]

5. **Interação shRNA × DOX**

   \[
   C_5 =
   (shBclaf1_{DOX}-shBclaf1_{CT})
   -
   (shCT_{DOX}-shCT_{CT})
   \]

O quinto contraste responde diretamente:

> A resposta a DOX é diferente no background shBclaf1 em relação ao shCT?

Ele será tratado como análise inferencial central para qualquer afirmação de que Bclaf1 **modifica** a resposta a DOX.

---

# 1. Questões científicas

## 1.1 Perguntas gene-level

### Q1 — resposta a DOX no controle

Quais genes alteram sua abundância de RNA em resposta a DOX no grupo shCT?

\[
H_0: \mu_{shCT,DOX}=\mu_{shCT,CT}
\]

### Q2 — diferença basal relacionada ao construct/background shBclaf1

Quais genes diferem entre shBclaf1 e shCT na ausência de DOX?

\[
H_0: \mu_{shBclaf1,CT}=\mu_{shCT,CT}
\]

### Q3 — diferença entre shBclaf1 e shCT sob DOX

Quais genes diferem entre os backgrounds quando DOX está presente?

\[
H_0: \mu_{shBclaf1,DOX}=\mu_{shCT,DOX}
\]

### Q4 — resposta a DOX em shBclaf1

Quais genes respondem a DOX no background shBclaf1?

\[
H_0: \mu_{shBclaf1,DOX}=\mu_{shBclaf1,CT}
\]

### Q5 — interação

Quais genes apresentam uma resposta a DOX que depende do background shRNA?

\[
H_0:
(\mu_{shBclaf1,DOX}-\mu_{shBclaf1,CT})
=
(\mu_{shCT,DOX}-\mu_{shCT,CT})
\]

---

## 1.2 Perguntas pathway-level

Para cada uma das perguntas acima, queremos saber não apenas quais genes mudam, mas se existe **alteração coordenada de processos biológicos**.

As perguntas principais serão:

1. Quais pathways são ativadas ou suprimidas por DOX em shCT?
2. Quais pathways diferem basalmente entre shBclaf1 e shCT?
3. Quais pathways diferem entre os backgrounds sob DOX?
4. Quais pathways são ativadas ou suprimidas por DOX em shBclaf1?
5. **Quais pathways apresentam uma resposta a DOX significativamente diferente entre shBclaf1 e shCT?**

A quinta pergunta é a versão funcional da interação.

---

# 2. Pontos que precisam ser confirmados antes de interpretação biológica

O código pode ser executado usando os rótulos experimentais atuais, mas **nenhuma interpretação mecanística final deve ser escrita antes de confirmar os itens abaixo**.

## 2.1 O que exatamente significa “DOX”?

Registrar:

- composto exato;
- concentração;
- duração da exposição;
- veículo;
- objetivo experimental;
- se DOX é doxiciclina usada para indução de um sistema Tet/shRNA ou doxorrubicina, ou outro composto abreviado como DOX.

Isso muda completamente a interpretação científica.

Criar em `metadata/experiment_metadata.yaml`:

```yaml
dox:
  compound: TO_CONFIRM
  concentration: TO_CONFIRM
  unit: TO_CONFIRM
  exposure_time: TO_CONFIRM
  vehicle: TO_CONFIRM
  role_in_experiment: TO_CONFIRM
```

Nenhum script deve tentar inferir isso a partir do nome `DOX`.

---

## 2.2 Confirmar natureza do construct shBclaf1

Registrar:

- sequência/identidade do shRNA;
- vetor;
- sistema de indução, se houver;
- sequência do shCT;
- se o knockdown foi validado por qPCR, western blot ou outro método;
- alvo exato no transcrito de Bclaf1.

Se as sequências dos constructs forem disponibilizadas, elas devem ser mantidas em:

```text
reference/custom_constructs/
    shCT.fasta
    shBclaf1.fasta
    vector_backbone.fasta
```

Isso também permitirá investigar reads não mapeadas.

---

## 2.3 Resolver a anotação de Bclaf1

Na matriz entregue pela plataforma foi observado previamente um problema de nomenclatura envolvendo o locus de interesse.

A validação deve ser feita por:

1. `gene_id` do GTF;
2. coordenadas genômicas;
3. símbolo atual;
4. aliases;
5. sequência/posição alvo do shRNA.

**Não usar apenas o gene symbol como identificador primário.**

O pipeline deverá gerar:

```text
results/annotation/bclaf1_annotation_audit.tsv
```

com:

```text
gene_id
gene_symbol
chromosome
start
end
strand
gene_biotype
aliases
reference_release
target_overlap_status
```

---

# 3. Características técnicas específicas do experimento

O arquivo `CKQN8P-methods.txt` fornecido com o lote registra que a plataforma utilizou:

| Etapa | Ferramenta/versão registrada no lote |
|---|---|
| Raw QC | FastQC 0.12.1 |
| Filtering/trimming | fastp 0.24.0 |
| Alinhamento | STAR 2.7.11 |
| BAM sorting | samtools 1.22.1 |
| UMI deduplication | UMIcollapse 1.1.0 |
| Alignment QC | RSeQC 5.0.4 |
| Alignment QC adicional | Qualimap 2.3 |
| Aggregated QC | MultiQC 1.32 |
| Gene quantification | featureCounts / Subread 2.1.1 |
| DE | edgeR 4.0.16 |
| Vendor enrichment | GSEApy 0.12 |

O lote foi processado como **3′ RNA-seq / 3′ end counting**, single-end e stranded, com UMIs.

Isso tem consequências importantes:

- cobertura é deliberadamente concentrada no extremo 3′ dos transcritos;
- medidas de uniformidade ao longo do corpo do gene não devem ser interpretadas como em RNA-seq full-length;
- alta duplicação pré-UMI pode ser esperada;
- o ensaio é apropriado para **abundância gene-level**;
- o ensaio **não é adequado para inferência robusta de isoformas ou splicing**.

### Limitação científica crítica

BCLAF1 tem funções descritas relacionadas a processamento de RNA/splicing. Este experimento 3′ counting pode mostrar que genes/pathways mudam em abundância, mas:

> **não devemos afirmar a partir destes dados que um evento específico de splicing foi alterado.**

Uma hipótese de splicing exigiria dados apropriados, como RNA-seq full-length com cobertura suficiente, análise de junctions ou validação experimental independente.

---

# 4. Estrutura recomendada do projeto

O repositório deve ser organizado de forma que:

- dados brutos nunca sejam modificados;
- vendor outputs nunca sejam usados acidentalmente como input downstream;
- cada etapa seja reexecutável;
- cada resultado possua provenance.

Estrutura recomendada:

```text
CKQN8P/
├── README.md
├── protocol/
│   └── CKQN8P_RNAseq_analysis_protocol.md
├── config/
│   ├── samples.tsv
│   ├── contrasts.tsv
│   ├── analysis.yaml
│   └── paths.yaml
├── metadata/
│   ├── experiment_metadata.yaml
│   └── sample_manifest_reviewed.tsv
├── data/
│   ├── raw/
│   │   └── fastq/
│   ├── vendor/
│   │   ├── bam/
│   │   ├── counts/
│   │   ├── qc/
│   │   └── methods/
│   └── reference/
│       ├── genome.fa
│       ├── genes.gtf
│       ├── star_index/
│       └── custom_constructs/
├── scripts/
│   ├── 00_inventory.sh
│   ├── 01_reference_audit.sh
│   ├── 02_fastqc_raw.sh
│   ├── 03_fastp.sh
│   ├── 04_star.sh
│   ├── 05_umi_dedup.sh
│   ├── 06_bam_qc.sh
│   ├── 07_featurecounts.sh
│   ├── 08_vendor_benchmark.R
│   ├── 09_sample_qc_edger.R
│   ├── 10_differential_expression.R
│   ├── 11_gene_sets.R
│   ├── 12_gsea.R
│   ├── 13_camera.R
│   ├── 14_pathway_synthesis.R
│   ├── 15_gsva.R
│   └── 16_final_figures.R
├── results/
│   ├── 00_inventory/
│   ├── 01_reference/
│   ├── 02_raw_qc/
│   ├── 03_trimmed/
│   ├── 04_alignment/
│   ├── 05_dedup/
│   ├── 06_bam_qc/
│   ├── 07_counts/
│   ├── 08_vendor_benchmark/
│   ├── 09_sample_qc/
│   ├── 10_edger/
│   ├── 11_gene_sets/
│   ├── 12_gsea/
│   ├── 13_camera/
│   ├── 14_pathway_synthesis/
│   ├── 15_gsva/
│   └── figures/
├── logs/
├── env/
│   ├── environment.yml
│   └── renv.lock
└── provenance/
    ├── software_versions.txt
    ├── checksums.tsv
    ├── sessionInfo.txt
    └── git_commit.txt
```

---

# 5. Regras de implementação para Codex

Estas regras são parte do protocolo científico.

## 5.1 Regras gerais

Codex deverá:

1. **Nunca modificar arquivos em `data/raw/`.**
2. Nunca usar a matriz de expressão da Plasmidsaurus como input para edgeR, GSEA, CAMERA ou GSVA.
3. Usar vendor files apenas em `08_vendor_benchmark`.
4. Não inferir condições experimentais apenas pelo nome dos arquivos durante análise.
5. Ler todas as condições de `config/samples.tsv`.
6. Interromper a execução se houver amostra sem metadata.
7. Salvar stdout/stderr de cada ferramenta em `logs/`.
8. Usar paths relativos ao projeto sempre que possível.
9. Não sobrescrever outputs silenciosamente.
10. Registrar versões de todas as ferramentas.
11. Gerar arquivos tabulares intermediários legíveis, não apenas objetos binários.
12. Fixar seeds em algoritmos estocásticos.
13. Salvar `sessionInfo()` do R.
14. Registrar o commit Git usado para cada análise final.
15. Não excluir amostras automaticamente.
16. Não adicionar covariáveis ao modelo sem justificativa documentada.
17. Não alterar parâmetros após ver significância sem registrar a análise como sensitivity/exploratory.

## 5.2 Scripts shell

Usar:

```bash
set -euo pipefail
```

Cada script deve possuir:

- descrição;
- inputs;
- outputs;
- versões;
- parâmetros;
- checagem de arquivos;
- log.

## 5.3 Scripts R

Todo script deve:

```r
options(stringsAsFactors = FALSE)
set.seed(20260901)
```

e terminar salvando:

```r
writeLines(capture.output(sessionInfo()), "provenance/sessionInfo_<step>.txt")
```

---

# 6. Etapa 0 — inventário e integridade dos dados

## Objetivo

Estabelecer exatamente quais arquivos existem e garantir que todas as 16 amostras estejam representadas corretamente.

## Inputs

- FASTQ brutos;
- BAMs da plataforma;
- outputs processados da plataforma;
- metadata experimental.

## Ações

### 6.1 Listar arquivos

Gerar:

```text
results/00_inventory/file_inventory.tsv
```

Campos:

```text
path
filename
extension
size_bytes
sample_id
file_role
```

### 6.2 Checksums

Calcular SHA-256 de:

- cada FASTQ;
- cada vendor BAM;
- FASTA;
- GTF;
- arquivos centrais de metadata.

Gerar:

```text
provenance/checksums.tsv
```

### 6.3 Verificar compressão e FASTQ

Para cada `.fastq.gz`:

```bash
gzip -t sample.fastq.gz
```

Contar reads:

```bash
zcat sample.fastq.gz | awk 'END {print NR/4}'
```

ou ferramenta equivalente eficiente.

### 6.4 Construir metadata explicitamente

`config/samples.tsv` deverá ter pelo menos:

```text
sample_id
vendor_sample_id
construct
dox
group
replicate
fastq_path
vendor_bam_path
batch
```

Grupos válidos:

```text
shCT_CT
shCT_DOX
shBclaf1_CT
shBclaf1_DOX
```

Esperado:

```text
n = 4 por grupo
N = 16
```

### Gate 0

**PASS somente se:**

- 16 amostras presentes;
- exatamente 4 réplicas por grupo;
- FASTQ de todas as amostras legíveis;
- mapping FASTQ ↔ sample aprovado manualmente;
- nenhum sample ID duplicado;
- metadata experimental revisada por um pesquisador.

---

# 7. Etapa 1 — auditoria forense do pipeline da plataforma

Esta etapa deve ocorrer **antes** de tentar reproduzir o alinhamento.

O `CKQN8P-methods.txt` informa ferramentas e versões, mas não registra tudo que é necessário para uma reprodução exata.

Os desconhecidos principais são:

- genome assembly;
- source/release do GTF;
- parâmetros completos do STAR;
- forma exata de codificação do UMI;
- comando completo do UMIcollapse;
- parâmetros completos do featureCounts.

## 7.1 Inspecionar header dos BAMs da plataforma

Executar:

```bash
samtools view -H vendor_sample.bam > results/01_reference/vendor_bam_header.sam
```

Investigar:

### `@SQ`

Permite observar:

- nomes dos cromossomos;
- comprimentos;
- possivelmente assembly.

Criar tabela:

```text
reference_sequence
length
```

Isso deve ser comparado com possíveis assemblies de *Rattus norvegicus* até identificar a referência correta.

### `@PG`

Frequentemente contém:

- programa;
- versão;
- command line.

Procurar entradas de:

```text
STAR
samtools
UMIcollapse
featureCounts
```

Se a command line estiver presente, preservá-la literalmente em:

```text
results/01_reference/vendor_program_commands.txt
```

---

## 7.2 Inspecionar read names e tags

FASTQ:

```bash
zcat sample.fastq.gz | head -n 12
```

BAM:

```bash
samtools view vendor_sample.bam | head
```

Investigar se o UMI está:

- no QNAME;
- em tag `RX`;
- `UR`;
- `UB`;
- outra tag customizada;
- incorporado à sequência.

### Regra

**Não implementar UMI extraction/deduplication com base em suposição.**

Primeiro documentar exatamente como o UMI é representado.

---

## 7.3 Confirmar referência

Devem ser registrados:

```text
species
assembly
FASTA source
FASTA release
GTF source
GTF release
download date
FASTA SHA256
GTF SHA256
```

Se não for possível reconstruir a referência a partir dos BAMs e arquivos fornecidos, solicitar à Plasmidsaurus:

1. exact rat genome assembly;
2. exact GTF source/release;
3. STAR command;
4. UMI handling/UMIcollapse command;
5. featureCounts command.

### Gate 1

Não iniciar produção do BAM independente enquanto `assembly` e `GTF` estiverem desconhecidos, exceto para testes exploratórios explicitamente marcados.

---

# 8. Etapa 2 — ambiente computacional

## 8.1 Reprodução técnica

Para benchmarking contra a plataforma, usar versões iguais às registradas no lote sempre que viável:

```text
FastQC 0.12.1
fastp 0.24.0
STAR 2.7.11
samtools 1.22.1
UMIcollapse 1.1.0
RSeQC 5.0.4
Qualimap 2.3
MultiQC 1.32
featureCounts/Subread 2.1.1
```

Se uma versão não puder ser instalada:

- documentar versão utilizada;
- não esconder a diferença;
- avaliar se ela explica divergências.

## 8.2 R

Para a análise estatística, usar `renv`.

Pacotes mínimos:

```text
edgeR
limma
fgsea
GSVA
msigdbr
BiocParallel
AnnotationDbi
org.Rn.eg.db
data.table
dplyr
tidyr
ggplot2
pheatmap ou ComplexHeatmap
```

Registrar versões em:

```text
provenance/software_versions.txt
env/renv.lock
```

---

# 9. Etapa 3 — QC dos FASTQ brutos

## Objetivo

Caracterizar os dados antes de qualquer transformação e estabelecer um baseline diretamente comparável ao vendor QC.

## Ferramentas

- FastQC;
- MultiQC.

## Métricas a registrar

Para cada amostra:

- total reads;
- read length;
- per-base quality;
- per-sequence quality;
- GC distribution;
- N content;
- sequence duplication;
- overrepresented sequences;
- adapter content;
- sequence length distribution.

## Particularidades do protocolo

Por se tratar de 3′ counting:

- alguns padrões de composição por base podem refletir a construção da biblioteca;
- duplicação pré-UMI não equivale automaticamente a baixa qualidade;
- 3′ bias é esperado.

Portanto:

> Não excluir amostras por um “FAIL” isolado de FastQC sem interpretar a natureza do protocolo.

## Outputs

```text
results/02_raw_qc/fastqc/
results/02_raw_qc/multiqc_report.html
results/02_raw_qc/raw_qc_metrics.tsv
```

## Comparação com a plataforma

Comparar:

```text
raw read count
sequence length
quality summaries
overrepresented sequences
duplication
```

A expectativa é alta concordância, pois ambas as análises começam do mesmo FASTQ.

Divergência aqui deve ser resolvida antes de prosseguir.

---

# 10. Etapa 4 — trimming/filtering com fastp

Segundo o `CKQN8P-methods.txt`, os parâmetros conceituais usados foram:

- poly-X tail trimming;
- 3′ quality-based tail trimming;
- minimum Phred = 15;
- minimum length = 50 bp.

A implementação deverá usar parâmetros correspondentes no fastp 0.24.0.

## Inputs

```text
data/raw/fastq/*.fastq.gz
```

## Outputs

```text
results/03_trimmed/<sample>.trimmed.fastq.gz
results/03_trimmed/<sample>.fastp.json
results/03_trimmed/<sample>.fastp.html
```

## Métricas

Registrar:

- reads before filtering;
- reads after filtering;
- percentage retained;
- bases removed;
- reads too short;
- quality-filter failures.

## Benchmark

Comparar com vendor quando a métrica equivalente estiver disponível.

Uma diferença pequena pode decorrer de versionamento/parâmetros; uma diferença grande deve bloquear a análise até investigação.

### Regra

Não fazer adapter trimming ou outros procedimentos adicionais apenas porque “é padrão em RNA-seq” se o protocolo não justificar.

Qualquer passo adicional deve ser uma **sensitivity analysis**, não parte silenciosa do pipeline primário.

---

# 11. Etapa 5 — geração do índice STAR

O índice deverá ser produzido a partir do **FASTA e GTF confirmados**.

Salvar:

```text
results/01_reference/reference_manifest.tsv
data/reference/star_index/
```

Registrar command line completa.

O valor de `--sjdbOverhang` deverá ser coerente com o comprimento das reads e documentado.

### Regra

Não baixar automaticamente “o genoma de rato mais recente” e assumir que é equivalente ao utilizado pelo lote.

A referência é uma parte do experimento computacional e deve ser versionada.

---

# 12. Etapa 6 — alinhamento STAR

## Objetivo

Alinhar os FASTQ filtrados à mesma referência usada para quantificação gene-level.

## Requisitos do lote

O arquivo de métodos relata:

- STAR 2.7.11;
- remoção de non-canonical splice junctions;
- output de reads não mapeadas.

O comando exato deverá ser reconstruído preferencialmente do `@PG` do BAM.

## Outputs por amostra

```text
results/04_alignment/<sample>/
    Aligned.sortedByCoord.out.bam
    Log.final.out
    Log.out
    Log.progress.out
    Unmapped.out.mate1
    SJ.out.tab
```

## Métricas críticas

Extrair do `Log.final.out`:

- total input reads;
- uniquely mapped reads;
- uniquely mapped percentage;
- multi-mapped reads;
- % multi-mapped;
- unmapped too short;
- unmapped too many mismatches;
- unmapped other;
- splice junction metrics.

Gerar:

```text
results/04_alignment/star_mapping_summary.tsv
```

---

# 13. Etapa 7 — diagnóstico específico do problema de mapping

Nos resultados previamente fornecidos foi observada aproximadamente a seguinte estrutura:

```text
shCT:       ~70–80% mapped
shBclaf1:   ~96% mapped
```

Esse padrão deve ser reavaliado diretamente a partir do nosso alinhamento.

## Hipótese 1 — fenômeno reproduzido

Se nosso STAR reproduzir aproximadamente o mesmo padrão:

\[
Mapping_{shCT} \ll Mapping_{shBclaf1}
\]

então a diferença já está presente nos FASTQ / composição das bibliotecas e **não é um artefato exclusivo do processamento downstream da plataforma**.

Nesse caso:

1. quantificar categoria de unmapped;
2. analisar overrepresented sequences;
3. comparar unmapped FASTQ entre grupos;
4. se houver sequência do vector/shRNA, alinhar reads não mapeadas contra os constructs;
5. opcionalmente pesquisar rRNA/contaminantes/adapters conhecidos.

## Hipótese 2 — nosso mapping não reproduz a plataforma

Se, por exemplo:

```text
vendor = 75%
ours   = 95%
```

para shCT, investigar primeiro:

- referência diferente;
- GTF/build diferente;
- trimming;
- parâmetros STAR;
- tratamento do UMI;
- pipeline de demultiplexing;
- origem do FASTQ.

## Importante

**Não adicionar “mapping percentage” como covariável no modelo edgeR automaticamente.**

Como mapping está associado à condição experimental, regredi-lo pode remover sinal biológico verdadeiro e criar interpretação incorreta.

Primeiro é necessário entender a origem técnica.

Se existir batch real e independente da condição, ele poderá ser modelado. Se o batch estiver perfeitamente confounded com uma condição, nenhuma regressão estatística consegue separar os dois efeitos de forma confiável.

---

# 14. Etapa 8 — UMI deduplication

## Por que é obrigatória

A biblioteca usa UMIs para diferenciar moléculas originais de duplicatas de PCR/ópticas.

Portanto:

```text
raw/aligned reads ≠ moléculas independentes
```

A quantificação gene-level deve ser feita sobre reads deduplicadas conforme a estrutura da biblioteca.

## Ferramenta

UMIcollapse 1.1.0 para reprodução do lote.

## Regra fundamental

O comando só será congelado após a auditoria do formato do UMI.

Não inventar:

- posição;
- tamanho;
- tag;
- edit distance;
- grouping rule.

## Outputs

```text
results/05_dedup/<sample>.dedup.bam
results/05_dedup/<sample>.dedup.bam.bai
results/05_dedup/dedup_metrics.tsv
```

## Métricas

- reads before dedup;
- reads after dedup;
- deduplication ratio;
- unique molecules;
- distribuição de UMIs, se disponível.

## Benchmark

Comparar o número de reads deduplicadas com o vendor BAM.

Se os BAMs vendor são já deduplicados, usar:

```bash
samtools view -c vendor.bam
samtools view -c our.dedup.bam
```

com filtros consistentes.

---

# 15. Etapa 9 — QC de BAM

Executar sobre BAM deduplicado.

## Ferramentas

- samtools flagstat;
- samtools stats;
- samtools idxstats;
- RSeQC;
- Qualimap;
- MultiQC.

## Métricas

- mapped;
- secondary/supplementary;
- proper flags relevantes para single-end;
- chromosome distribution;
- strandedness;
- exonic/intronic/intergenic distribution;
- read distribution;
- 3′ bias/contextual coverage;
- TIN apenas como métrica comparativa, com cautela.

## Strandedness

A strandedness deve ser confirmada empiricamente e comparada à documentação da plataforma.

Não escolher `featureCounts -s` antes desta confirmação.

## Sobre TIN e gene-body coverage

Como a biblioteca é 3′ end counting, esses valores não devem ser interpretados usando expectativas de RNA-seq full-length.

A pergunta útil é:

> Existe uma diferença inesperada entre amostras/condições além do padrão esperado para o protocolo?

---

# 16. Etapa 10 — quantificação com featureCounts

## Objetivo

Construir uma matriz de contagens gene × amostra independente da matriz vendor.

## Requisitos

O método do lote informa:

- featureCounts / Subread 2.1.1;
- strand-specific counting;
- fractional assignment de multi-mapping reads;
- exons e 3′ UTR como feature identifiers;
- grouping por `gene_id`.

## Observação sobre contagens fracionárias

`--fraction` pode produzir contagens não inteiras.

**Não arredondar essas contagens** apenas para satisfazer uma expectativa estética de integer counts.

A plataforma também usou quantificação fracionária.

## Comando

Codex deverá construir um command template somente depois de confirmar:

- feature type exato no GTF;
- strandedness;
- multi-mapping flags;
- grouping attribute.

Exemplo conceitual, NÃO copiar sem validação:

```bash
featureCounts \
    [STRAND_OPTION] \
    -M \
    --fraction \
    -t [EXON_AND_3UTR_FEATURE_TYPES] \
    -g gene_id \
    -a genes.gtf \
    -o counts.txt \
    *.dedup.bam
```

## Outputs

```text
results/07_counts/featurecounts_raw.txt
results/07_counts/featurecounts_summary.txt
results/07_counts/count_matrix.tsv
results/07_counts/gene_annotation.tsv
```

## QC de assignment

Registrar:

- Assigned;
- Unassigned_NoFeatures;
- Unassigned_Ambiguity;
- Unassigned_MultiMapping;
- outras categorias.

---

# 17. Etapa 11 — benchmark contra a Plasmidsaurus

Esta etapa é um **checkpoint**, não uma fonte de resultados biológicos.

A matriz vendor deve ser lida somente por `08_vendor_benchmark.R`.

## 17.1 Comparação de mapping

Por amostra:

```text
our_mapped_pct
vendor_mapped_pct
difference_pp
```

Visualizações:

- scatter `ours vs vendor`;
- linha y = x;
- difference plot;
- grupos coloridos por condição.

### Critério

Não existe um limiar universal de “aceitável”.

Como objetivo de reprodução:

- diferenças de poucos pontos percentuais são aceitáveis se explicáveis;
- divergências grandes exigem investigação;
- o padrão relativo entre amostras deve ser preservado.

---

## 17.2 Comparação de reads deduplicadas

Tabela:

```text
sample
our_dedup_reads
vendor_dedup_reads
ratio
absolute_difference
```

---

## 17.3 Comparação de assignment

Comparar:

```text
assigned %
gene-detected count
biotype distribution
```

---

## 17.4 Comparação gene a gene

Para genes presentes nas duas matrizes:

\[
x_g=\log_2(C^{ours}_g+1)
\]

\[
y_g=\log_2(C^{vendor}_g+1)
\]

Calcular por amostra:

- Pearson correlation;
- Spearman correlation;
- slope;
- intercept;
- median absolute difference;
- concordância separada para genes de baixa e alta abundância.

Gerar scatter plots.

### Benchmark operacional

Como objetivo, não como regra de exclusão:

```text
Pearson log-count correlation >= 0.98: excelente
0.95–0.98: investigar diferenças de implementação
<0.95: não prosseguir sem explicar
```

Esses limites são **checkpoints internos de reprodução**, não thresholds biológicos universais.

---

## 17.5 Comparação de PCA

Fazer PCA/MDS a partir **da nossa matriz**.

Comparar qualitativamente com vendor:

- grupos;
- orientação/separação;
- outliers;
- proporção de variância.

Não é necessário obter exatamente o mesmo sinal/rotação dos PCs. O sinal de um PC pode inclusive inverter sem alterar a geometria.

---

## 17.6 Benchmark report

Gerar:

```text
results/08_vendor_benchmark/benchmark_summary.tsv
results/08_vendor_benchmark/benchmark_report.md
```

Status por item:

```text
PASS
REVIEW
FAIL
NOT_COMPARABLE
```

### Gate 2 — processamento técnico validado

Prosseguir para análise biológica quando:

- não há divergência inexplicada nos FASTQ;
- alinhamento é plausível;
- UMI deduplication é coerente;
- featureCounts assignment é coerente;
- counts têm forte concordância com vendor;
- estrutura entre amostras é coerente.

**Não é necessário reproduzir cada número da plataforma exatamente.**

---

# 18. Etapa 12 — construção do objeto edgeR

## Fonte

Somente:

```text
results/07_counts/count_matrix.tsv
```

construído por nós.

## Metadata

Usar `config/samples.tsv`.

## Design recomendado

Para maximizar clareza dos contrastes, usar um modelo de grupos sem intercepto:

```r
metadata$group <- factor(
    metadata$group,
    levels = c(
        "shCT_CT",
        "shCT_DOX",
        "shBclaf1_CT",
        "shBclaf1_DOX"
    )
)

design <- model.matrix(~0 + group, data = metadata)
colnames(design) <- levels(metadata$group)
```

Isso é matematicamente equivalente ao desenho fatorial para os contrastes de interesse, mas reduz risco de interpretar incorretamente coeficientes de referência.

---

# 19. Etapa 13 — filtering de genes

Criar:

```r
y <- edgeR::DGEList(counts = count_matrix)
keep <- edgeR::filterByExpr(y, design = design)
y <- y[keep, , keep.lib.sizes = FALSE]
```

## Motivo

Genes extremamente pouco expressos:

- têm pouco poder;
- aumentam multiplicidade;
- podem tornar estimativas menos estáveis.

## Registrar

```text
n_genes_before
n_genes_after
genes_removed
```

## Regra

O universo usado em GSEA/CAMERA deverá derivar do conjunto de genes que entrou no modelo, não de uma lista de “DEGs significativos”.

---

# 20. Etapa 14 — normalização TMM

Executar:

```r
y <- edgeR::calcNormFactors(y, method = "TMM")
```

ou função equivalente recomendada pela versão instalada.

## Por que TMM?

A normalização corrige diferenças de composição/lib size sem assumir que simplesmente dividir pelo total de reads é suficiente.

## Outputs

Tabela:

```text
sample
lib_size
norm_factor
effective_lib_size
```

Visualizar:

- library sizes;
- norm factors;
- logCPM density;
- MDS.

---

# 21. Etapa 15 — QC entre amostras após normalização

Antes de testar DE:

## 21.1 MDS

Usar `plotMDS(y)`.

Esperar que:

- réplicas do mesmo grupo sejam próximas;
- quatro condições tenham estrutura coerente;
- nenhum sample seja claramente isolado sem explicação.

## 21.2 PCA

Gerar logCPM:

```r
logcpm <- edgeR::cpm(y, log = TRUE, prior.count = 2)
```

Rodar PCA.

## 21.3 Correlação entre amostras

Usar Pearson e, como sensibilidade, Spearman.

## 21.4 Hierarchical clustering

Heatmap da correlação.

## 21.5 Outliers

Nenhuma amostra deverá ser excluída apenas porque:

- tem menos reads;
- tem mapping inferior;
- parece ligeiramente deslocada.

Uma exclusão exige:

1. evidência técnica independente;
2. documentação;
3. análise com e sem a amostra;
4. impacto no resultado reportado.

Com apenas 4 réplicas por grupo, exclusões têm custo estatístico alto.

---

# 22. Etapa 16 — modelo edgeR quasi-likelihood

O modelo principal será edgeR com quasi-likelihood.

Para compatibilidade ampla:

```r
y <- edgeR::estimateDisp(y, design, robust = TRUE)
fit <- edgeR::glmQLFit(y, design, robust = TRUE)
```

Nas versões recentes do edgeR v4, `estimateDisp()` pode ser opcional em certos workflows, mas mantê-lo explicitamente facilita transparência e compatibilidade com pipelines estabelecidos.

## Diagnósticos

Salvar:

- BCV/dispersion plot;
- QL dispersion diagnostics;
- fitted values/residual summaries quando apropriado.

---

# 23. Etapa 17 — definição formal dos contrastes

Usar:

```r
contrasts <- limma::makeContrasts(
    DOX_in_shCT =
        shCT_DOX - shCT_CT,

    shBclaf1_vs_shCT_at_CT =
        shBclaf1_CT - shCT_CT,

    shBclaf1_vs_shCT_at_DOX =
        shBclaf1_DOX - shCT_DOX,

    DOX_in_shBclaf1 =
        shBclaf1_DOX - shBclaf1_CT,

    interaction =
        (shBclaf1_DOX - shBclaf1_CT) -
        (shCT_DOX - shCT_CT),

    levels = design
)
```

## Convenção de sinal

### `DOX_in_shCT`

```text
logFC > 0 → maior expressão após DOX em shCT
logFC < 0 → menor expressão após DOX em shCT
```

### `shBclaf1_vs_shCT_at_CT`

```text
logFC > 0 → maior em shBclaf1_CT
logFC < 0 → maior em shCT_CT
```

### `shBclaf1_vs_shCT_at_DOX`

```text
logFC > 0 → maior em shBclaf1_DOX
logFC < 0 → maior em shCT_DOX
```

### `DOX_in_shBclaf1`

```text
logFC > 0 → maior após DOX em shBclaf1
logFC < 0 → menor após DOX em shBclaf1
```

### `interaction`

```text
logFC > 0 → efeito de DOX é mais positivo / menos negativo em shBclaf1
logFC < 0 → efeito de DOX é mais negativo / menos positivo em shBclaf1
```

Essa definição deve aparecer automaticamente em cada output/figura.

---

# 24. Etapa 18 — testes de expressão diferencial

Para **cada contraste separadamente**:

```r
qlf <- edgeR::glmQLFTest(fit, contrast = contrasts[, contrast_name])
tab <- edgeR::topTags(qlf, n = Inf, sort.by = "PValue")$table
```

Importante: executar `glmQLFTest` separadamente por contraste para obter p-values específicos de cada comparação.

## Outputs mínimos

Por gene:

```text
gene_id
gene_symbol
logFC
logCPM
F
PValue
FDR
contrast
```

## Significância

Usar:

\[
FDR < 0.05
\]

como threshold estatístico principal.

Não usar `|logFC| > 1` como requisito obrigatório para definir significância.

Magnitude do efeito deverá ser apresentada separadamente.

Poderemos gerar subsets descritivos:

```text
FDR < 0.05
FDR < 0.05 & |log2FC| >= 0.585   # 1.5x
FDR < 0.05 & |log2FC| >= 1       # 2x
```

mas esses subsets não substituem o resultado estatístico completo.

---

# 25. Etapa 19 — resultados gene-level

Para cada contraste gerar:

## 25.1 Tabela completa

```text
results/10_edger/<contrast>_all_genes.tsv
```

## 25.2 Tabela FDR < 0.05

```text
results/10_edger/<contrast>_FDR05.tsv
```

## 25.3 MA/MD plot

Eixo:

```text
x = abundance
y = log2FC
```

## 25.4 Volcano

```text
x = log2FC
y = -log10(PValue)
```

Não utilizar volcano como evidência estatística isolada.

## 25.5 Heatmap

Para genes prioritários:

- usar expressão normalizada;
- z-score por gene apenas para visualização;
- nunca aplicar z-score como entrada de DE.

---

# 26. Etapa 20 — validação específica de Bclaf1

Antes de interpretar pathways, produzir uma figura e tabela específica do alvo.

## 26.1 Identificar Bclaf1 por gene ID

Não depender do symbol.

## 26.2 Mostrar expressão por amostra

Usar:

- raw counts;
- CPM/TMM-normalized CPM;
- logCPM.

## 26.3 Calcular contrastes do próprio alvo

Especialmente:

```text
shBclaf1_CT - shCT_CT
shBclaf1_DOX - shCT_DOX
DOX_in_shBclaf1
interaction
```

## 26.4 Comparar com validação experimental

Se houver qPCR/western:

- mostrar coerência;
- não afirmar equivalência perfeita RNA ↔ proteína.

### Resultado

```text
results/10_edger/bclaf1_target_validation.tsv
results/figures/bclaf1_expression_by_group.*
```

---

# 27. Etapa 21 — preparação de gene sets

## Estratégia

Usar gene sets compatíveis com *Rattus norvegicus*.

O pacote `msigdbr` suporta saída para rat através de mapeamento de ortólogos.

### Coleções primárias

1. **Hallmark** — baixa redundância, excelente para visão global.
2. **Reactome** — pathways mecanísticos mais granulares.
3. **GO Biological Process** — ampla cobertura funcional.

## Hierarquia inferencial recomendada

### Primária

```text
Hallmark
```

### Secundária

```text
Reactome
GO Biological Process
```

Isso reduz o risco de começar com milhares de termos redundantes e construir narrativa pós-hoc.

## IDs

Preferir gene IDs consistentes entre matriz e gene sets.

Se possível:

```text
Ensembl gene ID ↔ Ensembl gene ID
```

Registrar:

- quantos genes do universo tiveram mapping;
- quantos genes de cada set sobreviveram;
- gene set version;
- MSigDB version;
- ortholog mapping provenance.

## Tamanho dos sets

Para GSEA:

```text
minSize = 15
maxSize = 500
```

como ponto inicial pré-definido.

Esses parâmetros deverão ser mantidos constantes entre contrastes.

---

# 28. Etapa 22 — GSEA

## Objetivo

Detectar alterações coordenadas ao longo do ranking completo dos genes.

**Não fornecer ao GSEA apenas genes FDR < 0.05.**

## Ranking

Para cada contraste edgeR de 1 grau de liberdade, utilizar uma estatística signed:

\[
r_g = sign(logFC_g)\sqrt{F_g}
\]

Isso mantém:

- direção do efeito;
- evidência estatística;
- ranking contínuo.

Alternativa de sensitivity analysis:

\[
sign(logFC)\times[-\log_{10}(P)]
\]

A análise principal deve manter uma única regra de ranking para todos os contrastes.

## Implementação

Usar `fgsea`.

Para cada contraste × coleção:

```text
Hallmark
Reactome
GO BP
```

## Outputs

```text
pathway
ES
NES
pval
padj
size
leadingEdge
contrast
collection
```

## Interpretação

```text
NES > 0 → gene set enriquecido na direção positiva do contraste
NES < 0 → gene set enriquecido na direção negativa do contraste
```

Portanto:

### `DOX_in_shCT`

```text
NES > 0 → genes da pathway tendem a aumentar após DOX em shCT
NES < 0 → tendem a diminuir
```

### Interaction

```text
NES > 0 → genes da pathway tendem a ter uma resposta a DOX mais positiva em shBclaf1
NES < 0 → resposta a DOX mais negativa em shBclaf1
```

## FDR

Usar BH dentro da coleção/contraste.

Para claims globais que combinem coleções, apresentar explicitamente que são famílias de testes distintas.

---

# 29. Etapa 23 — CAMERA

## Objetivo

Perguntar se genes de um gene set são mais diferencialmente expressos que genes fora do set, levando em consideração inter-gene correlation.

CAMERA tem um null diferente do GSEA. Portanto, os dois métodos são **complementares**, não réplicas exatas um do outro.

## Input

Usar o mesmo universo filtrado e a mesma design matrix.

Criar dados de log-expression com `voom`:

```r
v <- limma::voom(y, design, plot = TRUE)
```

## CAMERA primário

Para cada gene set collection e contraste:

```r
camera(
    v,
    index = gene_set_indices,
    design = design,
    contrast = contrasts[, contrast_name],
    inter.gene.cor = NA
)
```

`inter.gene.cor = NA` permite estimar correlação por gene set.

## Sensitivity analysis

Executar também com:

```r
inter.gene.cor = 0.01
```

e comparar estabilidade das conclusões.

## Outputs

```text
pathway
NGenes
Correlation
Direction
PValue
FDR
contrast
collection
```

## Direção

CAMERA retorna `Up` / `Down` em relação à direção do contraste.

---

# 30. Etapa 24 — síntese GSEA + CAMERA

O objetivo **não** é declarar que uma pathway só existe quando os dois métodos têm FDR < 0.05.

Os testes possuem null hypotheses diferentes.

Classificação recomendada:

## Tier A — convergência forte

```text
GSEA FDR < 0.05
CAMERA FDR < 0.05
mesma direção
```

## Tier B — evidência principal + suporte

Um método:

```text
FDR < 0.05
```

e o outro:

- mesma direção;
- resultado nominal ou próximo do threshold.

## Tier C — método-específico

Significativo em apenas um método sem suporte claro do outro.

Interpretar com maior cautela.

## Tier D — discordante

Direções incompatíveis ou forte discrepância.

Investigar:

- gene set size;
- inter-gene correlation;
- leading edge;
- gene mapping;
- presença de efeitos mistos dentro da pathway.

Gerar:

```text
results/14_pathway_synthesis/pathway_consensus.tsv
```

---

# 31. Etapa 25 — comparação explícita do efeito de DOX entre backgrounds

Este é um produto central.

Para cada pathway, construir:

```text
Pathway
NES_DOX_in_shCT
FDR_GSEA_DOX_in_shCT
NES_DOX_in_shBclaf1
FDR_GSEA_DOX_in_shBclaf1
CAMERA_Direction_shCT
CAMERA_FDR_shCT
CAMERA_Direction_shBclaf1
CAMERA_FDR_shBclaf1
Interaction_GSEA_NES
Interaction_GSEA_FDR
Interaction_CAMERA_Direction
Interaction_CAMERA_FDR
```

## Importante

Não usar:

\[
NES_{shBclaf1} - NES_{shCT}
\]

como teste estatístico da diferença.

O teste formal é o **contraste de interação nos genes**, seguido de GSEA/CAMERA nesse contraste.

A diferença entre NES serve apenas como descrição/visualização.

---

# 32. Etapa 26 — classes biológicas de resposta

Para genes/pathways relevantes, classificar padrões.

Defina:

\[
D_{CT}=shCT_{DOX}-shCT_{CT}
\]

\[
D_{B}=shBclaf1_{DOX}-shBclaf1_{CT}
\]

## 32.1 Atenuação

DOX produz forte efeito em shCT, mas efeito reduzido em shBclaf1.

Exemplo:

\[
D_{CT} > 0,\quad
0 < D_B < D_{CT}
\]

## 32.2 Amplificação

\[
D_B > D_{CT} > 0
\]

## 32.3 Inversão

\[
sign(D_B) \neq sign(D_{CT})
\]

## 32.4 Resposta emergente

Pouco/nenhum efeito em shCT, efeito forte em shBclaf1.

## 32.5 Resposta preservada

\[
D_B \approx D_{CT}
\]

e interação não significativa.

Essas categorias são descritivas e deverão ser sustentadas pelo teste de interação.

---

# 33. Etapa 27 — Pathway Response Map

Gerar uma figura síntese.

Linhas:

```text
pathways
```

Colunas:

```text
DOX in shCT
DOX in shBclaf1
interaction
```

Valores visuais:

- GSEA NES;
- marcação de FDR;
- annotation de CAMERA.

Exemplo conceitual:

```text
                     DOX_shCT   DOX_shBclaf1   interaction
P53 pathway             +++          +              ↓
DNA repair               ++           0              ↓
Apoptosis                 +          +++             ↑
OXPHOS                    --           -             ↑
```

A tabela real deve usar números, não `+++`.

---

# 34. Etapa 28 — GSVA direcionado

GSVA será **secundário e principalmente visual**.

## Não fazer

Não rodar GSVA em milhares de pathways e depois tratá-lo como uma nova descoberta independente após selecionar os mesmos pathways no GSEA.

Isso seria circular.

## Fazer

Selecionar pathways prioritários com base em:

- hipótese prévia;
- GSEA/CAMERA;
- relevância para a interação.

Ideal:

```text
10–30 pathways
```

## Input

Expressão normalizada/log-scale apropriada.

## Output

Matriz:

```text
pathway × sample
```

Cada entrada representa um score relativo da pathway naquela amostra.

## Visualização

Para cada pathway:

```text
shCT_CT
shCT_DOX
shBclaf1_CT
shBclaf1_DOX
```

Mostrar pontos individuais, não apenas média.

## Análise estatística

Se testada, usar o mesmo design 2 × 2 com limma.

Mas deixar explícito:

> A análise GSVA é uma visualização/characterization do padrão por amostra; quando pathways foram selecionadas usando os mesmos dados, o p-value de GSVA não constitui validação independente do resultado GSEA/CAMERA.

---

# 35. Etapa 29 — redundância de GO/Reactome

GO BP poderá retornar muitos termos quase equivalentes.

Não listar dezenas de pathways redundantes como se fossem descobertas distintas.

Aplicar:

- overlap de genes;
- semantic similarity para GO, se disponível;
- clustering de pathways;
- leading-edge overlap.

O relatório deve preservar a tabela completa e apresentar uma versão resumida por temas.

---

# 36. Etapa 30 — análise de leading edge

Para pathways GSEA prioritárias, extrair genes de `leadingEdge`.

Perguntas:

1. Quais genes conduzem o enriquecimento?
2. São os mesmos no DOX_shCT e DOX_shBclaf1?
3. Eles aparecem na interação?
4. Bclaf1 ou genes conhecidos de sua rede aparecem?
5. O enriquecimento é dominado por 1–2 genes ou distribuído?

Gerar:

```text
results/12_gsea/leading_edge/<pathway>.tsv
```

Isso é crítico para evitar interpretar um nome de pathway sem olhar os genes que realmente geram o sinal.

---

# 37. Etapa 31 — análise de sensitivity

As análises principais devem ser pré-definidas. Depois, realizar sensitivity checks.

## 37.1 Vendor vs independent counts

Repetir edgeR opcionalmente com vendor count matrix apenas como sensitivity.

**Não misturar resultados.**

Pergunta:

> As conclusões principais persistem se usarmos a quantificação vendor?

## 37.2 CAMERA correlation assumption

Comparar:

```text
inter.gene.cor = NA
vs
inter.gene.cor = 0.01
```

## 37.3 Gene set databases

Comparar Hallmark com Reactome/GO.

## 37.4 GSEA ranking

Primário:

```text
sign(logFC)*sqrt(F)
```

Sensitivity:

```text
sign(logFC)*-log10(P)
```

## 37.5 Sample exclusion

Somente se houver motivo técnico legítimo, comparar análise completa vs análise sem o sample.

Nunca escolher a versão que gera mais significância.

---

# 38. Etapa 32 — tratamento de batch

## Regra

Só incluir batch se existir informação experimental real.

Exemplo:

```r
design <- model.matrix(~0 + group + batch, data = metadata)
```

## Não fazer

- inferir batch de PCA e automaticamente corrigir;
- usar ComBat em raw counts antes de edgeR;
- remover PC1/PC2 se eles representam a própria condição;
- regredir mapping % se estiver colinear com o tratamento.

## Confounding perfeito

Se:

```text
todas shCT = batch A
todas shBclaf1 = batch B
```

então não existe informação suficiente para separar:

```text
efeito de shRNA
vs
efeito de batch
```

Nenhum método estatístico corrige isso magicamente.

O problema deverá ser assumido como limitação experimental.

---

# 39. Etapa 33 — controle de múltiplos testes

## Gene-level

BH FDR por contraste.

## GSEA/CAMERA

BH FDR dentro de:

```text
contraste × coleção
```

Exemplo:

```text
interaction × Hallmark
interaction × Reactome
interaction × GO BP
```

## Reporting

Sempre apresentar:

- effect direction;
- effect size;
- nominal p;
- FDR.

Não reportar apenas p-values.

---

# 40. Etapa 34 — figuras mínimas para o manuscrito/apresentação

## Figura 1 — desenho experimental

Representação 2 × 2:

```text
                 CT          DOX
shCT              n=4         n=4
shBclaf1          n=4         n=4
```

## Figura 2 — validação técnica

Painéis possíveis:

- reads;
- mapping;
- deduplicated reads;
- count concordance ours vs vendor.

## Figura 3 — sample-level transcriptome

- PCA/MDS;
- correlation heatmap.

## Figura 4 — Bclaf1

Expressão por grupo + estatísticas.

## Figura 5 — DE

Volcano/MD para contrastes principais, com foco em DOX e interação.

## Figura 6 — pathway response

Pathway Response Map:

```text
DOX_shCT
DOX_shBclaf1
interaction
```

## Figura 7 — pathways prioritárias

GSEA enrichment plots + GSVA sample-level plot.

## Figura 8 — modelo biológico

Somente depois da interpretação final.

---

# 41. Etapa 35 — outputs tabulares mínimos

## Technical

```text
raw_qc_metrics.tsv
fastp_metrics.tsv
star_mapping_summary.tsv
dedup_metrics.tsv
featurecounts_summary.tsv
vendor_benchmark_summary.tsv
```

## edgeR

```text
DOX_in_shCT_all_genes.tsv
shBclaf1_vs_shCT_at_CT_all_genes.tsv
shBclaf1_vs_shCT_at_DOX_all_genes.tsv
DOX_in_shBclaf1_all_genes.tsv
interaction_all_genes.tsv
```

## Pathways

Para cada contraste:

```text
fgsea_Hallmark.tsv
fgsea_Reactome.tsv
fgsea_GOBP.tsv
camera_Hallmark.tsv
camera_Reactome.tsv
camera_GOBP.tsv
```

## Synthesis

```text
pathway_consensus.tsv
pathway_response_matrix.tsv
leading_edge_master.tsv
gsva_scores.tsv
```

---

# 42. Etapa 36 — critérios de parada / revisão

A análise deve ser pausada para revisão se ocorrer qualquer um:

## Raw data

- FASTQ corrompido;
- sample mismatch;
- número de amostras incorreto.

## Reference

- assembly desconhecido;
- GTF não confirmado;
- Bclaf1 annotation não resolvida.

## Alignment

- mapping radicalmente diferente do vendor sem explicação;
- strandedness incompatível;
- grande contaminação.

## UMI

- estrutura do UMI desconhecida;
- dedup ratio incompatível com vendor;
- UMIcollapse não reproduz a ordem de grandeza esperada.

## Counts

- baixa correlação com vendor;
- assignment muito discrepante;
- grupos desaparecem completamente no PCA.

## Experimental design

- batch perfeitamente confounded descoberto posteriormente;
- metadata de DOX incorreta;
- replicates não são biológicos independentes.

---

# 43. O que NÃO precisa ser reproduzido da Plasmidsaurus

O projeto não precisa reconstruir:

- HTML visualmente idêntico;
- cada plot interativo;
- vendor volcano;
- vendor GSEA;
- vendor pathway tables;
- todas as estatísticas auxiliares que não afetam a análise.

Precisamos reproduzir somente o suficiente para demonstrar:

```text
FASTQ
→ processamento tecnicamente válido
→ alignment coerente
→ UMI handling coerente
→ quantificação coerente
→ estrutura biológica coerente
```

Depois disso, nossa análise é independente.

---

# 44. O que a Plasmidsaurus continuará fornecendo ao projeto

Vendor data terá três funções.

## 44.1 Benchmark

Verificar se nosso pipeline reproduz quantitativamente o lote.

## 44.2 Diagnóstico

Ajudar a localizar diferenças de implementação.

## 44.3 Provenance

O `methods.txt` registra uma referência independente das ferramentas originalmente usadas.

Vendor results **não definirão quais genes ou pathways consideramos verdadeiros**.

---

# 45. Interpretação correta dos cinco contrastes

## C1 — DOX em shCT

\[
shCT_{DOX}-shCT_{CT}
\]

Pergunta:

> Qual é o efeito de DOX no background controle?

---

## C2 — shBclaf1 vs shCT em CT

\[
shBclaf1_{CT}-shCT_{CT}
\]

Pergunta:

> Os backgrounds já são diferentes antes de DOX?

Isso é fundamental para saber se diferenças posteriores podem estar parcialmente presentes no baseline.

---

## C3 — shBclaf1 vs shCT em DOX

\[
shBclaf1_{DOX}-shCT_{DOX}
\]

Pergunta:

> Sob DOX, como os dois backgrounds diferem?

Essa comparação é útil, mas sozinha **não prova que Bclaf1 alterou a resposta a DOX**.

---

## C4 — DOX em shBclaf1

\[
shBclaf1_{DOX}-shBclaf1_{CT}
\]

Pergunta:

> Qual é o efeito de DOX quando o background é shBclaf1?

---

## C5 — interaction

\[
(shBclaf1_{DOX}-shBclaf1_{CT})
-
(shCT_{DOX}-shCT_{CT})
\]

Pergunta:

> Quanto do efeito de DOX muda entre os backgrounds?

Essa é a análise necessária para frases do tipo:

```text
“Bclaf1 is required for...”
“Bclaf1 attenuates...”
“Bclaf1 potentiates...”
“Bclaf1 modifies the transcriptional response to DOX...”
```

Mesmo com interação significativa, palavras como “required” exigem cautela mecanística e validação adicional.

---

# 46. Como interpretar pathways sem overclaiming

## Frase forte demais

> Bclaf1 regulates the p53 pathway.

## Frase compatível com este experimento

> The transcriptional response of the p53-related gene set to DOX differed between shBclaf1 and shCT conditions.

Se houver interação consistente por GSEA/CAMERA:

> Bclaf1 perturbation was associated with a modified DOX-induced transcriptional response in p53-related genes.

Causalidade depende do desenho experimental e da validade do knockdown, mas pathways são **summaries de conjuntos de genes**, não entidades medidas diretamente.

---

# 47. Atenção à relação entre BCLAF1 e splicing

Como o ensaio é 3′ end counting:

Podemos investigar:

```text
abundance of ATM RNA
abundance of TP53 RNA
abundance of pathway-related genes
```

Não podemos concluir diretamente:

```text
ATM exon X was skipped
splicing efficiency decreased
isoform A increased
```

Mesmo que literatura descreva BCLAF1 como regulador de splicing.

Isso deve aparecer explicitamente na seção de limitações do trabalho.

---

# 48. Pathways de interesse a priori

Somente após confirmar o composto DOX, definir um pequeno conjunto de hipóteses a priori.

Exemplos gerais relacionados a BCLAF1 que podem ser considerados, sem substituir descoberta transcriptome-wide:

```text
DNA damage response
p53 signaling
cell cycle
apoptosis
RNA processing
transcriptional regulation
hypoxia response
```

Se DOX for confirmado como doxorrubicina, poderão ser adicionados, justificadamente:

```text
senescence
SASP/inflammatory response
DNA double-strand break response
ATM signaling
```

Se DOX for doxiciclina de indução, a interpretação é outra e esses pathways não devem ser adicionados automaticamente.

A lista final deverá ser registrada **antes de olhar o resultado final de enrichment**, se for usada como hipótese confirmatória.

---

# 49. Reprodutibilidade

## Git

Todo script deve estar versionado.

Antes da análise final:

```bash
git rev-parse HEAD
```

Salvar em:

```text
provenance/git_commit.txt
```

## Software

Registrar:

```bash
fastqc --version
fastp --version
STAR --version
samtools --version
featureCounts -v
multiqc --version
```

e equivalentes.

## R

Salvar:

```r
sessionInfo()
```

## Gene sets

Salvar cópia local da tabela de gene sets usada, incluindo:

```text
MSigDB version
collection
gene mapping
download/retrieval date
```

Não depender de baixar uma versão nova da base a cada rerun.

---

# 50. Checklist de execução

## A. Dados e metadata

- [ ] 16 FASTQ presentes
- [ ] 16 vendor BAMs associados corretamente
- [ ] metadata revisada
- [ ] DOX definido
- [ ] constructs documentados
- [ ] biological replicates confirmados
- [ ] batch metadata documentada

## B. Reference audit

- [ ] BAM header inspecionado
- [ ] STAR command recuperado, se disponível
- [ ] UMI encoding identificado
- [ ] assembly confirmado
- [ ] GTF confirmado
- [ ] Bclaf1 annotation audit concluída

## C. Raw QC

- [ ] FastQC
- [ ] MultiQC
- [ ] reads contadas
- [ ] overrepresented sequences inspecionadas

## D. Processing

- [ ] fastp
- [ ] STAR
- [ ] unmapped reads preservadas
- [ ] UMI dedup
- [ ] BAM indexed
- [ ] RSeQC/Qualimap
- [ ] featureCounts

## E. Vendor benchmark

- [ ] mapped %
- [ ] dedup reads
- [ ] assignment
- [ ] detected genes
- [ ] count correlation
- [ ] PCA
- [ ] benchmark report aprovado

## F. edgeR

- [ ] filterByExpr
- [ ] TMM
- [ ] MDS/PCA
- [ ] dispersion diagnostics
- [ ] glmQLFit
- [ ] C1
- [ ] C2
- [ ] C3
- [ ] C4
- [ ] C5 interaction

## G. Pathways

- [ ] rat gene mapping
- [ ] Hallmark
- [ ] Reactome
- [ ] GO BP
- [ ] fgsea
- [ ] CAMERA
- [ ] consensus table
- [ ] leading edge
- [ ] interaction pathway analysis
- [ ] GSVA prioritário

## H. Reporting

- [ ] figures
- [ ] complete tables
- [ ] sessionInfo
- [ ] software versions
- [ ] git commit
- [ ] limitations
- [ ] sensitivity analyses

---

# 51. Deliverables finais do projeto

Ao final, o projeto deverá conseguir responder de forma auditável:

## Technical validation

> Os FASTQ foram processados independentemente e produziram alinhamento e quantificação concordantes com o processamento externo?

## Gene-level DOX response

> Quais genes respondem a DOX em shCT?

> Quais genes respondem a DOX em shBclaf1?

## Background effects

> Quais diferenças já existem entre shCT e shBclaf1 sem DOX?

> Quais diferenças existem entre eles sob DOX?

## Interaction

> Quais genes apresentam respostas a DOX significativamente diferentes entre shCT e shBclaf1?

## Functional response

> Quais pathways são alteradas por DOX em cada background?

## Functional interaction

> Quais pathways apresentam alteração da resposta a DOX associada a Bclaf1?

## Mechanistic prioritization

> Quais leading-edge genes e pathways fornecem hipóteses mecanísticas testáveis para experimentos posteriores?

---

# 52. Resultados que NÃO devem ser confundidos

## Differential expression

Responde:

```text
gene abundance differs?
```

## GSEA

Responde:

```text
genes de um set tendem a ocupar uma direção extrema do ranking?
```

## CAMERA

Responde:

```text
genes do set são mais diferencialmente expressos do que o background,
considerando inter-gene correlation?
```

## GSVA

Responde:

```text
qual é o score relativo deste gene set em cada amostra?
```

Essas análises são relacionadas, mas não intercambiáveis.

---

# 53. Critério para declarar uma conclusão robusta de pathway

Uma conclusão será considerada especialmente forte quando houver:

1. efeito gene-level coerente;
2. GSEA significativo;
3. CAMERA significativo na mesma direção;
4. interação significativa quando a afirmação envolver diferença de resposta;
5. leading edge biologicamente coerente;
6. padrão por amostra consistente;
7. ausência de explicação técnica óbvia;
8. sensibilidade razoável às escolhas analíticas.

Ainda assim, transcriptômica gera **hipóteses mecanísticas**, não prova isolada de mecanismo molecular.

---

# 54. Prioridade operacional

A ordem de trabalho recomendada é:

```text
PRIORIDADE 1
Inventory + metadata + reference/UMI forensic audit

PRIORIDADE 2
FASTQ → fastp → STAR → UMI → featureCounts

PRIORIDADE 3
Vendor benchmark

PRIORIDADE 4
edgeR + interaction

PRIORIDADE 5
GSEA + CAMERA

PRIORIDADE 6
Pathway response map + leading edge

PRIORIDADE 7
GSVA + figures

PRIORIDADE 8
Biological interpretation
```

Não começar pela interpretação de pathways antes de validar o processamento e o design.

---

# 55. Especificação do primeiro milestone para Codex

O primeiro milestone **não** deve implementar o pipeline inteiro.

Codex deverá inicialmente entregar apenas:

```text
00_inventory.sh
01_reference_audit.sh
config/samples.tsv
metadata/experiment_metadata.yaml
results/00_inventory/
results/01_reference/
```

E responder automaticamente:

1. Quantos FASTQ existem?
2. Quantos BAMs vendor existem?
3. Todos os samples têm correspondência 1:1?
4. Qual é a estrutura dos FASTQ headers?
5. Onde está o UMI?
6. Quais `@PG` existem no BAM?
7. Qual command line do STAR aparece?
8. Qual reference dictionary aparece no BAM?
9. É possível identificar o assembly?
10. A metadata está completa?

Somente depois disso implementar trimming/alignment.

Essa separação evita construir um pipeline inteiro em cima de uma suposição errada sobre referência ou UMI.

---

# 56. Especificação do segundo milestone

Depois da auditoria:

```text
02_fastqc_raw.sh
03_fastp.sh
04_star.sh
05_umi_dedup.sh
06_bam_qc.sh
07_featurecounts.sh
```

Executar primeiro em **uma amostra piloto**.

Comparar piloto com vendor.

Se aprovado, executar nas 16.

---

# 57. Especificação do terceiro milestone

Implementar:

```text
08_vendor_benchmark.R
09_sample_qc_edger.R
10_differential_expression.R
```

O milestone só termina após gerar os cinco contrastes e um relatório de QC.

---

# 58. Especificação do quarto milestone

Implementar:

```text
11_gene_sets.R
12_gsea.R
13_camera.R
14_pathway_synthesis.R
15_gsva.R
16_final_figures.R
```

---

# 59. Regras para nomes de arquivos

Não usar:

```text
A_vs_B
```

quando o sinal não estiver definido.

Usar:

```text
DOX_in_shCT
shBclaf1_minus_shCT_at_CT
shBclaf1_minus_shCT_at_DOX
DOX_in_shBclaf1
interaction_shBclaf1_minus_shCT_DOX_response
```

Cada tabela deve possuir metadata:

```text
contrast_formula
positive_direction
negative_direction
analysis_version
```

---

# 60. Referências metodológicas principais

Este protocolo foi estruturado a partir de:

1. **CKQN8P-methods.txt**, entregue no pacote de resultados do próprio experimento.
2. **Plasmidsaurus RNA-Seq Technical Documentation**, para características do protocolo 3′ end counting, UMI e pipeline geral.
3. **edgeR User’s Guide**, em especial quasi-likelihood GLMs, filtering, TMM e contrasts.
4. **limma manual — CAMERA**, para competitive gene-set testing e tratamento de inter-gene correlation.
5. **fgsea documentation**, para pre-ranked gene set enrichment.
6. **msigdbr documentation**, para MSigDB e mapeamento de gene sets para *Rattus norvegicus*.
7. **GSVA documentation**, para pathway-level sample scores.

As versões exatas usadas na análise final deverão ser registradas no repositório, porque documentação e software continuam evoluindo.

---

# 61. Princípio final

A cadeia de evidência do projeto deve permanecer explícita:

\[
\text{FASTQ}
\rightarrow
\text{reads tecnicamente válidas}
\rightarrow
\text{alignment}
\rightarrow
\text{moléculas deduplicadas}
\rightarrow
\text{gene counts}
\rightarrow
\text{modelo estatístico}
\rightarrow
\text{efeitos gene-level}
\rightarrow
\text{gene-set evidence}
\rightarrow
\text{hipótese biológica}
\]

Cada seta deve ser auditável.

O objetivo não é maximizar o número de genes ou pathways significativos. O objetivo é construir uma análise em que um pesquisador independente consiga identificar:

- de onde veio cada número;
- qual comparação foi feita;
- qual hipótese foi testada;
- quais decisões foram tomadas;
- quais limitações permanecem;
- e se a conclusão realmente decorre dos dados.
