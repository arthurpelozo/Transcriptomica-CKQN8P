# CKQN8P — mapa dos dados para o Galaxy e para escrever código

**Conferência dos arquivos: 06/09/2026.** Este documento complementa o protocolo científico, que já é conhecido pelo destinatário. Seu objetivo é permitir que o ChatGPT escreva código compatível com os arquivos reais sem precisar recebê-los. As informações abaixo descrevem caminhos, formatos, colunas, chaves de associação e particularidades verificadas nos dados. Não constituem resultados de expressão diferencial.

## 1. Raiz do projeto e convenções de caminhos

Raiz no Windows:

```text
C:\Users\arthu\Downloads\Biofísica_lab_Transcriptômica
```

Raiz correspondente no Ubuntu/WSL:

```text
/mnt/c/Users/arthu/Downloads/Biofísica_lab_Transcriptômica
```

Todos os caminhos seguintes são relativos a essa raiz. O diretório real dos dados é **`Raw_Data`**, respeitando maiúsculas e sublinhado. Não existe uma pasta de entrada chamada `data-raw` ou `data/raw` neste conjunto.

Os nomes de diretório contêm acentos. No R, usar caminhos com `/` ou construir com `file.path()`. No shell, colocar os caminhos entre aspas. Ler os documentos e tabelas como UTF-8. Os TSV usam tabulação; os CSV usam vírgula. **O separador decimal dos arquivos numéricos é ponto**, independentemente da configuração regional do Windows.

```text
Raw_Data/
├── CKQN8P_fastq/
│   └── 16 arquivos .fastq.gz
├── CKQN8P_bam/
│   └── CKQN8P_bam/              ← a repetição do nome no caminho é real
│       ├── 16 arquivos __dedup-mapped-reads.bam
│       ├── 16 arquivos __dedup-mapped-reads.bam.csi
│       └── 16 arquivos __unmapped-reads.bam
└── CKQN8P_results/
    ├── CKQN8P-expression-matrix.tsv
    ├── CKQN8P-mapping-stats-reads.csv
    ├── CKQN8P-gene-biotype-5plus_reads-summary.csv
    ├── CKQN8P-methods.txt
    ├── CKQN8P-multiqc-report.html
    ├── CKQN8P-gene-biotype-5plus_reads.html
    ├── CKQN8P-pca-scatter.html
    ├── CKQN8P-correlation-heatmap.png
    ├── CKQN8P_mapping-stats/
    │   └── 16 arquivos .tsv, um por amostra
    └── CKQN8P_per-sample-multiqc-report/
        └── 16 arquivos .html, um por amostra
```

`Raw_Data` contém **104 arquivos**, totalizando aproximadamente **19,11 GiB**. Os FASTQ comprimidos somam 13.677.238.247 bytes (aproximadamente 12,74 GiB); os 32 BAMs somam 6.770.481.196 bytes (aproximadamente 6,31 GiB).

## 2. Fonte dos metadados e associação das 16 amostras

Arquivo a ser lido pelo código:

```text
config/samples.tsv
```

Estrutura: **16 linhas de dados e 10 colunas**, com este cabeçalho exato:

```tsv
sample_id	vendor_sample_id	construct	dox	group	replicate	fastq_path	vendor_bam_path	vendor_unmapped_bam_path	batch
```

| Coluna | Tipo a usar | Conteúdo atual |
|---|---|---|
| `sample_id` | texto | Identificador canônico: `CKQN8P_1` a `CKQN8P_16` |
| `vendor_sample_id` | texto | Neste lote, igual a `sample_id` |
| `construct` | texto/fator | `shCT` ou `shBclaf1` |
| `dox` | texto/fator | `CT` ou `DOX` |
| `group` | fator | `shCT_CT`, `shCT_DOX`, `shBclaf1_CT`, `shBclaf1_DOX` |
| `replicate` | inteiro | 1 a 4 dentro de cada grupo |
| `fastq_path` | texto | Caminho relativo completo do FASTQ |
| `vendor_bam_path` | texto | Caminho relativo completo do BAM deduplicado/mapeado |
| `vendor_unmapped_bam_path` | texto | Caminho relativo completo do BAM de reads não mapeadas |
| `batch` | texto | Todas as linhas contêm `TO_CONFIRM` |

O valor `TO_CONFIRM` é um marcador de informação pendente, **não um batch experimental real**. A planilha foi transcrita dos rótulos dos arquivos; a correspondência computacional foi verificada, mas a revisão com o registro experimental continua pendente. Também não foi confirmado se há pareamento ou blocos entre as réplicas. O número de réplica não basta para deduzir isso.

### Correspondência exata e nomes dos FASTQ

Todos os arquivos desta tabela ficam em `Raw_Data/CKQN8P_fastq/`. A coluna `group` e o número da réplica são os valores de `config/samples.tsv`.

| `sample_id` | `group` | Réplica | Nome exato do FASTQ | Reads no FASTQ |
|---|---|---:|---|---:|
| CKQN8P_1 | shCT_CT | 1 | `CKQN8P_1_1__shCT_CT_rep_1_.fastq.gz` | 20298921 |
| CKQN8P_2 | shCT_CT | 2 | `CKQN8P_2_2__shCT_CT_rep_2_.fastq.gz` | 19401271 |
| CKQN8P_3 | shCT_CT | 3 | `CKQN8P_3_3__shCT_CT_rep_3_.fastq.gz` | 20142911 |
| CKQN8P_4 | shCT_CT | 4 | `CKQN8P_4_4__shCT_CT_rep_4_.fastq.gz` | 19627083 |
| CKQN8P_5 | shCT_DOX | 1 | `CKQN8P_5_5__shCT_DOX_rep_1_.fastq.gz` | 20651675 |
| CKQN8P_6 | shCT_DOX | 2 | `CKQN8P_6_6__shCT_DOX_rep_2_.fastq.gz` | 20364748 |
| CKQN8P_7 | shCT_DOX | 3 | `CKQN8P_7_7__shCT_DOX_rep_3_.fastq.gz` | 20526098 |
| CKQN8P_8 | shCT_DOX | 4 | `CKQN8P_8_8__shCT_DOX_rep_4_.fastq.gz` | 19309301 |
| CKQN8P_9 | shBclaf1_CT | 1 | `CKQN8P_9_9__shBclaf1_CT_rep_1_.fastq.gz` | 20775608 |
| CKQN8P_10 | shBclaf1_CT | 2 | `CKQN8P_10_10__shBclaf1_CT_rep_2_.fastq.gz` | 19865928 |
| CKQN8P_11 | shBclaf1_CT | 3 | `CKQN8P_11_11__shBclaf1_CT_rep_3_.fastq.gz` | 19322296 |
| CKQN8P_12 | shBclaf1_CT | 4 | `CKQN8P_12_12__shBclaf1_CT_rep_4_.fastq.gz` | 20043953 |
| CKQN8P_13 | shBclaf1_DOX | 1 | `CKQN8P_13_13__shBclaf1_DOX_rep_1_.fastq.gz` | 19571000 |
| CKQN8P_14 | shBclaf1_DOX | 2 | `CKQN8P_14_14__shBclaf1_DOX_rep_2_.fastq.gz` | 15543348 |
| CKQN8P_15 | shBclaf1_DOX | 3 | `CKQN8P_15_15__shBclaf1_DOX_rep_3_.fastq.gz` | 19007438 |
| CKQN8P_16 | shBclaf1_DOX | 4 | `CKQN8P_16_16__shBclaf1_DOX_rep_4_.fastq.gz` | 20362649 |

Total: **314814228 reads**. As 16 amostras têm arquivos legíveis e a validação integral dos FASTQ/gzip terminou com `FULL_STREAM_CRC_PASS`.

### Formas de nomear a mesma amostra

Exemplo real de `CKQN8P_1`:

| Contexto | Identificador/nome |
|---|---|
| `samples.tsv` | `CKQN8P_1` |
| Colunas da matriz vendor | `CKQN8P_1_count` e `CKQN8P_1_cpm` |
| Primeira coluna dos CSV vendor | `1__shCT_CT_rep_1_` |
| Nome-base dos arquivos individuais | `CKQN8P_1_1__shCT_CT_rep_1_` |
| Algumas séries do MultiQC | `CKQN8P_1`, `CKQN8P_1_filtered`, `CKQN8P_1_dedup` |

Esses nomes precisam de associação explícita. Por exemplo, uma busca textual por `CKQN8P_1` também pode encontrar `CKQN8P_10` a `CKQN8P_16`. Usar igualdade das chaves ou padrões ancorados.

## 3. FASTQ: organização interna e headers

- Extensão: `.fastq.gz`, gzip.
- Uma leitura ocupa quatro linhas: header, sequência, separador `+`, qualidades.
- Há **um FASTQ por amostra**. Não há arquivos separados R1/R2 ou mate 2 neste conjunto.
- O comprimento observado varia de **50 a 94 bases em cada uma das 16 amostras**; não assumir comprimento fixo.
- O primeiro registro real de `CKQN8P_1` é:

```text
@LH01042:182:23N2CCLT3:4:1101:8154:1029_CTAGTCCCACAGCG 1:N:0:0
CCTCTTTACTTTAAACTTTGTTTAACCCTTAATTCAGTGACTTAAGGTTTGGAGATACACACTGGGATTTTGGCTAACAGACTGACAGTTTTGT
+
JJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJ
```

O primeiro token do header, antes do espaço, termina em `_` seguido de uma sequência nucleotídica de 14 bases. No exemplo: `CTAGTCCCACAGCG`. Esse sufixo é o **candidato a UMI observado**, também preservado nos QNAMEs dos BAMs. Apareceu em 100% dos primeiros 1000 registros examinados em cada FASTQ. Essa descrição de UMI é amostral: a validação completa de integridade leu todos os registros, mas a auditoria de sufixos usou os primeiros 1000 por arquivo.

O header contém caracteres `:`, `_` e um comentário separado por espaço. Um leitor que precise recuperar o QNAME deve distinguir o primeiro token desse comentário. A sequência de 14 bases já está no nome; não há evidência neste documento para extrair novamente 14 bases do início ou fim da sequência biológica.

## 4. BAMs vendor e índices

Diretório exato:

```text
Raw_Data/CKQN8P_bam/CKQN8P_bam/
```

Para cada nome-base da tabela dos FASTQ, retirando somente `.fastq.gz`, existem:

```text
<nome-base>_dedup-mapped-reads.bam
<nome-base>_dedup-mapped-reads.bam.csi
<nome-base>_unmapped-reads.bam
```

O nome-base termina em `_`; por isso aparecem **dois sublinhados** antes de `dedup` e `unmapped`. Exemplo completo:

```text
Raw_Data/CKQN8P_bam/CKQN8P_bam/CKQN8P_1_1__shCT_CT_rep_1__dedup-mapped-reads.bam
Raw_Data/CKQN8P_bam/CKQN8P_bam/CKQN8P_1_1__shCT_CT_rep_1__dedup-mapped-reads.bam.csi
Raw_Data/CKQN8P_bam/CKQN8P_bam/CKQN8P_1_1__shCT_CT_rep_1__unmapped-reads.bam
```

São **16 BAMs mapeados/deduplicados e 16 BAMs de não mapeadas**, não 32 amostras. Os 16 índices fornecidos são **CSI**, não BAI, e acompanham os BAMs mapeados. O código não deve exigir que exista um `.bai` quando já há `.bam.csi`.

### Conteúdo observado nos BAMs mapeados

- `@HD` informa `SO:coordinate`.
- Os 16 compartilham o mesmo dicionário com **169 sequências**: 77 sequências do rato e 92 ERCC.
- Cromossomos nomeados como `1`, `2`, …, `20`, `X`, `Y`, `MT`, **sem prefixo `chr`**. Também há sequências como `JAXUCZ010000023.1` e controles como `ERCC-00002`.
- Exemplos de comprimentos: `1 = 270518180`, `MT = 16300`, `ERCC-00002 = 1061`.
- Um QNAME real: `LH01042:182:23N2CCLT3:4:2102:13692:25192_GAGGGGCACCACAC`.
- Tags encontradas nos exemplos: `AS`, `HI`, `MD`, `NH`, `NM`, `nM`; respeitar maiúsculas/minúsculas.
- Não apareceram tags `RX`, `UR`, `UB` ou `MI` nos primeiros 1000 alinhamentos examinados por BAM. O sufixo do QNAME estava presente. Isso não certifica ausência de tags em todos os alinhamentos.
- Um exemplo possui `FLAG=272`, incluindo alinhamento secundário. O sufixo `dedup-mapped` não implica que todos os registros sejam primários nem que `número de registros BAM = número de moléculas = soma de contagens gênicas`.

Nos BAMs `unmapped`, a auditoria encontrou dicionário de referências vazio. Há registros `@PG` de importação com samtools, por exemplo `samtools import -0 CKQN8P_1_Unmapped.out.mate1 ...`. Esse formato não deve ser tratado como se fosse um BAM mapeado indexado.

### Comando de alinhamento recuperado

No `@PG` do BAM da amostra 1, o comando registrado é:

```text
/opt/conda/bin/STAR-avx2 --runThreadN 16 --genomeDir rattus_norvegicus_GRCr8_114_ERCC.STAR.index --genomeLoad NoSharedMemory --readFilesIn CKQN8P_1_filtered.fastq.gz --readFilesCommand pigz -dc -p 16 --outFileNamePrefix CKQN8P_1_ --outReadsUnmapped Fastx --outSAMtype BAM Unsorted --outSAMattributes NH HI AS nM NM MD --outFilterIntronMotifs RemoveNoncanonical
```

O `@PG` informa STAR `2.7.11b` e samtools `1.21`. O arquivo local de métodos informa samtools `1.22.1`: preservar essa diferença de proveniência.

**Os caminhos e nomes dessa command line pertencem ao processamento do fornecedor.** `CKQN8P_1_filtered.fastq.gz`, o executável `/opt/conda/bin/STAR-avx2` e o índice citado não estão automaticamente presentes na pasta local. A command line é evidência a consultar, não um comando diretamente executável com os caminhos atuais.

Não foram recuperadas command lines de UMIcollapse ou featureCounts nos headers. O nome do índice sugere GRCr8, release 114 e ERCC; uma referência pública compatível foi preparada em `reference/`, com validação descrita na seção 8.

## 5. Matriz de expressão fornecida pela Plasmidsaurus

Caminho:

```text
Raw_Data/CKQN8P_results/CKQN8P-expression-matrix.tsv
```

Tamanho: **11588608 bytes**. Estrutura: **43452 linhas de dados × 35 colunas**, além do cabeçalho. Há três colunas de anotação e duas colunas numéricas para cada uma das 16 amostras.

Esta é a **matriz vendor destinada ao benchmark definido no protocolo**. Não é uma matriz independente produzida no Galaxy; essa quantificação ainda será feita.

### Cabeçalho completo e ordem real

```tsv
gene_id	gene_name	gene_biotype	CKQN8P_10_cpm	CKQN8P_10_count	CKQN8P_11_cpm	CKQN8P_11_count	CKQN8P_12_cpm	CKQN8P_12_count	CKQN8P_13_cpm	CKQN8P_13_count	CKQN8P_14_cpm	CKQN8P_14_count	CKQN8P_15_cpm	CKQN8P_15_count	CKQN8P_16_cpm	CKQN8P_16_count	CKQN8P_1_cpm	CKQN8P_1_count	CKQN8P_2_cpm	CKQN8P_2_count	CKQN8P_3_cpm	CKQN8P_3_count	CKQN8P_4_cpm	CKQN8P_4_count	CKQN8P_5_cpm	CKQN8P_5_count	CKQN8P_6_cpm	CKQN8P_6_count	CKQN8P_7_cpm	CKQN8P_7_count	CKQN8P_8_cpm	CKQN8P_8_count	CKQN8P_9_cpm	CKQN8P_9_count
```

| Campo | Estrutura observada |
|---|---|
| `gene_id` | Texto; 43452 valores únicos, sem duplicação |
| `gene_name` | Texto; pode estar vazio e pode se repetir entre gene IDs |
| `gene_biotype` | Texto; 23 categorias observadas |
| `CKQN8P_<n>_count` | Número real, não negativo; inclui frações |
| `CKQN8P_<n>_cpm` | Número real já convertido para CPM pelo fornecedor |

As amostras estão na ordem textual **10, 11, 12, 13, 14, 15, 16, 1, 2, 3, 4, 5, 6, 7, 8, 9**. Em cada par, a coluna `_cpm` vem antes da `_count`. Selecionar as colunas pelo nome, por exemplo usando a sequência de `vendor_sample_id` do manifesto acrescida de `_count`; não selecionar as primeiras 16 colunas numéricas nem associar condições pela posição.

Exemplo real, reduzido a algumas colunas para mostrar o formato:

```tsv
gene_id	gene_name	gene_biotype	CKQN8P_1_count	CKQN8P_1_cpm	CKQN8P_10_count	CKQN8P_12_count
ENSRNOG00000000001	Arsj	protein_coding	60.0	9.522012402668727	65.0	46.5
ENSRNOG00000000007	Gad1	protein_coding	0.0	0.0	0.0	0.0
```

### Particularidades que o leitor da matriz precisa suportar

- **18645 linhas têm `gene_name` vazio.** Isso não equivale a ausência de contagem ou de `gene_id`.
- **234 símbolos não vazios ocorrem em mais de uma linha.** Não usar símbolo como chave única, não agregar linhas automaticamente por símbolo e não perder genes ao converter símbolos em row names.
- **54780 células de contagem são fracionárias.** Preservar os valores como números reais; não converter a matriz para inteiro.
- Existem **14641 linhas com contagem zero nas 16 amostras**. São zeros numéricos reais.
- Nas colunas `_count`, não foram encontrados valores negativos, ausentes/não finitos na leitura numérica realizada.
- Há **43360 IDs com prefixo `ENSRNOG`** e **92 IDs ERCC**, como `ERCC-00002`. As 92 linhas ERCC estão anotadas como `gene_biotype=transgene`.
- As duas categorias mais numerosas são `protein_coding` (22016 linhas) e `lncRNA` (16149). Também há pseudogenes, snoRNA, snRNA, rRNA, miRNA e outros biotipos; não assumir que toda linha representa um gene protein-coding.
- Empiricamente, as colunas `_cpm` correspondem a `count / sum(count da amostra) * 1e6`, com diferença numérica máxima de aproximadamente `2.2e-11` na conferência. Não interpretar essas colunas como fatores TMM armazenados nem fornecê-las como contagens brutas.

### Observação de anotação diretamente relevante ao alvo

A busca textual por `bclaf` em `gene_id` e `gene_name` encontrou somente:

```tsv
gene_id	gene_name	gene_biotype
ENSRNOG00000005135	Bclaf3	protein_coding
```

Não foi encontrada uma linha com símbolo `Bclaf1`. **Essa observação não autoriza renomear `Bclaf3` para `Bclaf1` nem declarar que o gene alvo está ausente.** O `bclaf1_gene_id` do projeto continua `TO_CONFIRM`; não deve ser preenchido pelo código por aproximação de nome.

## 6. Tabelas técnicas do fornecedor

### 6.1 CSV agregado de mapeamento

```text
Raw_Data/CKQN8P_results/CKQN8P-mapping-stats-reads.csv
```

**16 linhas × 4 colunas.** O primeiro campo do cabeçalho está vazio. Cabeçalho e primeira linha reais:

```csv
,Uniquely Mapped,Multi-mapped,Unmapped
1__shCT_CT_rep_1_,13802226,1522365,4305430
```

A primeira coluna contém os rótulos vendor apresentados na seção 2; as outras três contêm números de reads. Renomear explicitamente a primeira coluna, por exemplo para `vendor_label`, depois de ler. As demais colunas têm espaços e hífen: preservar os nomes ou registrar seu mapeamento ao padronizá-los.

Este CSV não traz uma coluna própria de `Input Reads`. Uma porcentagem calculada usando a soma dessas três categorias deve carregar a informação desse denominador.

### 6.2 TSV de mapeamento por amostra

Diretório:

```text
Raw_Data/CKQN8P_results/CKQN8P_mapping-stats/
```

Nome: o mesmo nome-base do FASTQ, substituindo `.fastq.gz` por `.tsv`. Exemplo:

```text
Raw_Data/CKQN8P_results/CKQN8P_mapping-stats/CKQN8P_1_1__shCT_CT_rep_1_.tsv
```

Formato **longo**, com duas colunas `Metric` e `Value`; não é uma tabela gene × amostra. Conteúdo completo do arquivo da amostra 1:

```tsv
Metric	Value
Input Reads	19713741
Mapped Reads	15324591
Unmapped Reads	4305430
Unique Mapped Reads	13802226
Multiple Mapped Reads	1522365
Mapping Rate	77.7355804765823
Dedup Mapped Reads	8190609
Dedup Unmapped Reads	0
Dedup Uniquely Mapped Reads	7336504
Dedup Multi Mapped Reads	854105
Dedup Mapped Reads Rate	41.54771537274432
```

`Value` mistura contagens inteiras e porcentagens decimais. Os dois campos com `Rate` estão expressos em porcentagem no exemplo. Ler `Metric` como texto e pivotar as métricas explicitamente se for necessária uma linha por amostra.

**Diferença real entre fontes:** para a amostra 1, o FASTQ contém `20298921` reads; o TSV declara `Input Reads=19713741`; as três categorias do CSV somam `19630021`. Por isso a taxa `77.735580...` do TSV difere de `78.067114...`, calculada sobre a soma do CSV. Não sobrescrever uma fonte com a outra nem tratar esses denominadores como equivalentes. O estágio/filtro responsável por toda a diferença ainda não foi estabelecido.

### 6.3 CSV de genes detectados por biotipo

```text
Raw_Data/CKQN8P_results/CKQN8P-gene-biotype-5plus_reads-summary.csv
```

**16 linhas × 13 colunas**, incluindo a primeira coluna sem nome. Cabeçalho e exemplo:

```csv
,protein_coding,lncRNA,processed_pseudogene,snoRNA,snRNA,rRNA,Other,tRNA,transgene,miRNA,ribozyme,vault_RNA
1__shCT_CT_rep_1_,11670,1078,72,63,25,12,8,10,6,6,0,0
```

É um **resumo de número de genes detectados com pelo menos cinco reads/contagens segundo o relatório**, agrupados por biotipo. Não é uma matriz de contagem gênica nem número de reads por biotipo. As categorias foram resumidas pelo fornecedor: por exemplo, aparecem `Other` e `tRNA`, enquanto a matriz tem categorias mais específicas. Não pressupor correspondência literal entre todos os biotipos dos dois arquivos.

## 7. HTML, PNG e dados embutidos no MultiQC

| Caminho relativo a `Raw_Data/CKQN8P_results/` | Conteúdo |
|---|---|
| `CKQN8P-multiqc-report.html` | Relatório agregado, com dados estruturados embutidos |
| `CKQN8P_per-sample-multiqc-report/<nome-base>.html` | 16 relatórios individuais |
| `CKQN8P-pca-scatter.html` | Visualização de PCA do fornecedor |
| `CKQN8P-correlation-heatmap.png` | Imagem de correlação, não tabela numérica |
| `CKQN8P-gene-biotype-5plus_reads.html` | Visualização do resumo de biotipos |
| `CKQN8P-methods.txt` | Texto de métodos e versões registrado no lote |

Exemplo do caminho de um relatório individual:

```text
Raw_Data/CKQN8P_results/CKQN8P_per-sample-multiqc-report/CKQN8P_1_1__shCT_CT_rep_1_.html
```

Os HTML individuais são relatórios **MultiQC**; não assumir que sejam ZIPs do FastQC nem que existam arquivos auxiliares `fastqc_data.txt` entregues separadamente. Também não foi fornecido um diretório `multiqc_data/` separado neste pacote.

### Como os dados do HTML agregado estão armazenados

Foi encontrada uma tag com a seguinte estrutura:

```html
<script type="text/plain" id="mqc_compressed_plotdata">...</script>
```

Seu conteúdo é **base64 → gzip → JSON**. Não é necessário executar JavaScript para ler os dados. Depois da descompressão, o JSON possui estas chaves:

```text
qualimap_gene_coverage_profile
qualimap_genomic_origin
rseqc_read_distribution_plot
rseqc_infer_experiment_plot
featureCounts_assignment_plot
star_summary_table
star_alignment_plot
fastqc_per_base_sequence_quality_plot
fastqc_per_sequence_quality_scores_plot
fastqc_per_sequence_gc_content_plot
fastqc_per_base_n_content_plot
fastqc_sequence_length_distribution_plot
fastqc_overrepresented_sequences_plot
fastqc_top_overrepresented_sequences_table
fastqc-status-check-heatmap
general_stats_table
```

Cada entrada descreve um gráfico/tabela e inclui campos como `plot_type`, `layout`, `datasets` e `pconfig`. **As estruturas de `datasets` variam conforme o tipo de gráfico.**

Nos gráficos `rseqc_infer_experiment_plot` e `featureCounts_assignment_plot`:

```text
JSON[plot_key]["datasets"][0]["samples"]          → lista de nomes das amostras/séries
JSON[plot_key]["datasets"][0]["cats"]             → lista de categorias
JSON[plot_key]["datasets"][0]["cats"][k]["name"]  → nome da categoria
JSON[plot_key]["datasets"][0]["cats"][k]["data"]  → valores na ordem de samples
... ["data_pct"]                                → percentuais, quando disponíveis
```

É necessário associar `samples[j]` a `cats[k]["data"][j]`. Os vetores aparecem em ordem **16, 15, …, 1** nesses dois gráficos, e os nomes diferem entre módulos:

- RSeQC usa `CKQN8P_1`, …, `CKQN8P_16`.
- featureCounts usa `CKQN8P_1_dedup`, …, `CKQN8P_16_dedup`.

Em RSeQC, as categorias são `Sense`, `Antisense`, `Undetermined`; os valores de `data` já são percentuais e `data_pct` está vazio. Para a amostra 1: aproximadamente `87.34`, `4.60` e `8.06`. Esses são resultados empíricos **do fornecedor**, não uma medição independente feita pelo código novo.

No gráfico de featureCounts, a amostra `CKQN8P_1_dedup` apresenta:

| Categoria exata | `data` | `data_pct`, aproximadamente |
|---|---:|---:|
| `Assigned` | 7157816 | 71.7541 |
| `Unassigned: Mapping Quality` | 722660 | 7.2444 |
| `Unassigned: No Features` | 2082951 | 20.8807 |
| `Unassigned: Overlapping Length` | 12050 | 0.1208 |

A presença dessas categorias não informa, sozinha, os limiares de qualidade ou de sobreposição usados no comando original. Os valores também não devem ser equiparados automaticamente à soma das contagens fracionárias da matriz ou ao número de reads do BAM.

### Tabela de estatísticas gerais do MultiQC

Em `general_stats_table["datasets"][0]`, há campos:

```text
metrics
header_by_metric
violin_value_by_sample_by_metric
scatter_value_by_sample_by_metric
all_samples
dt
```

Exemplo de acesso lógico a uma métrica:

```text
violin_value_by_sample_by_metric["qualimap_rnaseq-reads_aligned"]["CKQN8P_1_dedup"]
```

Esse valor é `8.190609`, expresso em **milhões**, conforme o cabeçalho da métrica. Outros gráficos usam contagens absolutas; não aplicar uma unidade única a todos os módulos. O campo `header_by_metric` traz descrição e sufixo/unidade de cada métrica.

A tabela geral tem **48 séries**, correspondentes a nomes básicos, `_filtered` e `_dedup`. O conjunto continua tendo **16 amostras rotuladas**, não 48; sua independência biológica ainda precisa ser confirmada. Preservar o estágio de processamento como informação separada ao juntar os nomes.

## 8. Referência pública preparada e validada

Os arquivos abaixo existem e foram validados em 06/09/2026. Seus caminhos são relativos à raiz do projeto, assim como todos os caminhos deste mapa.

| Arquivo | Estrutura e finalidade |
|---|---|
| `reference/GRCr8_Ensembl114_ERCC.fa` | FASTA não comprimido, 2897183114 bytes, 169 sequências, 2849680248 bases; ID é o primeiro token depois de `>` |
| `reference/GRCr8_Ensembl114_ERCC.gtf` | GTF não comprimido, 609694372 bytes; nove campos tabulados; coordenadas inclusivas de base 1 |
| `reference/GRCr8_Ensembl114_ERCC.transcripts.bed` | 95564 linhas, BED12 sem cabeçalho; uma linha por transcrito; início base 0 e fim exclusivo |
| `reference/gene_annotation.tsv` | 43452 linhas; cabeçalho `gene_id`, `gene_symbol`, `gene_biotype`; ERCC classificados como `transgene` nessa tabela auxiliar |
| `reference/reference_sequences.tsv` | 169 linhas; `sequence_id`, `length`, `class`; classes `rat` e `ERCC` |
| `reference/checksums.tsv` | `path`, `size_bytes`, `sha256`, relativos à raiz do projeto |
| `reference/validation.json` | Fontes, hashes, comparações dos 16 dicionários BAM, estrutura do GTF e limites da validação |
| `reference/STATUS.txt` | `COMPLETE` quando a preparação terminou sem erro |

Fontes preservadas em `reference/sources/`: `Rattus_norvegicus.GRCr8.dna.toplevel.fa.gz`, `Rattus_norvegicus.GRCr8.114.gtf.gz`, `ERCC92.zip`, `ERCC92.fa`, `ERCC92.gtf` e os dois arquivos de CHECKSUMS do Ensembl. Os URLs exatos e hashes estão em `validation.json` e na ficha `GALAXY_PARAMETERS.md`.

A referência combina 77 sequências do rato com 92 ERCC. Seus nomes e comprimentos coincidem com os dicionários de todos os BAMs mapeados. A sequência exata do FASTA vendor não foi disponibilizada, portanto não foi demonstrada identidade nucleotídica com ele. O GTF usa 118 das 169 sequências: uma sequência sem feature anotada não representa, por si só, incompatibilidade.

Os nove campos do GTF são `seqname`, `source`, `feature`, `start`, `end`, `score`, `strand`, `frame`, `attributes`. Linhas iniciadas por `#` são comentários. O último campo contém atributos como `gene_id "..."; transcript_id "...";`, e não deve ser separado em colunas por espaços. Nem toda linha tem `transcript_id`: registros do tipo `gene` são um exemplo.

Tipos e número de registros observados no GTF combinado:

| `feature` | Registros |
|---|---:|
| `gene` | 43360 |
| `transcript` | 95472 |
| `exon` | 730944 |
| `CDS` | 559387 |
| `start_codon` | 48837 |
| `stop_codon` | 50948 |
| `five_prime_utr` | 69704 |
| `three_prime_utr` | 51188 |
| `Selenocysteine` | 23 |

Os ERCC são representados por exons no GTF fornecido pela Thermo Fisher; por isso 43452 gene IDs não significam 43452 linhas do tipo `gene`. As 51188 features `three_prime_utr` foram conferidas quanto à inclusão nos exons do respectivo transcrito.

O BED12 tem, nessa ordem: `chrom`, `chromStart`, `chromEnd`, `name`, `score`, `strand`, `thickStart`, `thickEnd`, `itemRgb`, `blockCount`, `blockSizes`, `blockStarts`. `name` é o `transcript_id`; `blockSizes` e `blockStarts` são listas separadas por vírgula dentro da célula; os inícios dos blocos são relativos a `chromStart`. `thickStart=thickEnd=chromStart`: o arquivo representa a estrutura exônica para RSeQC, sem codificar CDS espesso. Não convertê-lo para GTF somando 1 a todas as colunas indiscriminadamente.

A busca por Bclaf no GTF público também retornou apenas `ENSRNOG00000005135 / Bclaf3`. O gene ID do alvo experimental permanece pendente. A disponibilidade da referência não resolveu automaticamente essa identidade.

## 9. Pacote pequeno preparado para o Galaxy

### Metadados e upload

| Arquivo | Conteúdo |
|---|---|
| `galaxy/upload_manifest.tsv` | `history`, `dataset_name`, `local_path`, `datatype`, `purpose`; lista de arquivos a carregar, sem dados binários embutidos |
| `galaxy/metadata/samples_frozen_v1.tsv` | Cópia idêntica de `config/samples.tsv`, com seus dez campos e 16 amostras |
| `galaxy/metadata/manifest_freeze.json` | Caminho, SHA-256, número de amostras e situação da revisão experimental |
| `galaxy/metadata/samples_galaxy.tsv` | Duas colunas, `sample_id` e `group`, 16 linhas na ordem numérica |
| `galaxy/metadata/contrasts_named.tsv` | Cópia de `config/contrasts.tsv`; nomes, quatro coeficientes, expressão e interpretação do sinal |
| `galaxy/metadata/contrasts_galaxy.tsv` | Uma coluna chamada `contrast`, com cinco expressões algébricas e sem espaços; formato do campo Contrasts File do wrapper IUC |
| `galaxy/input_checksums.tsv` | `path`, `size_bytes`, `sha256`; hashes das tabelas preparadas |
| `galaxy/tool_versions.tsv` | `tool_name`, `version`, `tool_id`, `server`, `checked_at_utc`, `schema_path`, `schema_sha256` |
| `galaxy/preparation.json` | Proveniência da extração do MultiQC; inclui hashes do HTML, manifesto e script |

**A primeira coluna de `config/contrasts.tsv` contém nomes; a primeira coluna de `contrasts_galaxy.tsv` contém expressões.** São interfaces distintas. O arquivo de fatores contém somente grupo, sem tratar `replicate` ou `batch=TO_CONFIRM` como covariável automaticamente.

Os cinco nomes de contraste estão em `contrasts_named.tsv` e continuam sendo:

```text
DOX_in_shCT
shBclaf1_minus_shCT_at_CT
shBclaf1_minus_shCT_at_DOX
DOX_in_shBclaf1
interaction_shBclaf1_minus_shCT_DOX_response
```

### Benchmark

Em `galaxy/vendor_benchmark/` há cópias byte a byte de:

```text
CKQN8P-expression-matrix.tsv
CKQN8P-mapping-stats-reads.csv
CKQN8P-gene-biotype-5plus_reads-summary.csv
```

As estruturas são as descritas nas seções 5 e 6. Os originais permanecem em `Raw_Data/`. Também foram geradas estas tabelas:

| Arquivo | Cabeçalho exato e unidades |
|---|---|
| `vendor_strandedness.tsv` | `sample_id`, `group`, `sense_pct`, `antisense_pct`, `undetermined_pct`, `vendor_dominant_label`, `independent_confirmation`; 16 linhas, percentuais 0–100 |
| `vendor_mapping_per_sample.tsv` | `sample_id`, `metric`, `value`, `unit`, `source_path`; formato longo, 11 métricas × 16 amostras; `unit=reads` ou `percent` |
| `vendor_pilot_baseline.tsv` | `sample_id`, `group`, `raw_fastq_reads`, `vendor_input_reads_tsv`, `vendor_mapped_reads_tsv`, `vendor_mapping_rate_pct_tsv`, `vendor_dedup_mapped_reads_tsv`, `vendor_featurecounts_assigned`; 16 linhas |
| `vendor_featurecounts_assignment.tsv` | `sample_id`, `series`, `category`, `records`; formato longo, quatro categorias × 16 amostras; nomes de categoria preservados |

Os percentuais de Sense variam de 84,78 a 88,14; Antisense, de 2,98 a 4,66. Somatórios podem diferir de 100 em 0,01 por arredondamento do relatório. `independent_confirmation=PENDING` em todas as linhas. A coluna `records` preserva os valores de assignment do MultiQC; não implica que sejam moléculas distintas. Nada dessas tabelas é resultado do processamento independente no Galaxy.

## 10. Auditorias preservadas, configurações e futuras saídas

| Caminho | Conteúdo |
|---|---|
| `audit/inventory/` | Inventário integral `initial_validated`: `file_inventory.tsv`, `fastq_metrics.tsv`, relatório, log, `checksums.tsv` e JSON de proveniência |
| `audit/vendor_reference/` | Auditoria `reference_verified`: dicionários, programas, comandos STAR/samtools, exemplos BAM e headers completos |
| `audit/vendor_baseline/` | Baseline técnico anterior; não inclui concordância com contagens independentes |
| `audit/galaxy_tools/` | Formulários públicos consultados no Main e fontes técnicas usadas para conferir limitações |
| `config/samples.tsv` | Manifesto fonte atual |
| `config/contrasts.tsv` | Cinco contrastes nomeados e pesos |
| `config/galaxy.yaml` | Configuração atual do destino e referências; não é workflow Galaxy importável |
| `metadata/experiment_metadata.yaml` | Metadados experimentais; campos desconhecidos permanecem explícitos |
| `metadata/review_status.tsv` | Revisões do experimento/processamento, sem aprovações inventadas |
| `metadata/galaxy_run_record.tsv` | Template para IDs dos histories/jobs e versões efetivamente executadas |
| `metadata/galaxy_pilot_review.tsv` | Template do benchmark e decisão do piloto |
| `metadata/reorganization.tsv` | Registro de movimentações e documentos removidos |
| `galaxy/workflows/` | Local reservado para workflows `.ga` exportados depois da validação no Galaxy |
| `galaxy/exports/` | Local reservado para resultados reais exportados do Galaxy |
| `archive/local_pipeline/` | Scripts/ambientes/testes e tentativas anteriores fora do fluxo ativo |

O inventário tem 104 arquivos e 16 linhas de métricas FASTQ. Seu arquivo de checksums contém 55 entradas: 16 FASTQ, 32 BAMs e sete arquivos de configuração/metadados. Esses hashes registram os arquivos **na data da auditoria**, antes de atualizações de metadados e da reorganização; não usá-los como validação automática de metadados atuais. A validação integral de FASTQ não equivale à validação integral dos alinhamentos BAM.

Na auditoria BAM, `reference_dictionary.tsv` tem 2704 linhas e colunas `sample_id`, `role`, `reference_sequence`, `length`; `vendor_programs.tsv` tem 48 registros com `sample_id`, `role`, `ID`, `PN`, `VN`, `PP`, `CL`. Os BAMs foram amostrados nos primeiros 1000 registros. `bam_read_examples.tsv` usa `pos_1based` e guarda campos JSON (`umi_tags`); ler TSV com tratamento de aspas antes de interpretar o JSON.

**Ainda não existem contagens independentes, DEGs reais nem um workflow Galaxy validado neste projeto.** Não usar arquivos de `archive/local_pipeline/results/validation/` como dados biológicos: contêm simulações com os mesmos nomes de amostras.

A interface de uma futura matriz independente deve ser `gene_id` mais 16 colunas `CKQN8P_1` … `CKQN8P_16`, sem `_count` ou `_cpm`, preservando frações. A anotação correspondente deve usar `gene_symbol` (a matriz vendor usa `gene_name`). Os caminhos antigos `results/07_counts/`, scripts R 09/10 e bibliotecas `env/` pertencem ao fluxo arquivado, não à execução atual no Galaxy.

Para escrever código ou configurar o Galaxy, usar este mapa em conjunto com `GALAXY_PARAMETERS.md` e o protocolo científico. A ferramenta gráfica edgeR consultada no Main usa v3.36.0; a rota para manter `filterByExpr` e QL v4 é RStudio dentro do Galaxy, conforme a ficha. Não preencher automaticamente batch, pareamento, dose, duração ou gene ID do alvo.
