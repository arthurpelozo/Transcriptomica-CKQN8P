# CKQN8P — ficha de execução no Galaxy Main

Servidor escolhido: **https://usegalaxy.org**. Ferramentas e formulários consultados em **06/09/2026**, sem acessar conta ou iniciar jobs. Esta ficha adapta a execução ao Galaxy; as perguntas científicas continuam no [protocolo](docs/PROTOCOL.md). O [mapa dos dados](docs/DATA_MAP.md) descreve os arquivos.

## 1. O que está pronto e o que depende do experimento

| Item | Situação |
|---|---|
| Associação entre FASTQ e amostras | 16 IDs conferidos; cópia congelada e SHA-256 em `galaxy/metadata/` |
| Integridade dos FASTQ | Validação integral anterior concluída; 314814228 reads |
| Referência combinada | Arquivos e resultado da validação em `reference/`; aceitar apenas `STATUS.txt=COMPLETE` e `validation.json.status=PASS` |
| Strandedness vendor | Extraída para as 16 amostras em `galaxy/vendor_benchmark/vendor_strandedness.tsv` |
| Benchmark vendor | Arquivos pequenos e métricas por amostra preparados em `galaxy/vendor_benchmark/` |
| Independência, pareamento, batch | **Pendentes de informação do laboratório**, antes do modelo final |
| Dose, duração e veículo | Pendentes; DOX significa **doxorrubicina** |
| Strandedness independente | Será medida no Galaxy; não foi inferido um `-s` definitivo |
| Processamento independente e cinco testes | Ainda não executados |

Congelar o manifesto significa preservar uma versão dos arquivos. Isso **não confirma** a independência biológica das réplicas nem converte `TO_CONFIRM` em um batch real.

## 2. Histories e upload

Criar os quatro histories abaixo. A lista exata de datasets, nomes e arquivos locais está em [galaxy/upload_manifest.tsv](galaxy/upload_manifest.tsv). Os FASTQ e BAMs originais continuam em `Raw_Data/`; não há uma segunda cópia dos FASTQ no pacote Galaxy.

| History | O que carregar |
|---|---|
| `CKQN8P_01_RAW` | 16 FASTQ e `galaxy/metadata/samples_frozen_v1.tsv` |
| `CKQN8P_02_REFERENCE` | FASTA e GTF combinados, BED12 de transcritos e tabela de anotação gênica |
| `CKQN8P_03_VENDOR_BENCHMARK` | Matriz, CSV de mapeamento, CSV de biotipos e TSV de métricas extraídas |
| `CKQN8P_04_ANALYSIS` | Cópias dos datasets de entrada necessários, metadados estatísticos e outputs dos jobs |

Passos:

1. No history RAW, usar **Upload Data → Choose local files** e selecionar os FASTQ indicados no manifesto. Manter o conteúdo comprimido; usar o tipo `fastqsanger.gz` quando solicitado.
2. Dar a cada dataset o nome canônico **`CKQN8P_1` … `CKQN8P_16`**, conferindo a correspondência com o manifesto. Alterar o nome do dataset não é alterar os headers das reads.
3. Para a etapa das 16 amostras, criar uma coleção do tipo **list**, com um elemento por amostra e os mesmos 16 IDs. Não criar uma coleção de pares.
4. Subir FASTA como `fasta`, GTF como `gtf`, BED de transcritos como `bed12` e TSV como `tabular`. O BED12 não tem cabeçalho; os TSV têm.
5. Manter os CSV como `csv`. Se uma ferramenta exigir TSV, converter explicitamente o delimitador, preservando o primeiro campo sem nome como identificador vendor.
6. Copiar os datasets necessários para ANALYSIS usando a opção de copiar datasets entre histories. Manter RAW e REFERENCE identificáveis como fontes.

O BAM vendor não está na lista de upload inicial. O relatório HTML MultiQC original permanece disponível localmente; seus dados necessários já foram extraídos. Registrar os IDs/URLs dos histories em `metadata/galaxy_run_record.tsv` quando forem criados. Não inserir credenciais nesse arquivo.

## 3. Referência: arquivos que devem ser usados juntos

| Arquivo local | Uso |
|---|---|
| `reference/GRCr8_Ensembl114_ERCC.fa` | Genoma do rato e sequências ERCC para STAR |
| `reference/GRCr8_Ensembl114_ERCC.gtf` | Anotação correspondente para STAR e featureCounts |
| `reference/GRCr8_Ensembl114_ERCC.transcripts.bed` | Modelo de transcritos para RSeQC Infer Experiment |
| `reference/gene_annotation.tsv` | Associação `gene_id`, `gene_symbol`, `gene_biotype` |
| `reference/reference_sequences.tsv` | Nomes, comprimentos e classificação rato/ERCC |
| `reference/validation.json` | Fontes, checksums dos downloads, validações e limitações |
| `reference/checksums.tsv` | SHA-256 dos arquivos preparados |

Fontes: [FASTA GRCr8, Ensembl 114](https://ftp.ensembl.org/pub/release-114/fasta/rattus_norvegicus/dna/Rattus_norvegicus.GRCr8.dna.toplevel.fa.gz), [GTF completo, Ensembl 114](https://ftp.ensembl.org/pub/release-114/gtf/rattus_norvegicus/Rattus_norvegicus.GRCr8.114.gtf.gz) e [ERCC92 da Thermo Fisher](https://assets.thermofisher.com/TFS-Assets/LSG/manuals/ERCC92.zip).

Foi escolhido o FASTA **`dna.toplevel`**, não cDNA, sequência mascarada nem apenas os cromossomos principais. A validação exige a correspondência dos **169 nomes e comprimentos** com cada um dos 16 BAMs vendor: 77 sequências do rato e 92 ERCC. Isso inclui `MT` e scaffolds, além de `1…20,X,Y`, sem adicionar `chr`.

O script também verifica os `CHECKSUMS` oficiais do Ensembl (BSD sum), CRC do gzip/ZIP, IDs únicos no FASTA e coordenadas do GTF dentro das sequências. O GTF ERCC original é preservado; a tabela auxiliar de genes classifica seus IDs como `transgene`. O BED12 deriva dos exons por `transcript_id`, com início em base 0 e fim exclusivo. FASTA/GTF foram obtidos de fontes públicas: nomes e comprimentos iguais aos BAMs **não demonstram identidade nucleotídica com o FASTA privado do fornecedor**.

Não construir índice STAR localmente. A opção de referência do history do wrapper STAR cria um índice temporário no Galaxy; fornecer **os dois arquivos combinados**, evitando misturar GRCr8+ERCC com um GTF de outra montagem. [Referências customizadas no Galaxy](https://training.galaxyproject.org/training-material/faqs/galaxy/reference_genomes_custom_genomes.html).

## 4. Ferramentas disponíveis no servidor escolhido

Os IDs completos e versões estão em [galaxy/tool_versions.tsv](galaxy/tool_versions.tsv); os formulários consultados estão em `audit/galaxy_tools/`. Selecionar a versão no menu da ferramenta antes de preencher os parâmetros. A disponibilidade foi conferida pela [API pública do Galaxy Main](https://usegalaxy.org/api/tools?in_panel=false); não houve execução de teste no servidor.

| Ferramenta | Versão do wrapper escolhida/verificada | Observação |
|---|---|---|
| FastQC | `0.74+galaxy1` | Este número é do wrapper Galaxy |
| fastp | `0.24.0+galaxy4` | Mantém a versão principal descrita pelo fornecedor |
| RNA STAR | `2.7.11b+galaxy1` | Mesma versão STAR recuperada dos headers |
| UMI-tools deduplicate | `1.1.6+galaxy0` | Substitui UMIcollapse; mudança metodológica registrada |
| Infer Experiment | `5.0.3+galaxy0` | Versão disponível; vendor descreve RSeQC 5.0.4 |
| featureCounts | `2.1.1+galaxy1` | Subread 2.1.1 |
| MultiQC | `1.35+galaxy2` | Vendor descreve 1.32; não disponível nessa versão no Main consultado |
| edgeR, ferramenta gráfica | `3.36.0+galaxy7` | **Não implementa integralmente a configuração estatística prevista** |
| RStudio, ferramenta interativa | `4.6.0+3.23.galaxy0` | Alternativa dentro do Galaxy para executar edgeR v4 |

### Limite concreto da ferramenta gráfica edgeR

A interface oferece fórmula, arquivo de contrastes, TMM e teste QL robusto. Contudo, o wrapper consultado usa **edgeR 3.36.0** e filtragem por limiar CPM/counts, enquanto o projeto prevê `filterByExpr` e o QL aprimorado do edgeR v4 (`legacy=FALSE`). Portanto, selecionar apenas “edgeR” no menu não preserva automaticamente essas escolhas. Isso foi conferido no [wrapper IUC](https://github.com/galaxyproject/tools-iuc/blob/main/tools/edger/edger.xml) e no [código R do wrapper](https://github.com/galaxyproject/tools-iuc/blob/main/tools/edger/edger.R).

**Rota estatística para manter o protocolo: RStudio dentro do Galaxy Main**, com edgeR v4 (>=4.2) e versões efetivas registradas por `sessionInfo()`. A presença do RStudio foi verificada, mas a sessão ainda não foi aberta: a versão do pacote instalado deve ser conferida lá. Essa etapa usará código R, embora o processamento e os dados permaneçam no Galaxy. Os scripts R do fluxo local foram arquivados; não estão certificados como executáveis no RStudio Galaxy sem adaptação de caminhos e entradas.

## 5. Checkpoint A: piloto com CKQN8P_1

Copiar somente `CKQN8P_1` e as referências para ANALYSIS. Ao configurar um job, registrar o dataset de entrada, a versão e os parâmetros efetivos. Os campos abaixo distinguem informações **recuperadas do vendor** de **escolhas explícitas para o piloto independente**.

### 5.1 FastQC e fastp

FastQC recebe o FASTQ original. fastp também recebe o **FASTQ original**, não o HTML/ZIP do FastQC. Executar FastQC novamente no FASTQ filtrado. São inspeções antes/depois do mesmo processamento.

No fastp, selecionar Single-end e:

| Campo/opção | Valor para o piloto | Origem |
|---|---|---|
| PolyX tail trimming | Enable | Método vendor |
| PolyX minimum length | `10` | Escolha do piloto; limiar original não recuperado |
| Cut by quality in tail (3′) | Yes | Método vendor |
| Cutting mean quality | `15` | Operacionalização do mínimo Phred informado |
| Cutting window size | `4` | Escolha explícita; janela original desconhecida |
| Qualified quality phred | `15` | Método vendor |
| Unqualified percent limit | `40` | Escolha explícita; original desconhecido |
| N base limit | `5` | Escolha explícita; original desconhecido |
| Length required | `50` | Método vendor |
| Disable adapter trimming | **Yes** | Evita adicionar procedimento não documentado ao piloto primário |
| PolyG tail trimming | Disable | Política explícita; poly-X já está habilitado |
| Cut by quality in front (5′) | No | Sem trimming 5′ adicional |
| Trim front / trim tail fixos | `0` / `0` | Não remover bases fixas |
| Enable unique molecular identifier | **No** | UMI já está no read ID |
| Low complexity filter / base correction | No / No | Sem filtros adicionais |
| HTML report / JSON report | Yes / Yes | Métricas para benchmark |

As opções do formulário foram conferidas no servidor; os [parâmetros do fastp](https://github.com/OpenGene/fastp) descrevem o significado das operações. O texto de métodos vendor não contém a command line do fastp; não classificar os valores escolhidos como parâmetros recuperados.

Conferir alguns headers após o fastp: o primeiro token precisa continuar terminando em `_` seguido de 14 bases. Não usar uma etapa “UMI extract” sobre a sequência biológica e não recortar 14 bases dela.

### 5.2 RNA STAR

| Campo/opção | Valor |
|---|---|
| Single-end or paired-end reads | Single-end |
| Input | FASTQ filtrado pelo fastp |
| Custom or built-in reference genome | Use reference genome from history and create temporary index |
| Select a reference genome | `GRCr8_Ensembl114_ERCC.fa` |
| Build index with/without annotation | Build index with gene-model |
| Gene model | `GRCr8_Ensembl114_ERCC.gtf` |
| Elements for splice junctions | `exon` |
| Length around annotated junctions / `sjdbOverhang` | `93`, escolha do piloto: comprimento máximo observado 94 menos 1 |
| SA pre-indexing string | `14` |
| 2-pass mapping | No |
| Report chimeric alignments | No |
| Read alignment tags | `NH HI AS nM NM MD` |
| MAPQ for unique mappers | **`255`**, explicitamente; o formulário consultado apresenta `60` |
| Exclude records / intron motifs | All alignments across non-canonical junctions (`RemoveNoncanonical`) |
| Multimapping maximum / `outFilterMultimapNmax` | `10` |
| Maximum multimapping alignments output / `outSAMmultNmax` | `-1` |
| Per gene/transcript output | No; as contagens serão feitas após UMI dedup |
| Coverage output | No, neste piloto inicial |

Conservar BAM ordenado por coordenadas, log final de alinhamento e reads não mapeadas fornecidos pelo wrapper. A implementação IUC produz saídas e ordenação próprias; conferir o resumo do job. O comando vendor e os headers completos estão em `audit/vendor_reference/vendor_program_commands.txt` e `audit/vendor_reference/headers/`. [Wrapper RNA STAR](https://github.com/galaxyproject/tools-iuc/blob/main/tools/rgrnastar/rg_rnaStar.xml).

`sjdbOverhang=93`, o uso do GTF durante indexação e os parâmetros de construção do índice são escolhas para a reconstrução: o header contém o nome do índice vendor, mas não seu comando de criação. O valor `255` corresponde ao [padrão STAR 2.7.11b](https://github.com/alexdobin/STAR/blob/2.7.11b/source/parametersDefault) quando não há override; não foi explicitado no `@PG` original. Verificar os parâmetros efetivos do job, inclusive defaults que o Galaxy possa fornecer.

### 5.3 UMI-tools deduplicate

Entrada: BAM STAR ordenado por coordenadas, com índice reconhecido pelo Galaxy.

| Campo/opção | Valor explícito |
|---|---|
| Umi Extract Method | Barcodes contained at end of read / `read_id` |
| Delimiter between read id and UMI | `_` |
| Method used to identify PCR duplicates | **`directional`** |
| Edit distance threshold | `1` |
| BAM tag indicating multimapping | `NH` |
| BAM is paired end | No |
| Minimum mapping quality | `0` |
| How to handle unmapped reads | discard |
| Ignore UMI | No |
| Per gene / per contig / per cell | No / No / No |
| Consider all alignments to a contig together | No |
| Spliced reads are unique | No |
| Soft clip threshold | `4` |
| Use read length when deduping | No |
| Random seed | `20260901` |
| Output UMI statistics / log | Yes / Yes |

O UMI observado tem 14 nt, mas o método `read_id` lê o último campo do nome: não exige um parâmetro de corte de 14 nt. O formulário Galaxy consultado inicia em **`unique`**; selecionar `directional` deliberadamente. A escolha é da reconstrução independente, não uma identificação do algoritmo/limiar original do UMIcollapse. Os métodos agrupam UMIs de maneiras diferentes, conforme a [documentação do UMI-tools](https://umi-tools.readthedocs.io/en/latest/reference/dedup.html).

Não presumir que a troca de programa terá efeito pequeno. Conferir reads retidas, registros primários/secundários, tags `NH` e soma de contagens. Multimapeamento e deduplicação podem interagir; concordância precisa ser medida no piloto.

### 5.4 Confirmação independente de strandedness

Executar **Infer Experiment** no BAM STAR e repetir no deduplicado se houver alteração relevante na composição:

| Campo | Valor |
|---|---|
| Input BAM file | BAM independente do estágio registrado |
| Reference gene model | `GRCr8_Ensembl114_ERCC.transcripts.bed` |
| Number of reads sampled | `200000` |
| Minimum mapping quality | `30` |

Guardar o texto bruto do resultado, além do gráfico MultiQC. Em single-end, a predominância da classe `++,--` indica reads na mesma orientação da anotação; `+-,-+` indica orientação oposta. A ficha só deve receber **Forward (`-s 1`)** ou **Reverse (`-s 2`)** depois de conferir essas classes. Uma biblioteca sem predominância exige investigação antes de escolher `Unstranded`. [RSeQC Infer Experiment](https://rseqc.sourceforge.net/#infer-experiment-py).

Os valores vendor das 16 amostras estão no TSV, usando os rótulos originais: Sense **84,78–88,14%**, Antisense **2,98–4,66%**. Eles orientam a expectativa; o nome de uma série no MultiQC não substitui a interpretação do resultado independente.

### 5.5 featureCounts

Somente após registrar a orientação independente:

| Campo/opção | Valor para o piloto |
|---|---|
| Alignment file | BAM deduplicado pelo UMI-tools |
| Specify strand information | Resultado da etapa anterior: `1` ou `2`; não fixado previamente |
| Gene annotation file | A GFF/GTF file in your history |
| Annotation dataset | `GRCr8_Ensembl114_ERCC.gtf` |
| GFF feature type filter | `exon` |
| GFF gene identifier | `gene_id` |
| On feature level | No, sumarizar por gene |
| Does input have read pairs? | No, single-end |
| Allow reads to map to multiple features | Enabled: multi-mapping reads (`-M`) |
| Assign fractions to multi-mapping reads | Yes (`--fraction`) |
| Multi-overlapping features / `-O` | Não habilitar neste piloto primário |
| Minimum mapping quality | `0`, escolha do piloto; limiar vendor não recuperado |
| Only count primary alignments | No, política explícita para não descartar silenciosamente multi-alignments |
| Ignore reads marked as duplicate | No; usar o resultado da deduplicação UMI |
| Minimum bases of overlap | `1`, escolha do piloto; limiar vendor não recuperado |
| Split alignments | Sem filtro adicional |
| Read extension / reduction | Zero / não reduzir |
| Output format | Gene-ID + read-count (`tabdel_short`) |
| Create gene-length file | Opcional; não é input de contagens do edgeR |

No GTF preparado, **as 51188 features `three_prime_utr` foram verificadas e estão contidas nos exons dos respectivos transcritos**. Usar a união exônica por gene evita tratar a mesma região como observações independentes. A menção vendor a “exons e 3′ UTR” não revela seus flags exatos. A política `-M --fraction`, sem `-O` e com MAPQ/overlap acima, é **uma escolha explícita para validar**, não reprodução comprovada do featureCounts vendor. [Wrapper featureCounts](https://github.com/galaxyproject/tools-iuc/blob/main/tools/featurecounts/featurecounts.xml).

Conservar frações decimais. Conferir se a saída curta tem comentário/cabeçalho antes de juntar amostras; usar `gene_id` como chave, não número da linha. Não transformar valores ausentes de um join em zero sem investigar IDs ausentes.

## 6. Benchmark do piloto e critério para ampliar

Referências observadas para **CKQN8P_1**:

| Métrica vendor | Valor | Fonte/denominador |
|---|---:|---|
| Reads no FASTQ recebido | 20298921 | Inventário integral local |
| Input Reads | 19713741 | TSV individual vendor |
| Mapped Reads | 15324591 | TSV individual vendor |
| Mapping Rate | 77,735580% | Mapped Reads / Input Reads do TSV |
| Mapeadas após deduplicação | 8190609 | TSV individual vendor |
| FeatureCounts Assigned | 7157816 | Gráfico MultiQC; unidades de assignment |
| Soma das três categorias do CSV agregado | 19630021 | Outro denominador, não igual a Input Reads |

Preencher [metadata/galaxy_pilot_review.tsv](metadata/galaxy_pilot_review.tsv) com resultados do piloto. Comparar entradas do mesmo estágio: `Mapped Reads` inclui unique + multi; não comparar 77,74% diretamente com o campo STAR que relata apenas uniquely mapped. O número de registros BAM pode incluir alinhamentos secundários e não equivale automaticamente a reads únicas ou contagens atribuídas a genes.

Para a matriz vendor, selecionar as 16 colunas `_count`, reordenadas pelo manifesto. Comparar o piloto à coluna **`CKQN8P_1_count`** por `gene_id`, mantendo zeros e frações. Separar ERCC dos genes endógenos no resumo; analisar concordância de contagens/logCPM, genes detectados e proporções de biotipos. Não usar os testes de expressão diferencial para escolher parâmetros de processamento.

Não foi estabelecida uma tolerância numérica de equivalência com o fornecedor. A revisão deve considerar conjuntamente integridade dos IDs/UMIs, referências, distribuição de reads, orientação, retenção após dedup e contagens. Diferenças de ferramentas/filtros são registradas; discrepâncias grandes ou não explicadas impedem ampliar automaticamente. Marcar o piloto como revisto somente depois dessa comparação, sem usar correlação alta como aprovação isolada.

## 7. Checkpoint B: 16 amostras e cinco análises

Após revisar o piloto, salvar/extrair o workflow do history e executá-lo sobre a coleção **list de 16 FASTQ**. Conservar os identificadores em todas as coleções. Executar o mesmo conjunto de parâmetros por amostra, incluindo UMI, e conferir strandedness/assignment nas 16.

Fluxo de dados:

```text
FASTQ original ──→ FastQC
      │
      └──→ fastp ──→ FASTQ filtrado ──→ FastQC
                          │
                          └──→ STAR ──→ Infer Experiment
                                 │
                                 └──→ UMI-tools dedup ──→ featureCounts
                                                               │
                                                    matriz gene × 16 amostras
                                                               │
                                                   RStudio no Galaxy / edgeR v4
```

### Entradas e configuração estatística

| Item | Especificação |
|---|---|
| Matriz independente | `gene_id` + 16 colunas numéricas `CKQN8P_1` … `CKQN8P_16`; contagens não normalizadas |
| Metadados mínimos | `galaxy/metadata/samples_galaxy.tsv`: `sample_id`, `group` |
| Anotação | `reference/gene_annotation.tsv`; alinhar por `gene_id` |
| Contrastes com nomes/coeficientes | `galaxy/metadata/contrasts_named.tsv` |
| Expressões compatíveis com wrapper IUC | `galaxy/metadata/contrasts_galaxy.tsv`: uma coluna `contrast` e cinco expressões |
| Universo | Excluir `^ERCC[-_]` da normalização endógena/testes; registrar exclusão |
| Grupos | `shCT_CT`, `shCT_DOX`, `shBclaf1_CT`, `shBclaf1_DOX` |
| Modelo, se independência confirmada | `~ 0 + group`, usando as 16 amostras no mesmo ajuste |
| Filtragem | `edgeR::filterByExpr`, com design, antes de TMM |
| Normalização | TMM |
| Ajuste | QL robusto com edgeR v4; `legacy=FALSE` explicitamente |
| Testes | Cinco chamadas separadas de `glmQLFTest` |
| Critério principal | BH por contraste, FDR < 0,05; sem corte mínimo de logFC |

Em RStudio: importar os datasets independentes, alinhar colunas aos metadados por ID, conferir posto do design e registrar versão/pacotes antes do ajuste. Abrir a ferramenta RStudio não executa esses testes automaticamente. O código estatístico deverá ser adaptado aos datasets do history e validado antes de rodar os dados reais; o código arquivado serve de referência, não de workflow já testado no Galaxy.

| Nome do resultado | Expressão |
|---|---|
| `DOX_in_shCT` | `shCT_DOX-shCT_CT` |
| `shBclaf1_minus_shCT_at_CT` | `shBclaf1_CT-shCT_CT` |
| `shBclaf1_minus_shCT_at_DOX` | `shBclaf1_DOX-shCT_DOX` |
| `DOX_in_shBclaf1` | `shBclaf1_DOX-shBclaf1_CT` |
| `interaction_shBclaf1_minus_shCT_DOX_response` | `(shBclaf1_DOX-shBclaf1_CT)-(shCT_DOX-shCT_CT)` |

O arquivo de contrastes do wrapper tem as expressões na primeira coluna. O arquivo `config/contrasts.tsv` tem nomes na primeira coluna e **não deve ser entregue diretamente nesse campo**. Para código R que mantenha prefixos `group` nas colunas de `model.matrix`, ajustar os nomes do design ou construir os vetores pelo arquivo de coeficientes, sem presumir equivalência de nomes.

Se for confirmado batch ou pareamento, atualizar o modelo antes de executar os cinco testes. O número 1–4 de réplica não constitui automaticamente um bloco. `Bclaf1` continua com ID pendente; não trocar por `Bclaf3` por aproximação textual.

## 8. O que salvar de volta no repositório

- `galaxy/workflows/`: export do workflow `.ga` após revisão do piloto, com versões.
- `galaxy/exports/`: tabelas de QC, benchmark, contagens independentes, design/contrastes, cinco resultados completos, figuras e objetos R produzidos no Galaxy.
- `metadata/galaxy_run_record.tsv`: history, URL/ID, ferramenta, job, versão e referência aos parâmetros registrados.
- `metadata/galaxy_pilot_review.tsv`: observações e decisão do piloto.
- Exportar outputs do RStudio para o history antes de encerrar a sessão, incluindo script executado e `sessionInfo()`; arquivos somente na sessão interativa não substituem datasets persistentes do history.

Para reproduzir apenas a preparação local, os dois scripts didáticos são `scripts/galaxy/prepare_reference.py` e `scripts/galaxy/prepare_inputs.py`. Eles baixam/validam referência e extraem metadados de relatórios existentes; não executam o pipeline RNA-seq local.
