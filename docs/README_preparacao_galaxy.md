# CKQN8P — RNA-seq no Galaxy Main

O processamento e as quatro comparações mais a interação serão realizados no **Galaxy Main (`usegalaxy.org`)**. Este repositório guarda os dados originais, as entradas preparadas e os resultados que serão exportados do Galaxy.

**Comece por [GALAXY_PARAMETERS.md](GALAXY_PARAMETERS.md)**: roteiro de upload, piloto e configuração das ferramentas, conferido no servidor escolhido.

## Documentos ativos

| Documento | Finalidade |
|---|---|
| [GALAXY_PARAMETERS.md](GALAXY_PARAMETERS.md) | Roteiro operacional e parâmetros do piloto |
| [docs/DATA_MAP.md](docs/DATA_MAP.md) | Caminhos, estruturas, colunas e exemplos reais |
| [docs/PROTOCOL.md](docs/PROTOCOL.md) | Protocolo científico original, preservado integralmente |

O protocolo contém instruções antigas de execução local. Para caminhos e execução atual, usar este README, o mapa e a ficha Galaxy. As alterações de ferramentas estão registradas na ficha.

## Estrutura

```text
Raw_Data/                Dados originais; caminhos preservados
config/                  Manifesto, contrastes e configuração Galaxy
metadata/                Metadados, registro de jobs e revisão do piloto
reference/               FASTA, GTF, BED12, anotação, fontes e validação
galaxy/
  metadata/              Manifesto congelado e metadados estatísticos
  vendor_benchmark/      Pacote pequeno de comparação com o fornecedor
  workflows/             Destino dos workflows exportados
  exports/               Destino dos resultados exportados
  upload_manifest.tsv    Arquivos, histories e nomes para upload
  tool_versions.tsv      IDs e versões do Galaxy Main
audit/                   Auditorias finais e formulários Galaxy
scripts/galaxy/          Dois scripts didáticos de preparação
docs/                    Protocolo e mapa dos dados
archive/local_pipeline/  Código, ambientes, testes e registros anteriores
```

## Preparação concluída

- Os 16 FASTQ passaram pela validação integral: **314814228 reads**. Ver [fastq_metrics.tsv](audit/inventory/fastq_metrics.tsv).
- O [manifesto foi congelado](galaxy/metadata/samples_frozen_v1.tsv), com SHA-256. A revisão experimental continua pendente.
- FASTA **GRCr8 + ERCC** e GTF **Ensembl 114 + ERCC** foram obtidos e validados. Os 169 nomes/comprimentos coincidem com os BAMs das 16 amostras. Ver [validation.json](reference/validation.json).
- [Strandedness vendor](galaxy/vendor_benchmark/vendor_strandedness.tsv) foi extraída para as 16 amostras; a orientação independente será confirmada no Galaxy.
- Os arquivos pequenos do fornecedor e tabelas técnicas estão em `galaxy/vendor_benchmark/`. BAMs vendor permanecem locais.

As análises biológicas **ainda não foram executadas**. A preparação não criou histories, realizou uploads nem iniciou jobs na sua conta.

## Próximo passo

Seguir a ficha Galaxy para criar os histories e executar primeiro **CKQN8P_1**. Revisar o benchmark do piloto antes de ampliar para as 16 amostras.

Antes do modelo final, confirmar independência, pareamento e batch em [experiment_metadata.yaml](metadata/experiment_metadata.yaml). DOX significa doxorrubicina; dose e duração permanecem pendentes.

**Adaptação necessária na estatística:** o wrapper gráfico edgeR disponível usa 3.36.0 e não oferece toda a configuração prevista. A ficha indica **RStudio dentro do Galaxy** para manter edgeR v4 e `filterByExpr`. A sessão e o código adaptado ainda precisam ser validados antes dos testes reais.

## Reproduzir a preparação

Os arquivos já estão preparados. Para reconstruí-los, com **Python 3.11+**, executar na raiz:

```powershell
python scripts/galaxy/prepare_reference.py
python scripts/galaxy/prepare_inputs.py
```

O primeiro script reaproveita downloads completos e revalida/monta a referência; não gera índice STAR. O segundo extrai métricas existentes e prepara metadados/benchmark. Ambos usam a biblioteca padrão e não executam o pipeline RNA-seq.

Durante a referência, acompanhar o terminal e `reference/STATUS.txt`. Conclusão válida exige `COMPLETE` e `reference/validation.json` com `status=PASS`.

## Limpeza e histórico

A revisão antiga do protocolo e os relatórios substituídos foram removidos. O mapa foi atualizado e transferido para `docs/DATA_MAP.md`; o protocolo original, para `docs/PROTOCOL.md`. As movimentações/exclusões estão em [reorganization.tsv](metadata/reorganization.tsv).

O material do fluxo local foi **arquivado**, incluindo testes sintéticos e tentativas interrompidas. Seus caminhos antigos não são instruções atuais. As auditorias finais úteis estão em `audit/`; hashes e logs históricos conservam os caminhos registrados à época.
