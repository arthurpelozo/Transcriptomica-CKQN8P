# Auditoria de referência e UMI

BAMs inspecionados: 32; dicionários distintos nos BAMs mapeados: 1.

Índices registrados em @PG: , rattus_norvegicus_GRCr8_114_ERCC.STAR.index.

Cromossomos compatíveis com GRCr8 (GRC/NCBI): 352/352. Comparação de nomes/comprimentos, não de sequência; não identifica o GTF exato.

Os headers, comandos literais, dicionários e exemplos estão nos TSV/SAM desta pasta. A inspeção lê apenas um prefixo dos alinhamentos; não substitui samtools quickcheck/stats.

Gate 1: REVIEW. O nome do índice é evidência de assembly/release, mas não fornece o FASTA/GTF original nem seus checksums. Referências ERCC devem ser preservadas na reprodução técnica; sua presença não comprova spike-in experimental.

O sufixo nucleotídico do QNAME é candidato a UMI. Confirmar o comando de UMIcollapse, regra de agrupamento e distância antes da deduplicação. Ausência de tags em um prefixo não comprova ausência no BAM inteiro. Nenhum parâmetro foi aprovado automaticamente.
