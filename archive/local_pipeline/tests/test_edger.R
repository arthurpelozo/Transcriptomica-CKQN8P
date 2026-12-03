# Synthetic independent data validate model algebra, input checks and both CLI stages.
# Nothing in Raw_Data is read as expression input. Fixtures are labelled SYNTHETIC.
if (.Platform$OS.type == 'windows') invisible(Sys.setlocale('LC_CTYPE', 'English_United States.utf8'))
options(stringsAsFactors = FALSE)
set.seed(20260901)
script <- sub('^--file=', '', grep('^--file=', commandArgs(), value = TRUE)[1])
root <- normalizePath(file.path(dirname(script), '..'), winslash = '/', mustWork = TRUE)
source(file.path(root, 'scripts/R/common.R'), encoding = 'UTF-8')
need_packages()
expect_error <- function(expr) stopifnot(inherits(tryCatch(force(expr), error = identity), 'error'))
metadata <- validate_samples(read_tsv(file.path(root, 'config/samples.tsv')))
ct <- read_tsv(file.path(root, 'config/contrasts.tsv'))
cfg <- yaml::read_yaml(file.path(root, 'config/analysis.yaml'))
model <- build_design(metadata, ct)
stopifnot(all(model$contrasts[,5] == model$contrasts[,4] - model$contrasts[,1]))
bad <- metadata; bad$sample_id[2] <- bad$sample_id[1]; expect_error(validate_samples(bad))
bad <- ct; bad[5,2:5] <- -as.numeric(bad[5,2:5]); expect_error(build_design(metadata, bad))

dir.create(file.path(root, 'results/validation'), recursive=TRUE, showWarnings=FALSE)
testroot <- tempfile('CKQN8P_SYNTHETIC_', tmpdir=file.path(root, 'results/validation')); dir.create(testroot)
for (folder in c('scripts/R','config','metadata','results/07_counts')) dir.create(file.path(testroot, folder), recursive=TRUE)
file.copy(list.files(file.path(root,'scripts'), '[.]R$', full.names=TRUE), file.path(testroot,'scripts'))
file.copy(file.path(root,'scripts/R/common.R'), file.path(testroot,'scripts/R'))
file.copy(list.files(file.path(root,'config'), full.names=TRUE), file.path(testroot,'config'))
file.copy(file.path(root,'metadata/experiment_metadata.yaml'), file.path(testroot,'metadata'))
review <- read_tsv(file.path(root,'metadata/review_status.tsv'))
review$status <- 'PASS'; review$reviewer <- 'SYNTHETIC_TEST_ONLY'
write_tsv(review, file.path(testroot,'metadata/review_status.tsv'))
ngenes <- 1200
means <- matrix(100, ngenes, 16)
# Positive interaction genes: DOX effect only in shBclaf1; negative: only in shCT.
means[1:50, metadata$group == 'shBclaf1_DOX'] <- 800
means[51:100, metadata$group == 'shCT_DOX'] <- 800
# Shared DOX and baseline construct effects validate the four simple contrasts.
means[101:150, metadata$dox == 'DOX'] <- 500
means[151:200, metadata$construct == 'shBclaf1'] <- 500
counts <- matrix(rnbinom(length(means), mu=as.vector(means), size=20), ngenes,16) + 0.25
rownames(counts) <- paste0('synthetic_gene_', seq_len(ngenes)); colnames(counts) <- metadata$sample_id
counts <- rbind(counts, zero_gene = rep(0,16), 'ERCC-TEST' = rep(5000,16))
annotation <- data.frame(gene_id=rownames(counts), gene_symbol=rownames(counts), gene_biotype='synthetic')
# Reverse sample columns and annotation rows; import must restore sample order by ID.
countpath <- file.path(testroot,cfg$counts_path)
write_matrix(counts[,16:1], countpath)
write_tsv(annotation[nrow(annotation):1,], file.path(testroot,cfg$annotation_path))
loaded <- read_counts(countpath,metadata)
stopifnot(identical(colnames(loaded), metadata$sample_id), identical(unname(loaded),unname(counts)))
ann <- read_annotation(file.path(testroot,cfg$annotation_path),rownames(loaded))
prep <- prepare_edger(loaded,metadata,ann,model$design,cfg)
stopifnot(!('zero_gene' %in% rownames(prep$y)), !('ERCC-TEST' %in% rownames(prep$y)),
          all(prep$y$counts %% 1 == 0.25))
badcounts <- counts; colnames(badcounts)[2] <- 'UNKNOWN_SAMPLE'
badpath <- file.path(testroot,'bad.tsv'); write_matrix(badcounts,badpath)
expect_error(read_counts(badpath,metadata))
provenance <- data.frame(source='independent_fastq', matrix_md5=unname(tools::md5sum(countpath)),
  annotation_md5=unname(tools::md5sum(file.path(testroot,cfg$annotation_path))),
  sample_manifest_md5=unname(tools::md5sum(file.path(testroot,'config/samples.tsv'))),
  assembly='SYNTHETIC',gtf_release='SYNTHETIC',umi_deduplicated='true')
write_tsv(provenance,file.path(testroot,cfg$count_provenance_path))
assert_primary_input(testroot,cfg)
badcfg <- cfg; badcfg$counts_path <- 'Raw_Data/vendor.tsv'; expect_error(assert_primary_input(testroot,badcfg))
rscript <- file.path(R.home('bin'), if (.Platform$OS.type == 'windows') 'Rscript.exe' else 'Rscript')
for (stage in c('09_sample_qc_edger.R','10_differential_expression.R')) {
  logfile <- file.path(testroot,paste0(stage,'.console.log'))
  status <- system2(rscript, c(shQuote(file.path(testroot,'scripts',stage)),'--run-id','synthetic'), stdout=logfile,stderr=logfile)
  if (status != 0) {
    logs <- list.files(file.path(testroot,'logs'), '[.]log$', full.names=TRUE,recursive=TRUE)
    detail <- unlist(lapply(c(logfile,logs), readLines))
    stop('Synthetic CLI failed; inspect ',testroot, '\n',paste(detail,collapse='\n'))
  }
}
resultdir <- file.path(testroot,'results/10_edger/synthetic')
tables <- lapply(ct$contrast,function(name) read_tsv(file.path(resultdir,paste0(name,'_all_genes.tsv'))))
interaction <- tables[[5]]
positive <- interaction[match(paste0('synthetic_gene_',1:50), interaction$gene_id),]
negative <- interaction[match(paste0('synthetic_gene_',51:100), interaction$gene_id),]
stopifnot(median(positive$logFC)>2, median(negative$logFC)< -2,
          mean(positive$FDR<0.05)>.9, mean(negative$FDR<0.05)>.9)
lfc <- sapply(tables,function(d) d$logFC[match(rownames(prep$y),d$gene_id)])
stopifnot(max(abs(lfc[,5]-(lfc[,4]-lfc[,1])))<1e-6,
          max(abs(lfc[,5]-(lfc[,3]-lfc[,2])))<1e-6)
for (tab in tables) stopifnot(isTRUE(all.equal(tab$FDR,p.adjust(tab$PValue,'BH'),tolerance=1e-12)),all(is.finite(tab$F)))
stopifnot(length(list.files(resultdir,'_all_genes.tsv$'))==5,
          all(file.info(list.files(resultdir,'[.]pdf$',full.names=TRUE))$size>1000))
# Refuse to overwrite the completed run and reject stale count provenance.
status <- system2(rscript,c(shQuote(file.path(testroot,'scripts/10_differential_expression.R')),'--run-id','synthetic'),
                  stdout=file.path(testroot,'overwrite.log'),stderr=file.path(testroot,'overwrite.log'))
stopifnot(status != 0)
cat('\n',file=countpath,append=TRUE); expect_error(assert_primary_input(testroot,cfg))
cat('PASS: synthetic end-to-end QC + five QL tests; signs, BH, fractional counts, ID ordering, input provenance, overwrite protection.\n')
cat('Synthetic artifacts (not biological results): ',testroot,'\n')
dir.create(file.path(root,'provenance/tests'),recursive=TRUE,showWarnings=FALSE)
writeLines(capture.output(sessionInfo()),file.path(root,'provenance/tests/sessionInfo_test_edger.txt'))
