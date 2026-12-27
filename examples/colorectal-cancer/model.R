# Run from examples/colorectal-cancer/. All statistics use the matched design.
dir.create("results/tables", recursive=TRUE, showWarnings=FALSE)
library(edgeR)
read <- function(path) read.delim(path, check.names=FALSE, stringsAsFactors=FALSE,
                                  quote="", comment.char="", na.strings="")
samples <- read("data/samples.tsv")
genes <- read("data/symbols.tsv")
raw <- read("data/counts.tsv.gz")
stopifnot(nrow(raw)==39376L, nrow(samples)==36L, !anyDuplicated(raw$GeneID),
          !anyDuplicated(samples$accession), identical(genes$GeneID,raw$GeneID),
          identical(colnames(raw)[-1], samples$accession),
          all(table(samples$pair,samples$tissue)==1),
          length(unique(samples$pair))==18)
counts <- as.matrix(raw[,-1])
stopifnot(!anyNA(counts),all(counts>=0),all(counts==floor(counts)),all(colSums(counts)>0))
rownames(counts) <- raw$GeneID
samples$tissue <- factor(samples$tissue,levels=c("Normal","Tumor"))
design <- model.matrix(~ pair + tissue, data=samples)
stopifnot(qr(design)$rank==19, colnames(design)[19]=="tissueTumor")
y <- DGEList(counts=counts,genes=genes)
keep <- filterByExpr(y,group=samples$tissue)
y <- normLibSizes(y[keep,,keep.lib.sizes=FALSE],method="TMM")
fit <- glmQLFit(y,design,robust=TRUE)
test <- glmQLFTest(fit,coef=19)
treat <- glmTreat(fit,coef=19,lfc=1)
res <- test$table
res$FDR <- p.adjust(res$PValue,"BH")
res$TREAT_FDR <- p.adjust(treat$table$PValue,"BH")
res$status <- ifelse(res$FDR<0.05 & abs(res$logFC)>=1,ifelse(res$logFC>0,"Higher","Lower"),"Other")
lc <- cpm(y,log=TRUE,prior.count=2)
normal <- which(samples$tissue=="Normal")
tumor <- which(samples$tissue=="Tumor")
stopifnot(identical(samples$pair[normal], samples$pair[tumor]))
delta <- lc[,tumor]-lc[,normal]
# Scaling the prior by library size can leave rounding noise for two zeros.
both_zero <- y$counts[,tumor]==0 & y$counts[,normal]==0
stopifnot(all(abs(delta[both_zero]) < 1e-10))
delta[both_zero] <- 0
res$concordant_pairs <- rowSums(sign(delta)==sign(res$logFC))
# Regression check for two genes with an unobserved pair.
stopifnot(res$concordant_pairs[match(153572, y$genes$GeneID)]==11,
          res$concordant_pairs[match(1440, y$genes$GeneID)]==16)
res <- cbind(y$genes,res)
res <- res[order(res$FDR,res$PValue,res$GeneID),]
hits <- res[res$status!="Other",]
top <- head(hits,10)
out <- function(x,name) write.table(x,file.path("results/tables",paste0(name,".tsv")),
                                     sep="\t",quote=FALSE,row.names=FALSE)
out(res,"all_genes")
out(hits,"DEGs")
out(top,"top10")
out(head(hits,100),"top100")
out(cbind(top[,1:2],as.data.frame(lc[as.character(top$GeneID),])),"top10_logCPM")
out(data.frame(samples,reads=colSums(counts),detected=rowSums(t(counts)>0),
               filtered_counts=y$samples$lib.size,tmm=y$samples$norm.factors),"libraries")
pc <- prcomp(t(lc),center=TRUE,scale.=FALSE)
out(data.frame(samples,pc$x[,1:3]),"pca")
out(data.frame(component=1:3,percent=100*pc$sdev[1:3]^2/sum(pc$sdev^2)),"variance")
out(data.frame(input=nrow(raw),tested=nrow(res),FDR_only=sum(res$FDR<.05),
               higher=sum(res$status=="Higher"),lower=sum(res$status=="Lower"),
               treat=sum(res$TREAT_FDR<.05)),"summary")
print(top[,c("symbol","logFC","FDR","concordant_pairs")])
print(read("results/tables/summary.tsv"))

# Keep the tested universe fixed to isolate the effect of each pair.
loo <- lapply(unique(samples$pair), function(id) {
    use <- samples$pair != id
    x <- model.matrix(~ pair + tissue, data=samples[use,])
    z <- normLibSizes(y[,use,keep.lib.sizes=FALSE], method="TMM")
    refit <- glmQLFit(z, x, robust=TRUE)
    tab <- glmQLFTest(refit, coef=ncol(x))$table
    q <- p.adjust(tab$PValue, "BH")
    ix <- match(top$GeneID, rownames(tab))
    stopifnot(!anyNA(ix))
    data.frame(omitted=id, symbol=top$symbol, logFC=tab$logFC[ix],
               FDR=q[ix], same_direction=sign(tab$logFC[ix])==sign(top$logFC))
})
out(do.call(rbind, loo), "leave_one_pair_out")
