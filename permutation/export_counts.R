
suppressPackageStartupMessages(library(bsseq))
args <- commandArgs(trailingOnly = TRUE)
if (length(args)!=3L) stop("Supply the WGBS source root, match CSV and scratch directory.")
root <- args[[1]]
out <- args[[3]]
groups <- c(Overall="GDM_ALL", Boys="GDM_Male", Girls="GDM_Female")
sizes <- c(Overall=60L,Boys=32L,Girls=28L)
cpgn <- c(Overall=25651754L,Boys=25765586L,Girls=25764027L)
matching <- read.csv(args[[2]], skip=1L, header=FALSE, check.names=FALSE,
    col.names=c("row","NO2","gdm","maternal_age","pre_bmi","sex","age","lung_stratum","distance","subclass"),
    colClasses="character")
info <- openxlsx::read.xlsx(file.path(root,"GDM_ALL","sample_info.xlsx"), check.names=FALSE)
key <- function(x) trimws(as.character(x))
matching <- matching[match(key(info$NO2),key(matching$NO2)),]
stopifnot(nrow(info)==60L, nrow(matching)==60L, !anyNA(matching$NO2),
    !anyDuplicated(key(info$Name)), !anyDuplicated(key(info$NO2)), !anyDuplicated(key(matching$NO2)),
    all(info$Diagnosis %in% c("Control","GDM")), all(info$Sex %in% c("F","M")),
    all(as.integer(info$Diagnosis=="GDM")==as.integer(matching$gdm)))
pairs <- split(seq_len(nrow(info)), paste(matching$lung_stratum,matching$subclass,sep="_"))
observed <- as.integer(info$Diagnosis=="GDM")
orig_margins <- tapply(observed,info$Sex,sum)
stopifnot(length(pairs)==30L, all(lengths(pairs)==2L),
          all(vapply(pairs,function(ii) sum(observed[ii])==1L,logical(1))),
          identical(as.integer(orig_margins),c(13L,17L)))
rng_seed <- 731208L
set.seed(rng_seed, kind="Mersenne-Twister", sample.kind="Rejection")
permutations <- list(observed=observed)
metadata <- data.frame(run="observed", swaps=0L, mismatched_sex_pairs=sum(
    vapply(pairs,function(ii) length(unique(info$Sex[ii]))==2L,logical(1))))
for (run in c("shuffle_1","shuffle_2")) {
    repeat {
        swap <- sample(c(FALSE,TRUE),length(pairs),replace=TRUE)
        perm <- observed
        switched <- unlist(pairs[swap],use.names=FALSE)
        perm[switched] <- 1L-perm[switched]
        if (!identical(as.integer(tapply(perm,info$Sex,sum)),as.integer(orig_margins))) next
        if (any(vapply(permutations,identical,logical(1),y=perm))) next
        break
    }
    permutations[[run]] <- perm
    metadata[nrow(metadata)+1L,] <- list(run,sum(swap),metadata$mismatched_sex_pairs[1])
}
metadata$seed <- rng_seed
write.table(metadata,file.path(out,"permutation_plan.tsv"),row.names=FALSE,sep="\t",quote=FALSE)

gdm_all_dir <- file.path(root,"GDM_ALL")
raw_reports <- list.files(gdm_all_dir,pattern="CpG_report[.]txt[.]gz$")
overall_order <- NULL
chrs <- paste0("chr",c(21L,22L,20:1))
for (group in names(groups)) {
    dest <- file.path(out,group)
    dir.create(dest,showWarnings=FALSE,recursive=TRUE)
    env <- new.env(parent=baseenv())
    src <- file.path(root,groups[[group]],"RData","bismark.RData")
    message(group," loading ",basename(src))
    if (!("bs.filtered" %in% load(src,env))) stop("Missing bs.filtered in ",src)
    wgb <- env$bs.filtered
    rm(env)
    gc(verbose=FALSE)
    meta <- as.data.frame(SummarizedExperiment::colData(wgb))
    ii <- match(key(colnames(wgb)),key(info$Name))
    stopifnot(length(ii)==sizes[[group]], !anyNA(ii), !anyDuplicated(ii),
              as.character(meta$Diagnosis)==info$Diagnosis[ii],
              as.character(meta$Sex)==info$Sex[ii],
              all(is.finite(meta$PC1)), all(is.finite(meta$PC2)))
    if (group=="Boys") stopifnot(all(info$Sex[ii]=="M"))
    if (group=="Girls") stopifnot(all(info$Sex[ii]=="F"))
    if (group=="Overall") overall_order <- key(colnames(wgb))
    raw_name <- vapply(key(colnames(wgb)),function(sample) {
        good <- raw_reports[startsWith(raw_reports,paste0(sample,"_"))]
        if(length(good)!=1L) stop("Could not identify one source CpG report")
        good
    },character(1))
    raw_position <- match(key(colnames(wgb)),overall_order)
    stopifnot(!anyNA(raw_position))
    write.table(data.frame(raw_position,raw_name),file.path(dest,"raw_ids.tsv"),row.names=FALSE,
                col.names=FALSE,quote=FALSE,sep="\t")
    order_out <- data.frame(cbind(Index=seq_along(ii), Male=as.integer(meta$Sex=="M"),
        PC1=meta$PC1,PC2=meta$PC2,as.data.frame(lapply(permutations,function(x)x[ii]))))
    options(digits=17)
    write.table(order_out,file.path(dest,"design.tsv"),row.names=FALSE,sep="\t",quote=FALSE)
    tab <- lapply(permutations,function(x) table(as.integer(meta$Sex=="M"),x[ii]))
    message(group," sex/exposure margins: ",paste(vapply(tab,function(a) paste(as.integer(a),collapse=","),""),collapse=" / "))
    gr <- GenomicRanges::granges(wgb)
    cs <- as.character(GenomicRanges::seqnames(gr))
    pos <- GenomicRanges::start(gr)
    stopifnot(sum(cs %in% chrs)==cpgn[[group]])
    cov <- bsseq::getCoverage(wgb,type="Cov",withDimnames=FALSE)
    meth <- bsseq::getCoverage(wgb,type="M",withDimnames=FALSE)
    for (chr in chrs) {
        ix <- which(cs==chr)
        pos_chrom <- pos[ix]
        stopifnot(length(ix)>100L, !is.unsorted(pos_chrom, strictly=TRUE))
        cp <- file(file.path(dest,paste0(chr,".pos")),"wb")
        writeBin(pos_chrom,cp,size=4L,endian="little")
        close(cp)
        cn <- file(file.path(dest,paste0(chr,".N")),"wb")
        cy <- file(file.path(dest,paste0(chr,".Y")),"wb")
        for (start in seq.int(1L,length(ix),by=75000L)) {
            rows <- ix[start:min(length(ix),start+74999L)]
            nn <- as.matrix(cov[rows,,drop=FALSE])
            yy <- as.matrix(meth[rows,,drop=FALSE])
            stopifnot(all(nn>=0), all(nn<=65535), all(yy>=0), all(yy<=nn))
            writeBin(as.integer(t(nn)),cn,size=2L,endian="little")
            writeBin(as.integer(t(yy)),cy,size=2L,endian="little")
        }
        close(cn)
        close(cy)
        ready <- file.path(dest,paste0(chr,".ready"))
        writeLines(as.character(length(ix)),ready,useBytes=TRUE)
        message(group," ",chr,": ",length(ix)," CpG sites exported at ",format(Sys.time(),"%H:%M:%S"))
    }
    rm(wgb,gr,cs,pos,cov,meth)
    gc(verbose=FALSE)
}

