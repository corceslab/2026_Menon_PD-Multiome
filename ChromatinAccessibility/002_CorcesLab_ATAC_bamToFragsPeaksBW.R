################################################################################################################
#10/24/18
#Last Updated 2/4/21
#Ryan Corces & Jeff Granja
#CorcesLab_ATAC_bamToFragsPeaksBW.R
#
#This program is meant to to in a bam file and convert it to a fragment file, call peaks, and create a normalized bigwig. 
#
#NOTES:
#usage: Rscript $GITHUB/SharedScripts/Rscripts/ATAC_Bulk/CorcesLab_ATAC_bamToFragsPeaksBW.R --bamfile /path/to/BamFile.bam --outdir /path/to/output/directory/ --callPeaks --normBW binSize --normfile /path/to/normalization/file.bed --singleEnd
#
#requirements: optparse, ArchR
#
#
################################################################################################################
#Global Variables
## ---- project paths: every hard-coded path lives in config/paths.env (see README) ----
if (!exists("PDM_REPO")) {
  .f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  PDM_REPO <- Sys.getenv("PDM_REPO", if (length(.f)) normalizePath(file.path(dirname(.f), "..")) else getwd())
}
source(file.path(PDM_REPO, "config", "load_config.R"))

norm_depth <- 10000000
################################################################################################################
## Load dependencies
library(Rsamtools)
library(optparse)
library(magrittr)
library(rtracklayer)
library(readr)
library(BSgenome)
library(GenomeInfoDb)
library(BSgenome.Hsapiens.UCSC.hg38)
################################################################################################################
#Functions

fileExtension <- function (x) {
    pos <- regexpr("\\.([[:alnum:]]+)$", x)
    ifelse(pos > -1L, substring(x, pos + 1L), "")
}

getFragmentsBam <- function (file, offsetPlus = 4, offsetMinus = -5, minFragSize = NULL, tag = NULL, paired = TRUE){
  stopifnot(file.exists(file))
  if (paired) {
    if (is.null(tag)) {
      scanned <- scanBam(file, param = ScanBamParam(flag = scanBamFlag(isMinusStrand = FALSE,
                                                                       isProperPair = TRUE), what = c("rname", "pos", "isize")))[[1]]
    } else {
      scanned <- scanBam(file, param = ScanBamParam(flag = scanBamFlag(isMinusStrand = FALSE, isProperPair = TRUE),
                                                      what = c("rname", "pos", "isize"), tag = tag))[[1]]
    }
    if (!is.null(minFragSize)) {
        keep <- which(abs(scanned$isize) >= minFragSize)
    }
    else {
        keep <- seq_along(scanned$isize)
    }
    stopifnot(length(keep) > 0)
    out <- GRanges(seqnames = scanned$rname[keep], IRanges(start = scanned$pos[keep] +
        offsetPlus, end = scanned$pos[keep] + abs(scanned$isize)[keep] -
        1 + offsetMinus))
    if (!is.null(tag)) {
        mcols(out)[, tag] <- scanned$tag[[tag]]
    }
    return(out)
  } else {
    if (is.null(tag)) {
      scanned <- scanBam(file, param = ScanBamParam(what = c("rname", "pos", "isize")))[[1]]
    } else {
      scanned <- scanBam(file, param = ScanBamParam(what = c("rname", "pos", "isize"), tag = tag))[[1]]
    }
    if (!is.null(minFragSize)) {
      cat("Single-end mode activated. minFragSize ignored!")
    }
    
    stopifnot(length(scanned) > 0)
    out <- GRanges(seqnames = scanned$rname, IRanges(start = scanned$pos + offsetPlus, end = scanned$pos + offsetPlus))
    if (!is.null(tag)) {
      mcols(out)[, tag] <- scanned$tag[[tag]]
    }
    return(out)
  }
}

getFragments <- function (files, offsetPlus = 4, offsetMinus = -5, minFragSize = NULL, tag = NULL, extension = NULL, paired = TRUE) {
    stopifnot(file.exists(files))
    if (is.null(extension)) {
        fe <- unique(fileExtension(files))
    }
    else {
        fe <- unique(extension)
    }
    stopifnot(length(fe) == 1)
    if (tolower(fe) == "bam") {
        out <- lapply(files, function(x) getFragmentsBam(file = x, offsetPlus = offsetPlus, offsetMinus = offsetMinus,
                                                         minFragSize = minFragSize, tag = tag, paired = paired)) %>% Reduce("c", .)
    }
    else if (tolower(fe) == "rds") {
        out <- lapply(files, function(x) readRDS(x)) %>% Reduce("c", .)
    }
    else if (tolower(fe) == "gz" | tolower(fe) == "tsv" | tolower(fe) == "bed") {
        stop("error")
        out <- lapply(files, function(x) readRDS(x)) %>% Reduce("c", .)
    }
    else {
        stop("No method for file extension provided!")
    }
    if (!is.null(minFragSize)) {
      if (paired){
        out <- out[which(width(out) >= minFragSize)]
      }
    }
    out <- out %>% sortSeqlevels %>% sort
    return(out)
}

fragmentsToInsertions <- function (fragments, keepExtra = FALSE, returnList = FALSE){
    left <- GRanges(seqnames = seqnames(fragments), ranges = IRanges(start(fragments), width = 1))
    right <- GRanges(seqnames = seqnames(fragments), ranges = IRanges(end(fragments), width = 1))
    if (keepExtra) {
        mcols(left) <- mcols(fragments)
        mcols(right) <- mcols(fragments)
    }
    if (returnList) {
        left <- left %>% sortSeqlevels() %>% sort()
        right <- right %>% sortSeqlevels() %>% sort()
        insertions <- GenomicRangesList(left, right)
        names(insertions) <- c("left", "right")
    }
    else {
        insertions <- c(left, right) %>% sortSeqlevels() %>%
            sort()
    }
    return(insertions)
}

keepFilteredChromosomes <- function (x, remove = c("chrM"), underscore = TRUE, standard = TRUE, pruning.mode = "coarse") {
    if (standard) {
        x <- GenomeInfoDb::keepStandardChromosomes(x, pruning.mode = pruning.mode)
    }
    seqNames <- seqlevels(x)
    chrRemove <- c()
    if (underscore) {
        chrRemove <- c(chrRemove, which(grepl("_", seqNames)))
    }
    chrRemove <- c(chrRemove, which(seqNames %in% remove))
    if (length(chrRemove) > 0) {
        chrKeep <- seqNames[-chrRemove]
    }
    else {
        chrKeep <- seqNames
    }
    seqlevels(x, pruning.mode = pruning.mode) <- chrKeep
    return(x)
}

checkPath <- function (u = NULL, path = NULL, error = TRUE){
    if (is.null(u)) {
        out <- TRUE
    }
    out <- lapply(u, function(x, error = TRUE) {
        if (Sys.which(x) == "") {
            if (!is.null(path) && file.exists(file.path(path, x))) {
                o <- TRUE
            }
            else {
                if (error) {
                  stop(paste0("Error ", x, " not found in path, please add ", x, " to path!"))
                }
                else {
                  o <- FALSE
                }
            }
        }
        else {
            o <- TRUE
        }
        return(o)
    }) %>% unlist %>% all
    return(out)
}

callMacs2 <- function (fragments, getInsertions = TRUE, directory = NULL,
    sample_name = NULL, genome_size = NULL, shift = NULL, extsize = NULL,
    cutoff = 0.01, method = "q", read_summits = FALSE, remove = TRUE) {
    stopifnot(tolower(method) %in% c("p", "q"))
    stopifnot(!is.null(directory))
    stopifnot(!is.null(sample_name))
    stopifnot(!is.null(genome_size))
    utility <- checkPath("macs2")
    message("Writing gzipped bed file ", file.path(directory,
        paste0(sample_name, ".bed.gz")), "...")
    if (getInsertions) {
        out <- fragmentsToInsertions(fragments)
    }
    else {
        out <- fragments
    }
    remove(fragments)
    out <- data.frame(chr = seqnames(out), start = as.integer(start(out) - 1), end = as.integer(end(out))) %>% readr::write_tsv(x = ., file = file.path(directory, paste0(sample_name, ".bed.gz")), col_names = FALSE)
    cmd <- sprintf("macs2 callpeak -g %s --name %s --treatment %s --outdir %s --format BED --nomodel --call-summits --nolambda --keep-dup all",
        genome_size, sample_name, file.path(directory, paste0(sample_name, ".bed.gz")), directory)
    if (!is.null(shift) & !is.null(extsize)) {
        cmd <- sprintf("%s --shift %s --extsize %s", cmd, shift, extsize)
    }
    else {
        if (getInsertions) {
            message("Recommended if converting to insertions to use shift extsize in Macs2 argument!")
        }
    }
    if (tolower(method) == "p") {
        cmd <- sprintf("%s -p %s", cmd, cutoff)
    }
    else {
        cmd <- sprintf("%s -q %s", cmd, cutoff)
    }
    message("Running Macs2...")
    message(cmd)
    system(cmd)
    if (remove) {
        message("Removing gzipped bed file ", file.path(directory, paste0(sample_name, ".bed.gz")), "...")
        cmd_remove <- sprintf("rm %s", file.path(directory, paste0(sample_name, ".bed.gz")))
        system(cmd_remove)
    }
    if (read_summits) {
        message("Reading in summmits...")
        gr_in <- rtracklayer::import.bed(file.path(directory, paste0(sample_name, "_summits.bed")))
        return(gr_in)
    }
    else {
        return(0)
    }
}

validGRanges <- function (gr = NULL) {
    stopifnot(!is.null(gr))
    if (inherits(gr, "GRanges")) {
        return(gr)
    }
    else {
        stop("Error cannot validate genomic range!")
    }
}

validBSgenome <- function (genome = NULL, masked = FALSE){
    stopifnot(!is.null(genome))
    if (inherits(genome, "BSgenome")) {
        return(genome)
    }
    else if (is.character(genome)) {
        return(BSgenome::getBSgenome(genome, masked = masked))
    }
    else {
        stop("Error cannot validate BSgenome options are a valid BSgenome or character for getBSgenome")
    }
}

addSeqLengths <- function (gr, genome){
    gr <- validGRanges(gr)
    genome <- validBSgenome(genome)
    stopifnot(all(as.character(seqnames(gr)) %in% as.character(seqnames(genome))))
    seqlengths(gr) <- seqlengths(genome)[as.character(names(seqlengths(gr)))]
    return(gr)
}

getChromSizes <- function (genome, filter = TRUE) {
    genome <- validBSgenome(genome)
    chromSizes <- GRanges(names(seqlengths(genome)), IRanges(1, seqlengths(genome)))
    if (filter) {
        chromSizes <- keepFilteredChromosomes(chromSizes)
    }
    seqlengths(chromSizes) <- end(chromSizes)
    return(chromSizes)
}

binnedCoverage <- function (fragments, getInsertions = TRUE, customRegion = NULL, genome = NULL, binSize = 100, scaleFactor = 1, saveBW = NULL) {
  if (!is.null(customRegion)) {
    regions <- validGRanges(customRegion)
  }
  else if (!is.null(genome)) {
    regions <- getChromSizes(genome)
  }
  else {
    stopifnot(all(!is.na(seqlengths(fragments))))
    regions <- GRanges(names(seqlengths(fragments)), IRanges(1, seqlengths(fragments)))
  }
  if (getInsertions) {
    fragments <- fragmentsToInsertions(fragments)
  }
  message("creating bins...")
  bins <- unlist(slidingWindows(regions, width = binSize, step = binSize))
  message("counting overlaps...")
  bins$reads <- countOverlaps(bins, fragments, maxgap = -1L, minoverlap = 0L, type = "any")
  if (all(!is.na(seqlengths(fragments)))) {
    seqlengths(bins) <- seqlengths(fragments)
  }
  message("creating binned coverage...")
  binnedCoverage <- coverage(bins, weight = bins$reads * scaleFactor)
  if (!is.null(saveBW)) {
    message("Exporting Bigwig...")
    rtracklayer::export.bw(binnedCoverage, con = saveBW)
  }
  return(binnedCoverage)
}

################################################################################################################
# Inputs -- 
#--------------
## uses optparse package to read in command line arguments
option_list <- list(
  make_option(c("--bamfile"), action="store", type="character", default=NULL),
  make_option(c("--outdir"), action="store", type="character", default=NULL),
  make_option(c("--callPeaks"), action="store_true", type="logical", default=FALSE),
  make_option(c("--singleEnd"), action="store_true", type="logical", default=FALSE),
  make_option(c("--normBW"), action="store", type="integer", default=0),
  make_option(c("--normfile"), action="store", type="character", default=paste0(WYNTON_HG38_DIR, "/hg38_TSS_plusMinus250bp.txt"))

)

opt = parse_args(OptionParser(option_list=option_list))

if (is.null(opt$bamfile) || is.null(opt$outdir)) {
  # print usage information if required inputs are not properly specified
  cat("\n Usage: Rscript /path/to/CorcesLab_ATAC_bamToFragsPeaksBW.R \n
      --bamfile </path/to/BamFile.bam> \n
      --outdir </path/to/output/directory/>\n
      --callPeaks <just a flag, no input needed>\n
      --singleEnd <just a flag, no input needed>\n
      --normBW <bin size for normalization>\n
      --normfile <a file to perform depth normalization>\n\n")
  stop("ERROR --- check command line input")
}

write(paste0("\nCreating fragment files in output directory ",opt$outdir), stdout())

bamfile <- opt$bamfile
outdir <- opt$outdir
callPeaks <- opt$callPeaks
normBW <- opt$normBW
norm_file <- opt$normfile
paired <- !opt$singleEnd

################################################################################################################

outfile <- gsub(pattern = ".bam", replacement = "_fragments.rds", x = basename(bamfile))
prefix <- gsub(pattern = ".bam", replacement = "", x = basename(bamfile))


#if the fragments file doesnt already exist, then create it. otherwise load it in
if (!file.exists(paste0(outdir,"/fragments/",outfile))) {
  cat("Making fragment file.\n")
  
  dir.create(paste0(outdir,"/fragments/"), showWarnings = FALSE, recursive = TRUE)

  #Read in ATAC-seq Fragments with Tn5 offset
  ATACFragments <- getFragments(files = bamfile, offsetPlus = 4, offsetMinus = -5, minFragSize = 10, paired = paired)
  
  #Filter Fragments
  ATACFragments <- keepFilteredChromosomes(ATACFragments)
  saveRDS(ATACFragments, paste0(outdir,"/fragments/",outfile))
  
} else {
  cat("Fragment file detected. Reading in fragment file.\n")
  ATACFragments <- readRDS(paste0(outdir,"/fragments/",outfile))
}

#call peaks
if (callPeaks) {
  if (!file.exists(paste0(outdir,"/peakCalls/",prefix,"_peaks.narrowPeak"))) {
    cat("Calling peaks with MACS2.\n")
    dir.create(paste0(outdir,"/peakCalls/"), showWarnings = FALSE, recursive = TRUE)
    if (paired) {
      callMacs2(fragments = ATACFragments, directory = paste0(outdir,"/peakCalls/"), sample_name = prefix, genome_size = 2.7E9, shift = -75, extsize = 150, cutoff = 0.01, method = "q", getInsertions = TRUE, read_summits = FALSE, remove = TRUE)
    } else {
      callMacs2(fragments = ATACFragments, directory = paste0(outdir,"/peakCalls/"), sample_name = prefix, genome_size = 2.7E9, shift = -75, extsize = 150, cutoff = 0.01, method = "q", getInsertions = FALSE, read_summits = FALSE, remove = TRUE)
    }
  } else {
    cat("Peak file already present...\n")
  }
}

#make normalized bigwig
if (normBW != 0) {
  bw_file <- paste0(outdir,"/normBW/",prefix,"_insertions_bin",normBW,"_RIPnorm.bw")
  if (!file.exists(bw_file)) {
    cat("Creating normalized bigwig file.\n")
    dir.create(paste0(outdir,"/normBW/"), showWarnings = FALSE, recursive = TRUE)
    peak_gr <- rtracklayer::import.bed(norm_file)
    if (paired) {
      ins_gr <- fragmentsToInsertions(ATACFragments)
    }
    else {
      ins_gr <- ATACFragments
    }
    ins_gr <- addSeqLengths(ins_gr, "hg38")
    peak_depth <- length(unique(queryHits(findOverlaps(query = ins_gr, subject = peak_gr, type = "within"))))
    total_depth <- length(ins_gr)
    scale <- norm_depth / peak_depth
    cov_rlel <- binnedCoverage(ins_gr, getInsertions = FALSE, binSize = normBW, scaleFactor = scale)
    export.bw(object = cov_rlel, con = bw_file)
  } else {
    cat("Normalized bigwig file already present...\n")
  }
}

cat("Execution completed.\n")
