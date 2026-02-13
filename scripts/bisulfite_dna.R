#' @title In-silico bisulfite convert DNA
#' @description In-silico bisulfite DNA conversion operating on DNAString-like
#' instances as well as character vectors which can be coerced to such.
#' @param  dnastring A \code{DNAString}, \code{DNAStringSet} object or a character
#' vector that can be coerced to these objects.
#' @param  meth To select for fully or unmethylated in-silico conversion.
#' @param  strand A flag to determine which strand is being converted, see
#' details.
#' @param  return To return a choice of a \code{DNAStringSet} object, or a named
#' character vector.
#' @return  \code{DNAStringSet} object
#' @details
#'
#' ori_fwd	TAGCCCTATCGTACGTAGCTA
#' ori_rev	ATCGGGATAGCATGCATCGAT
#' bis_fwd	TAGuuuTATCGTACGTAGuTA
#' ori_rev	ATuGGGATAGCATGCATuGAT
#' bis_rev	TAACCCTATCGTACGTAACTA
#' ori_fwd	TAGCCCTATCGTACGTAGCTA
#' @examples
#' library(methyl)
#' library(BSgenome.Hsapiens.UCSC.hg38)
#' bisulphite_dna(BSgenome.Hsapiens.UCSC.hg38$chrM)
#' @importFrom Biostrings DNAString DNAStringSet unmasked
#' @export
bisulphite_dna = function(dnastring, meth=c('FM', 'UM'),
                           strand=c('Watson', 'Crick'),
                           return=c('DNAStringSet', 'character')) {

    meth = match.arg(meth)
    strand = match.arg(strand)
    return = match.arg(return)
    # Check/coerce dnastring type
    if(inherits(dnastring, "character")) {
        dnastring <- Biostrings::DNAString(dnastring)
    }
    if(inherits(dnastring, "MaskedDNAString")) {
        dnastring = Biostrings::unmasked(dnastring)
    }
    if(!inherits(dnastring, what=c("DNAString", "DNAStringSet"))) {
        stop("Require a character vector, DNAString or DNAStringSet.")  }

    if(strand == 'Watson') {
        if(meth == 'FM') {
            bis <- gsub('CG', 'XG', dnastring)
            bis <- chartr('C', 't', bis)
            bis <- chartr('X', 'C', bis)
        }
        # UMmethylated case
        if(meth == 'UM') {
            bis <- chartr('C', 't', dnastring)
        }
    }
    if(strand == 'Crick') {
        if(meth == 'FM') {
            bis <- gsub('CG', 'XG', dnastring)
            bis <- chartr('G', 'a', bis)
            bis <- chartr('X', 'C', bis)
        }
        # UMmethylated case
        if(meth == 'UM') {
            bis <- chartr('G', 'a', dnastring)
        }
    }
    if(return == "DNAStringSet") {
        bis=Biostrings::DNAStringSet(bis)
        S4Vectors::metadata(bis) = list("meth" = meth, "strand" = strand)
    }
    return(bis)
}


#' @title In-silico bisulfite convert a BSGenome object
#' @description In-silico bisulfite DNA conversion operating on a BSGenome
#' @param     genome A \code{BSGenome} object.
#' @param     chrs An optional subset of which chromosomes to include
#' @param     ... Other parameters passed to \code{bisulfite_dna()}
#' @return    \code{DNAStringSet} object
#' @details
#' A \code{BSGenome} wrapper for the \code{bisulfite_dna} function.
#' @examples
#' library(methyl)
#' library(BSgenome.Hsapiens.UCSC.hg38)
#' bisulphite_genome(BSgenome.Hsapiens.UCSC.hg38, chr="chrM")
#' @importFrom GenomeInfoDb seqinfo
#' @importFrom S4Vectors metadata
#' @export
bisulphite_genome = function(genome, chrs=seqnames(genome), ...) {

    stopifnot(is(genome, "BSgenome"))
    bis = bisulphite_dna(get_genome_seq(genome, chrs=chrs), ...)
    S4Vectors::metadata(bis)$seqinfo = GenomeInfoDb::seqinfo(genome)
    bis
}
