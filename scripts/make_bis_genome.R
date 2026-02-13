#' @title     Blah blah
#' @param     genome
#' @param     chrs
#' @return    DNAStringSet object
#' @examples
#' library(methyl)
#' library(BSgenome.Hsapiens.UCSC.hg38)
#' get_genome_seq(BSgenome.Hsapiens.UCSC.hg38, chrs="chrM")
#' @importFrom Biostrings DNAStringSet
#' @export
get_genome_seq <- function(genome, chrs=seqnames(genome)) {

    stopifnot(identical(as.vector(class(genome)), "BSgenome"))
    stopifnot(length(intersect(chrs, seqnames(genome))) == length(chrs))

    genome_strings <- lapply(chrs, function(x) unmasked(genome[[x]]))
    genome_set <- Biostrings::DNAStringSet(genome_strings)
    names(genome_set) <- chrs
    genome_set
}


