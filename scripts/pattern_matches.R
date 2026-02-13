#' @title     DNA pattern matches
#' @description Returns the ranges of matches for given pattern across a target
#' DNA.
#' @param     pattern \code{character} specifying the search pattern in the DNA.
#' @param     x  A \code{character} string or object of class \code{DNAString},
#' \code{DNAStringSet} or \code{BSGenome}
#' @param     fixed \code{logical} for matching using ambigious DNA symbols, see
#' \code{\link{Biostrings::matchPattern}}.
#' @param     ... Additional arguments for
#' \code{\link{Biostrings::matchPattern}}.
#' @return    GenomicRanges object
#' @examples
#' library(methyl)
#' library(BSgenome.Hsapiens.UCSC.hg38)
#' dna_pattern_matches(BSgenome.Hsapiens.UCSC.hg38$chrM, "CGCG")
#' @importFrom GenomeInfoDb seqinfo Seqinfo
#' @importFrom Biostrings DNAString matchPattern vmatchPattern
#' @importFrom GenomicRanges GRanges ranges
#' @importFrom IRanges IRanges
#' @export
dna_pattern_matches = function(pattern, x, ...) {
    UseMethod("dna_pattern_matches", object=x)
}

#' @export
dna_pattern_matches.default = function(pattern, x, ...) {
    x = Biostrings::DNAString(x)
    dna_pattern_matches.DNAString(pattern, x, ...)
}

#' @export
dna_pattern_matches.DNAString = function(pattern, x, fixed, ...) {

    if(!missing(fixed)) {
        if(fixed == FALSE) {
            # Find and mask all 'N' as it will match to the pattern otherwise
            x = mask_n(x)
        }
    }

    sites <- Biostrings::matchPattern(pattern, x, ...)
    if(length(sites) != 0) {
        ir <- GenomicRanges::ranges(sites)
    } else {
        ir <- IRanges::IRanges()
    }
    ir
}

#' @export
dna_pattern_matches.DNAStringSet = function(pattern, x, strand='*',
                                            ...) {

    # Special case of set length of 1 and no names
    if(length(x) == 1 & is.null(names(x))) {
        dna_pattern_matches.DNAString(pattern, x[[1]], ...)
    }

    sites <- vector(mode='list')
    for(chr in names(x)) {
        sites[[chr]] = dna_pattern_matches.DNAString(pattern,
                                                     x[[chr]], ...)
    }

    if(length(sites) != 0) {
        # Assume DNAStringSet was produced by the bisulphite_genome function,
        # so seqinfo metadata should be there
        my_seqinfo = S4Vectors::metadata(x)$seqinfo
        # case if not, make up seqinfo with what we know - names and chr lengths
        if(is.null(my_seqinfo)) {
            my_seqinfo = GenomeInfoDb::Seqinfo(seqnames=names(x),
                                               seqlengths=lengths(x))
        }
        gr = irlist_to_gr(sites, strand=strand, seqinfo=my_seqinfo)
    } else {
        gr = GenomicRanges::GRanges()
    }
    gr
}

#' @export
dna_pattern_matches.BSgenome = function(pattern, x, strand='*', ...) {

    sites = vector(mode='list')
    for(chr in names(x)) {
        sites[[chr]] = dna_pattern_matches.DNAString(pattern,
                                                     x[[chr]], ...)
    }
    if(length(sites) != 0) {
        gr = irlist_to_gr(sites, strand=strand, seqinfo=seqinfo(x))
    } else {
        gr = GenomicRanges::GRanges()
    }
    gr
}


mask_n = function(dnastring) {
    n_views = IRanges::reduce(Biostrings::matchPattern('N', dnastring))
    n_mask = IRanges::Mask(mask.width=length(dnastring),
                           start=IRanges::start(n_views),
                           width=IRanges::width(n_views))

    # Apply mask of N characters to the DNAString
    Biostrings::masks(dnastring) = n_mask
    dnastring
}


irlist_to_gr = function(sites, strand="*", seqinfo=NA) {

    gr_list = sapply(1:length(sites), function(i) {
        GenomicRanges::GRanges(seqnames=rep(names(sites)[i],
                                            length(sites[[i]])),
                               ranges=sites[[i]],
                               seqinfo=seqinfo)
        }
    )
    # Suppressing error: "Combined objects have no sequence levels in common."
    gr = suppressWarnings(do.call('c', gr_list))
    GenomicRanges::strand(gr) = strand
    gr
}
