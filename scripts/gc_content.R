#' @title Calculate and return GC content
#' @description .
#' @param  dna A \code{DNAString} object or a character vector that can be
#' coerced into such.
#' @return  numeric
#' @details
#' @examples
#' library(methyl)
#' @importFrom Biostrings DNAString
#' @export
gc_content = function(dna) {

    stopifnot(inherits(dna, "DNAString"))
    nt = alphabetFrequency(dna)

    gc = sum(nt[c("C", "G", "S")])
    # Ambiguous bases: add 0.5, 0.67 or 0.33% depending on G+C probability:
    gc = gc + sum(nt[c("K", "M", "N", "R", "Y")])* 1/2
    gc = gc + sum(nt[c("B", "V")]) * 2/3
    gc = gc + sum(nt[c("D", "H")]) * 1/3
    gc  / length(dna)
}
