# Only deserialize the hash-verified public benchmark RDS files.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) == 2L)
suppressPackageStartupMessages(library(Matrix))
x <- readRDS(args[1])
stopifnot(is.list(x), length(x) == 2L, inherits(x[[1]], "dgCMatrix"))
m <- x[[1]]
labels <- as.character(x[[2]])
stopifnot(length(labels) == ncol(m), all(labels %in% c("singlet", "doublet")))
# A genes-by-cells CSC buffer is exactly a cells-by-genes CSR buffer.
writeBin(as.double(m@x), file.path(args[2], "data.bin"), size=8, endian="little")
writeBin(as.integer(m@i), file.path(args[2], "indices.bin"), size=4, endian="little")
writeBin(as.integer(m@p), file.path(args[2], "indptr.bin"), size=4, endian="little")
writeLines(paste(ncol(m), nrow(m), sep="\t"), file.path(args[2], "shape.tsv"))
cells <- colnames(m)
if (is.null(cells)) cells <- sprintf("row_%06d", seq_len(ncol(m)))
if (!is.null(names(x[[2]]))) stopifnot(identical(names(x[[2]]), colnames(m)))
write.table(data.frame(cell_id=cells, label=labels), file.path(args[2], "labels.tsv"),
            sep="\t", quote=FALSE, row.names=FALSE)
