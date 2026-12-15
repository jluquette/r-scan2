# Build inst/extdata/hs37d5___hs37d5.rda: the Seqinfo of the hs37d5 reference
# (GRCh37 primary assembly, unplaced GL contigs, EBV NC_007605 and the hs37d5
# decoy; 86 contigs), from BSgenome.Hsapiens.1000genomes.hs37d5.
#
# GenomeInfoDb::Seqinfo(genome=...) cannot make it: hs37d5 is the 1000 Genomes
# build, not an NCBI assembly, and genome_string_to_seqinfo_object("hs37d5")
# returns GRCh37.p13 instead (see the bug list). Saved like the other Seqinfo
# copies: variable `seqinfo`, uncompressed.
#
# Run from the repository root.
seqinfo <- GenomeInfoDb::seqinfo(BSgenome.Hsapiens.1000genomes.hs37d5::BSgenome.Hsapiens.1000genomes.hs37d5)
stopifnot(length(seqinfo) == 86)
save(seqinfo, file=file.path("inst", "extdata", "hs37d5___hs37d5.rda"), compress=FALSE)
