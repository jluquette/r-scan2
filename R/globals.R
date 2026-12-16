# Column names used inside data.table expressions (e.g., gatk[pass == TRUE, .(chr, pos)]).
# data.table evaluates these as columns, but R CMD check sees them as undefined
# global variables. Declaring them silences those NOTEs so that real problems
# (undefined functions, typos) stand out.
#
# match.fdr is intentionally NOT listed: it is called in plot_fdr() but defined
# nowhere, and should stay visible in R CMD check until fixed.
#
# Regenerate: run R CMD check and copy the names under "Undefined global
# functions or variables", after checking that none of them is a real function.
utils::globalVariables(c(
    ".", ".tile", ".chrom.rank", "..alts", "..cols.to.keep", "..cov.name", "..just.cell.alts",
    "..refs", ".N", ".SD", "ab", "abc.pv", "abc.test", "af", "altd", "altnt",
    "balt", "balt.lowmq", "bin", "bin.max", "bin.min", "bref", "bulk.af",
    "bulk.binom.prob", "bulk.dp", "bulk.gt", "bulk.sample", "burden", "chr",
    "cigar.hs.test", "cigar.id.test", "clamp.dp", "classification",
    "corrected.cor", "count", "cov", "cov.name", "csf.test", "dbsnp",
    "dbsnp.test", "dist", "dp", "dp.cigars", "dp.cigars.bulk", "dp.test",
    "dp.x", "dp.y", "dpq", "dptabs.sex", "filter", "filter.reasons", "fit",
    "garvin.ratio.gcnorm.ploidy", "garvin.seg", "garvin.seg.integer", "GC",
    "gp.mu", "gp.sd", "hold.out", "HS.cigars", "HS.cigars.bulk", "hs.score",
    "i.dp.cigars", "i.HS.cigars", "i.ID.cigars", "i.M.cigars", "i.max.out",
    "i.nalleles", "i.other.cigars", "i.phasedgt", "i.rescue", "i.rescue.fdr",
    "i.rweight", "i.scalt", "i.sum.bulk", "i.sum.out", "i.unique.bulks",
    "i.unique.cells", "i.unique.donors", "id", "ID.cigars", "ID.cigars.bulk",
    "id.score", "indel.artifact.signature.v1", "indel.n.training.maj",
    "indel.n.training.min", "indel.n.training.passed.maj",
    "indel.n.training.passed.min", "info", "lowmq.test", "lysis.beta",
    "lysis.fdr", "lysis.pv", "max.bulk.af.test", "max.bulk.alt",
    "max.bulk.alt.test", "max.bulk.binom.prob.test", "max.dp", "max.out",
    "mda.beta", "mda.fdr", "mda.indel.artifact.test", "mda.pv",
    "mean.bulk.dp", "mean.sc.dp", "min.bulk.dp", "min.sc.alt.test",
    "min.sc.dp", "mnv.id", "muttype", "N", "n", "n.calls", "n.complete.pairs",
    "n.neighborhood", "n.pass", "n.rejected", "n.resampled.training.pass",
    "n.rescue", "n.tiles", "n.training", "n.training.neighborhood", "n.way",
    "na", "nalleles", "ncalls", "nearest", "new.altnt", "new.refnt",
    "norm.mean.sc.dp", "npass", "nt", "ntotal", "observed.cor", "pass",
    "pass.x", "pass.y", "path", "phased.af", "phased.af.x", "phased.af.y",
    "phased.dp", "phased.dp.x", "phased.gt", "phased.hap1", "phased.hap2",
    "phasedgt", "pos", "pos.x", "pos.y", "pred", "pred.indel.maj",
    "pred.indel.min", "pred.snv.maj", "pred.snv.min", "qual", "ratio",
    "ratio.gcnorm", "ratio.gcnorm.segmented", "refd", "refnt",
    "resampled.training.site", "rescue", "rescue.candidate", "rescue.fdr",
    "rowid", "rweight", "sample.x", "sample.y", "samples", "sc", "sc.dp",
    "sc.sample", "scalt", "scalt.x", "scalt.y", "scref", "seg.id", "sens",
    "snv.artifact.signature.v3", "snv.n.training.maj", "snv.n.training.min",
    "snv.n.training.passed.maj", "snv.n.training.passed.min",
    "somatic.candidate", "static.filter", "talt", "target.fdr", "tcells",
    "total.resampled",
    "training.pass", "training.site", "unique.bulks", "unique.cells",
    "unique.donors"
))
