# Major caveat

R package with supporting routines for the SCAN2 pipeline. These
routines may not be particularly useful when separate from the main
pipeline.

See <https://github.com/jluquette/scan2> for the full pipeline.

This package requires command line access to a Linux system. There are 2
reasons:

1.  Custom tabix parsing to read in large files. This uses a command
    line `tabix` executable piped into the \*nix `cut` command.
    Sometimes tabix is replaced by a simple `gunzip -c` when no genomic
    region is given.
2.  The bedtoolsr package: this is a wrapper around bedtools
    executables.

Mutation signature channels (SBS96, ID83) are not computed by this
package: the SCAN2 pipeline annotates them with the bcftools +mutsigs
plugin (<https://github.com/jluquette/bcftools-mutsigs>) and they are
read from the GATK tables.
