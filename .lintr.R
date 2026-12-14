# Lint for likely bugs, not formatting: scan2 keeps its own code style (F1 in
# the Phase 5b audit), so lintr's style and readability linters are off.
linters <- linters_with_tags(
    tags = c("correctness", "robustness", "common_mistakes", "efficiency", "best_practices"),
    exclude_tags = c("style", "readability", "deprecated"),
    # `pkg::fn` is kept on imported functions to document where they come from.
    namespace_linter = NULL,
    # stop(paste(...)) is left for the Phase 8 console-output rewrite.
    condition_message_linter = NULL,
    # These flag any string containing a slash, e.g. 'I/D' in messages.
    nonportable_path_linter = NULL,
    absolute_path_linter = NULL,
    # x == "" and !nzchar(x) differ for NA, so these are not pure rewrites.
    nzchar_linter = NULL,
    # Flags the optional qs (reads pre-2.0 summaries) and mm10 packages.
    missing_package_linter = NULL,
    # Flags library(scan2) in tests/testthat.R, which testthat requires.
    unused_import_linter = NULL
)
exclusions <- list("data-raw")
encoding <- "UTF-8"
