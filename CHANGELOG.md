# Fixed
- chimeric reads are properly given `0x800` flags (supplementary), they were previously
and incorrectly set as `0x100` (secondary)
- if an alignment has supplmentary reads, the primary alignment MAPQ doesn't drop to 0 on the EM branch
