# Synthetic scFv-like FASTA test data

All sequences here were generated artificially for software testing. No real laboratory FASTA, antibody sequence, or laboratory construct was accessed, copied, reused, or used as a source. These are not experimental sequences and are not intended to encode or validate a functional antibody.

## Dataset A: `../tests/fixtures/synthetic_scFv_test.fasta`

Contains 15 synthetic amino-acid constructs that were generated first and then reverse-translated using a fixed standard-code codon table. Each follows an approximate scFv-like order: artificial N-terminal prefix; VL-like domain with framework-like spans and variable CDR-like loops; glycine/serine-rich linker; VH-like domain with framework-like spans and variable CDR-like loops; synthetic His-rich and FLAG-like C-terminal tags. The framework-like spans are artificial and not copied from antibody databases or lab data. CDR-like loops differ among clones. The common start motif `KQW` is at the beginning of the VL-like region; the common end motif `HSHHSH` begins the C-terminal tag. The 15 DNA records cycle through forward frames +1, +2, and +3. `../tests/fixtures/synthetic_ground_truth.fasta` contains the intended full amino-acid sequence for each record, including prefix and tags.

## Dataset B: `../tests/fixtures/synthetic_edge_cases.fasta`

All records use the same motifs unless stated otherwise:

- `edge_ambiguous_bases`: contains an `NNN` codon; expect X translation where supported and a warning.
- `edge_internal_stop`: stop inside the motif-delimited region; expect failure.
- `edge_incomplete_tail`: two trailing nucleotides; ignore and warn.
- `edge_missing_start` / `edge_missing_end`: one motif is mutated; expect no valid candidate.
- `edge_duplicate_id` (two records): duplicate IDs; both must remain distinguishable by record index and retain input order.
- `edge_invalid_character`: contains `!`; fail this record and continue.
- `edge_multiple_regions`: repeats a motif-bearing ORF; expect ambiguity.
- `edge_multiple_frames`: places motif-bearing ORFs in forward frames +1 and +2; expect ambiguity.
- `edge_reverse_fallback`: reverse complement of a synthetic ORF; expect reverse-strand fallback if no forward candidate exists.

## Motifs

`../tests/fixtures/synthetic_test_motifs.txt` gives the common start motif `KQW` and end motif `HSHHSH`. The start is included in antibody extraction; the end is excluded. The end marker is followed by an artificial FLAG-like tail. Dataset A is expected to produce one unique forward-frame translation per record. Dataset B is for checking statuses, warnings, and continued processing; use the descriptions above as expected outcomes.
