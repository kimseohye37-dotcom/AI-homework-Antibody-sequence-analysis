# Antibody Sequence Similarity Analysis and Clustering Tool

The project provides a Streamlit application that connects DNA translation,
motif-delimited antibody extraction, local ANARCII IMGT numbering, and protein
sequence similarity analysis. The included sequence examples are synthetic
software test data.

## Run the application

Install the dependencies and start the local interface from the project root:

```bash
python -m pip install -r requirements.txt
python -m streamlit run app.py
```

Enter the amino-acid motif immediately before the antibody region and the motif
at the end of that region. The start boundary is excluded and the end boundary
is included. Both motifs must occur in the same unique translated reading-frame
candidate. A 90% identity threshold is used for clustering and shown in the
results. The interface displays per-record outcomes, extracted sequences,
identity matrix, clusters, medoids, plots, and downloads.

Start-motif matching first searches for an exact paired candidate. If none is
found, it allows up to one amino-acid mismatch by default; this limit is
configurable through `max_start_mismatches` in the translation and pipeline
APIs. Similar matches are labeled separately and multiple candidates are
reported as ambiguous rather than selected automatically.

The program writes `translated_all.fasta`, `antibody_only.fasta`,
`antibody_analysis.xlsx`, `clustering_results.zip`, `processing_report.csv`,
`analysis_status.csv`, similarity and cluster CSVs, and PNG plots to a
temporary per-run folder. The four requested outputs are separate downloads.
The workbook's `Antibody_Annotation` sheet preserves the agreed ten columns;
CDR1, CDR2, and CDR3 are collected from IMGT-numbered positions. The separate
`Annotation_Status` sheet records numbering, chain classification, score,
region sequences, ambiguity, and per-record failure details. Cluster
assignments, medoid representatives, matrix, plots, and representative FASTA
are kept in `clustering_results.zip`.

## Pairwise identity definition

Each pair is aligned globally with Biopython `PairwiseAligner` using BLOSUM62,
gap-open score `-10.0`, and gap-extension score `-0.5`. Identity is:

```text
100 * (number of alignment columns containing the same residue)
    / (total number of alignment columns)
```

All columns count in the denominator, including columns containing a gap,
including terminal gaps. Ambiguous amino-acid symbols are retained and only
identical symbols count as matches. Invalid symbols and stop codons fail the
affected record; the record is reported in `cluster_assignments.csv` and
excluded from comparisons. If FASTA IDs are duplicated, the original ID is
preserved in the result CSV and a record-index suffix makes matrix labels unique.

## Clustering and representatives

The CSV matrices and cluster summaries report identity as a percentage. In the
returned Python `similarity_matrix`, identity is a fraction from 0 to 1. The
identity matrix is converted to distances by `1 - identity_fraction`.
SciPy complete-linkage hierarchical clustering is cut at distance
`1 - threshold`, where `threshold` is an identity fraction from 0 to 1. The
representative is the clone with the highest average identity to other members
of its cluster. Tied medoids are all reported; a singleton is its own medoid.

## Run the similarity analysis

Install dependencies:

```bash
python -m pip install -r requirements.txt
```

Call the Python API with a protein FASTA path and a threshold. For example:

```python
from src.sequence_similarity import analyze_sequence_similarity

result = analyze_sequence_similarity(
    "examples/synthetic_ground_truth.fasta",
    output_dir="output/similarity",
    threshold=0.90,
)
print(result.output_paths)
```

The module writes:

- `pairwise_similarity_matrix.csv`
- `cluster_assignments.csv`
- `representative_clones.csv`
- `similarity_heatmap.png`
- `clustering_dendrogram.png`

This similarity module is also callable independently of the Streamlit
interface. Local IMGT numbering is performed by ANARCII for extracted antibody
sequences in the end-to-end pipeline. VH/VL splitting and CDR-specific
similarity are not implemented.

## Tests

Running the tests is optional for users who only want to use the application.
Developers and evaluators can install the project and test dependencies, then
run the full suite to verify the implementation:

```bash
python -m pip install -r requirements.txt
python -m pytest -q
```

`tests/test_sequence_similarity.py` uses synthetic sequences for identical,
high-identity, low-identity, different-length, insertion/deletion, singleton,
duplicate-ID, medoid-tie, and output-file cases. No laboratory sequences are
used.
