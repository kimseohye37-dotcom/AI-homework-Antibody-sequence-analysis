"""Streamlit interface for antibody DNA sequence analysis."""

from __future__ import annotations

from pathlib import Path
from tempfile import mkdtemp

import pandas as pd
import streamlit as st

from src.analysis_pipeline import (
    DEFAULT_IDENTITY_THRESHOLD,
    PipelineResult,
    analyze_dna_fasta,
    get_annotation_preview,
)
from src.sequence_translation import DEFAULT_MAX_START_MISMATCHES


st.set_page_config(page_title="Antibody Sequence Analysis", layout="wide")
st.title("Antibody Sequence Analysis")
st.write(
    "Upload a multi-FASTA DNA file and provide amino-acid boundary motifs. "
    "The start motif marks the sequence immediately before the antibody region "
    "and is excluded; the end motif marks its final residues and is included."
)

uploaded = st.file_uploader(
    "Multi-FASTA DNA file",
    type=["fasta", "fa", "fas", "fna", "txt"],
    help="Each FASTA record should contain one DNA sequence.",
)
left, right = st.columns(2)
with left:
    start_motif = st.text_input(
        "Start boundary motif (translated amino acids)",
        placeholder="Enter the amino-acid motif immediately before the antibody region",
    )
with right:
    end_motif = st.text_input(
        "End boundary motif (translated amino acids)",
        placeholder="Enter the final amino-acid motif of the antibody region",
    )

st.caption(f"Clustering identity threshold: {DEFAULT_IDENTITY_THRESHOLD:.0%}")
st.caption(
    "The exact start motif is preferred. If no exact paired candidate exists, "
    f"a start motif with up to {DEFAULT_MAX_START_MISMATCHES} mismatch is considered and labeled similar."
)
run = st.button("Analyze sequences", type="primary", disabled=not uploaded or not start_motif.strip() or not end_motif.strip())

if run:
    try:
        output_dir = Path(mkdtemp(prefix="antibody_sequence_analysis_"))
        with st.spinner("Translating, extracting, comparing, and clustering sequences…"):
            result = analyze_dna_fasta(
                uploaded.getvalue(),
                start_motif,
                end_motif,
                output_dir,
                threshold=DEFAULT_IDENTITY_THRESHOLD,
                input_filename=uploaded.name,
            )
        st.session_state["analysis_result"] = result
        st.session_state["analysis_output_dir"] = str(output_dir)
    except (ValueError, OSError, UnicodeError) as exc:
        st.error(f"The analysis could not be completed: {exc}")

result = st.session_state.get("analysis_result")
output_dir_text = st.session_state.get("analysis_output_dir")
if isinstance(result, PipelineResult) and output_dir_text:
    output_dir = Path(output_dir_text)
    st.subheader("Analysis summary")
    a, b, c, d = st.columns(4)
    a.metric("Input sequences", result.input_count)
    b.metric("Extraction succeeded", result.extracted_count)
    c.metric("Extraction failed or ambiguous", result.failed_extraction_count)
    d.metric("Clustering threshold", f"{result.identity_threshold:.0%}")

    st.subheader("Analysis Results Download")
    download_columns = st.columns(4)
    for column, key, label in zip(
        download_columns,
        ("translated_fasta", "antibody_fasta", "analysis_workbook", "clustering_archive"),
        ("translated_all.fasta", "antibody_only.fasta", "antibody_analysis.xlsx", "clustering_results.zip"),
    ):
        path = result.output_paths.get(key)
        if path and path.exists():
            mime = (
                "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet"
                if path.suffix == ".xlsx"
                else "application/zip" if path.suffix == ".zip" else "text/plain"
            )
            column.download_button(label, path.read_bytes(), file_name=path.name, mime=mime)

    st.subheader("Antibody Annotation Preview")
    annotation_columns = [
        "ID", "Full_read", "VHH_aa", "CDR1_len", "CDR2_len", "CDR3_len",
        "CDR1", "CDR2", "CDR3", "VHH_AA_sequence",
    ]
    annotation_preview = pd.DataFrame(
        get_annotation_preview(result), columns=annotation_columns
    )
    st.dataframe(
        annotation_preview,
        width="stretch",
        height=420,
        hide_index=True,
        column_config={
            "Full_read": st.column_config.TextColumn(width="large"),
            "VHH_AA_sequence": st.column_config.TextColumn(width="large"),
        },
    )

    extraction_by_index = {item.record_index: item for item in result.extractions}
    annotation_by_index = {item.record_index: item for item in result.annotations}
    st.subheader("Extracted Antibody Sequences and Record Status")
    sequence_rows = []
    for translation in result.translations:
        extraction = extraction_by_index[translation.record_index]
        annotation = annotation_by_index[translation.record_index]
        sequence_rows.append({
            "record_id": translation.record_id,
            "record_index": translation.record_index,
            "frame": translation.reading_frame or "",
            "strand": translation.strand or "",
            "input_start_motif": translation.input_start_motif or start_motif.strip().upper(),
            "detected_start_motif": translation.matched_start_motif or extraction.detected_start_motif or "",
            "start_mismatch_count": (
                translation.start_mismatch_count
                if translation.start_mismatch_count is not None
                else extraction.start_mismatch_count
            ),
            "start_match_type": translation.start_match_type or extraction.start_match_type or "",
            "end_motif_position": extraction.tag_start_position or "",
            "translation_status": translation.status,
            "translation_failure_reason": "; ".join(translation.failure_reasons),
            "translation_diagnostics": "; ".join(translation.diagnostics),
            "extraction_status": extraction.status,
            "extraction_failure_reason": "; ".join(extraction.failure_reasons),
            "extraction_diagnostics": "; ".join(extraction.diagnostics),
            "IMGT_annotation_status": annotation.status,
            "IMGT_annotation_failure_reason": annotation.error,
            "antibody_sequence": extraction.antibody_sequence or "",
            "technical_details": "; ".join(dict.fromkeys([*translation.error_details, *extraction.error_details])),
            "candidate_details": "; ".join(
                f"{item.get('reading_frame')}: {item.get('actual_start_motif')} "
                f"({item.get('mismatch_count')} mismatch; end {item.get('end_position')})"
                for item in translation.candidate_details
            ),
        })
    st.dataframe(pd.DataFrame(sequence_rows), width="stretch", hide_index=True)
    failed_rows = [
        row for row in sequence_rows
        if row["extraction_status"] != "success"
    ]
    if failed_rows:
        st.subheader("Extraction Failures and Diagnostics")
        st.dataframe(
            pd.DataFrame(failed_rows)[[
                "record_id", "extraction_failure_reason", "input_start_motif",
                "detected_start_motif", "end_motif_position", "candidate_details",
                "extraction_diagnostics", "IMGT_annotation_status",
                "IMGT_annotation_failure_reason",
            ]],
            width="stretch",
            hide_index=True,
        )

    if result.similarity is not None:
        st.subheader("Pairwise Sequence Identity")
        matrix = pd.DataFrame(
            result.similarity.similarity_matrix * 100,
            index=result.similarity.matrix_ids,
            columns=result.similarity.matrix_ids,
        )
        st.dataframe(matrix.style.format("{:.2f}%"), width="stretch")

        st.subheader("Clustering and Medoid Representatives")
        st.dataframe(pd.DataFrame(result.similarity.cluster_assignments), width="stretch", hide_index=True)
        st.dataframe(pd.DataFrame(result.similarity.representatives), width="stretch", hide_index=True)

        heatmap = result.output_paths.get("heatmap")
        dendrogram = result.output_paths.get("dendrogram")
        st.subheader("Heatmap")
        if heatmap and heatmap.exists():
            st.image(str(heatmap), caption="Pairwise similarity heatmap", width="stretch")
        st.subheader("Dendrogram")
        if dendrogram and dendrogram.exists():
            st.image(str(dendrogram), caption="Hierarchical clustering dendrogram", width="stretch")
    else:
        st.info("No antibody sequence was successfully extracted, so pairwise comparison and clustering were not run.")

