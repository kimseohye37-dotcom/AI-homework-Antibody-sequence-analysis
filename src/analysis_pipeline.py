"""End-to-end DNA FASTA analysis orchestration for the user application."""

from __future__ import annotations

import csv
import math
import posixpath
import re
import threading
from datetime import datetime, timedelta
from io import BytesIO
from dataclasses import dataclass, field
from io import StringIO
from pathlib import Path
from typing import TextIO
from zipfile import ZIP_DEFLATED, ZipFile
from xml.etree import ElementTree
from xml.sax.saxutils import escape

import matplotlib.pyplot as plt
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from src.antibody_extraction import AntibodyExtractionResult, extract_antibody_region
from src.processing_report import write_processing_report_csv
from src.imgt_annotation import ImgtAnnotationResult, annotate_vhh_sequences
from src.sequence_similarity import SimilarityAnalysisResult, analyze_sequence_similarity
from src.sequence_translation import (
    DEFAULT_MAX_START_MISMATCHES,
    TranslationResult,
    translate_fasta,
)


DEFAULT_IDENTITY_THRESHOLD = 0.90
_RUN_TIMESTAMP_LOCK = threading.Lock()
_LAST_RUN_TIMESTAMP: datetime | None = None


def _new_run_timestamp() -> str:
    """Return a second-resolution, process-unique timestamp for result names."""
    global _LAST_RUN_TIMESTAMP
    current = datetime.now().replace(microsecond=0)
    with _RUN_TIMESTAMP_LOCK:
        if _LAST_RUN_TIMESTAMP is not None and current <= _LAST_RUN_TIMESTAMP:
            current = _LAST_RUN_TIMESTAMP + timedelta(seconds=1)
        _LAST_RUN_TIMESTAMP = current
    return current.strftime("%Y%m%d_%H%M%S")


def _safe_input_stem(source: str | bytes | Path | TextIO, input_filename: str | None) -> str:
    if input_filename:
        filename = Path(input_filename.replace("\\", "/")).name
    elif isinstance(source, Path):
        filename = source.name
    else:
        filename = "input.fasta"
    stem = Path(filename).stem
    safe = re.sub(r"[^A-Za-z0-9_-]+", "_", stem).strip("_-")
    return safe or "input"


@dataclass
class PipelineResult:
    """Per-record outcomes, optional similarity data, and generated artifacts."""

    translations: list[TranslationResult]
    extractions: list[AntibodyExtractionResult]
    similarity: SimilarityAnalysisResult | None
    output_paths: dict[str, Path]
    identity_threshold: float
    annotations: list[ImgtAnnotationResult] = field(default_factory=list)
    annotation_preview: list[dict[str, object]] = field(default_factory=list)

    @property
    def input_count(self) -> int:
        return len(self.translations)

    @property
    def extracted_count(self) -> int:
        return sum(item.status == "success" for item in self.extractions)

    @property
    def failed_extraction_count(self) -> int:
        return self.input_count - self.extracted_count


def read_annotation_preview_from_workbook(path: str | Path) -> list[dict[str, object]]:
    """Read the annotation sheet from the generated XLSX without extra packages."""
    namespace = {
        "main": "http://schemas.openxmlformats.org/spreadsheetml/2006/main",
        "rel": "http://schemas.openxmlformats.org/officeDocument/2006/relationships",
        "package": "http://schemas.openxmlformats.org/package/2006/relationships",
    }
    with ZipFile(path) as workbook:
        workbook_root = ElementTree.fromstring(workbook.read("xl/workbook.xml"))
        relationships = ElementTree.fromstring(
            workbook.read("xl/_rels/workbook.xml.rels")
        )
        relation_targets = {
            relation.attrib["Id"]: relation.attrib["Target"]
            for relation in relationships.findall("package:Relationship", namespace)
        }
        annotation_sheet = next(
            sheet for sheet in workbook_root.findall(".//main:sheet", namespace)
            if sheet.attrib["name"] == "Antibody_Annotation"
        )
        relation_id = annotation_sheet.attrib[f"{{{namespace['rel']}}}id"]
        target = relation_targets[relation_id]
        sheet_path = (
            target.lstrip("/")
            if target.startswith("/")
            else posixpath.normpath(posixpath.join("xl", target))
        )
        sheet_root = ElementTree.fromstring(workbook.read(sheet_path))

    def column_number(cell_reference: str) -> int:
        value = 0
        for character in re.match(r"[A-Z]+", cell_reference).group(0):
            value = value * 26 + ord(character) - ord("A") + 1
        return value

    parsed_rows: list[dict[int, object]] = []
    for row in sheet_root.findall(".//main:sheetData/main:row", namespace):
        cells: dict[int, object] = {}
        for cell in row.findall("main:c", namespace):
            column = column_number(cell.attrib["r"])
            inline_text = cell.find("main:is/main:t", namespace)
            if inline_text is not None:
                value: object = inline_text.text or ""
            else:
                raw_value = cell.findtext("main:v", default="", namespaces=namespace)
                try:
                    value = int(raw_value)
                except ValueError:
                    try:
                        value = float(raw_value)
                    except ValueError:
                        value = raw_value
            cells[column] = value
        parsed_rows.append(cells)

    if not parsed_rows:
        return []
    headers = [str(parsed_rows[0].get(index, "")) for index in range(1, max(parsed_rows[0]) + 1)]
    return [
        {header: row.get(index, "") for index, header in enumerate(headers, start=1)}
        for row in parsed_rows[1:]
    ]


def get_annotation_preview(result: PipelineResult) -> list[dict[str, object]]:
    """Use pipeline rows, falling back to its workbook for older session objects."""
    preview = getattr(result, "annotation_preview", None)
    if preview is not None:
        return preview
    workbook_path = result.output_paths.get("analysis_workbook")
    if workbook_path is None or not Path(workbook_path).is_file():
        raise AttributeError(
            "The analysis result has no annotation preview and its workbook is unavailable."
        )
    return read_annotation_preview_from_workbook(workbook_path)


def create_result_archive(result: PipelineResult) -> bytes:
    """Return every generated result file in a downloadable ZIP bundle."""
    content = BytesIO()
    with ZipFile(content, "w", compression=ZIP_DEFLATED) as archive:
        for path in result.output_paths.values():
            if path.exists():
                parent = path.parent.name
                archive.write(path, arcname=f"{parent}/{path.name}" if parent == "similarity" else path.name)
    return content.getvalue()


def _source_text(source: str | bytes | Path | TextIO) -> str | Path | TextIO:
    if isinstance(source, bytes):
        return source.decode("utf-8-sig")
    return source


def _unique_record_ids(translations: list[TranslationResult]) -> dict[int, str]:
    totals: dict[str, int] = {}
    for item in translations:
        totals[item.record_id] = totals.get(item.record_id, 0) + 1
    return {
        item.record_index: (
            f"{item.record_id}|record_{item.record_index}"
            if totals[item.record_id] > 1
            else item.record_id
        )
        for item in translations
    }


def _full_read_translation(
    translation: TranslationResult,
    extraction: AntibodyExtractionResult,
    end_motif: str,
) -> str | None:
    """Keep the chosen frame through the first stop after the end boundary.

    Some full reads contain upstream vector/non-coding sequence that produces
    in-frame stops before the user-delimited antibody construct. Those stops
    remain visible, but must not truncate the sequence before its end motif and
    downstream tag can be inspected.
    """
    protein = translation.selected_frame_sequence
    if protein is None:
        return translation.translated_sequence
    if extraction.tag_start_position is None:
        return translation.translated_sequence or protein
    after_end = extraction.tag_start_position - 1 + len(end_motif)
    stop_position = protein.find("*", after_end)
    return protein[: stop_position + 1] if stop_position >= 0 else protein


def _write_fasta(path: Path, records: list[tuple[str, str]]) -> None:
    seq_records = [SeqRecord(Seq(sequence), id=record_id, description="") for record_id, sequence in records]
    with path.open("w", encoding="utf-8", newline="\n") as handle:
        SeqIO.write(seq_records, handle, "fasta")


def _write_analysis_status(
    path: Path,
    translations: list[TranslationResult],
    extractions: list[AntibodyExtractionResult],
) -> None:
    extraction_by_index = {item.record_index: item for item in extractions}
    with path.open("w", encoding="utf-8-sig", newline="") as handle:
        fields = [
            "record_id", "record_index", "reading_frame", "strand",
            "translation_status", "input_start_motif", "detected_start_motif",
            "start_mismatch_count", "start_match_type", "tag_start_position",
            "candidate_details", "translation_failure_reason", "translation_diagnostics",
            "extraction_status", "extraction_failure_reason", "extraction_diagnostics",
            "similarity_status", "reason",
        ]
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for translation in translations:
            extraction = extraction_by_index[translation.record_index]
            included = extraction.status == "success"
            reasons = [*translation.error_details, *extraction.error_details]
            writer.writerow({
                "record_id": translation.record_id,
                "record_index": translation.record_index,
                "reading_frame": translation.reading_frame or "",
                "strand": translation.strand or "",
                "translation_status": translation.status,
                "input_start_motif": translation.input_start_motif or extraction.input_start_motif or "",
                "detected_start_motif": translation.matched_start_motif or extraction.detected_start_motif or "",
                "start_mismatch_count": (
                    translation.start_mismatch_count
                    if translation.start_mismatch_count is not None
                    else extraction.start_mismatch_count if extraction.start_mismatch_count is not None else ""
                ),
                "start_match_type": translation.start_match_type or extraction.start_match_type or "",
                "tag_start_position": extraction.tag_start_position or "",
                "candidate_details": "; ".join(
                    f"{item.get('reading_frame')}:{item.get('actual_start_motif')} "
                    f"({item.get('mismatch_count')} mismatch; end {item.get('end_position')})"
                    for item in translation.candidate_details
                ),
                "translation_failure_reason": "; ".join(translation.failure_reasons),
                "translation_diagnostics": "; ".join(translation.diagnostics),
                "extraction_status": extraction.status,
                "extraction_failure_reason": "; ".join(extraction.failure_reasons),
                "extraction_diagnostics": "; ".join(extraction.diagnostics),
                "similarity_status": "included" if included else "excluded",
                "reason": "; ".join(dict.fromkeys(reasons)),
            })


def _write_analysis_workbook(
    path: Path,
    translations: list[TranslationResult],
    extractions: list[AntibodyExtractionResult],
    similarity: SimilarityAnalysisResult | None,
    ids_by_index: dict[int, str],
    end_motif: str,
    annotations_by_index: dict[int, ImgtAnnotationResult],
) -> list[dict[str, object]]:
    """Write the fixed annotation schema and a separate annotation-status sheet."""
    extraction_by_index = {item.record_index: item for item in extractions}
    headers = [
        "ID", "Full_read", "VHH_aa", "CDR1_len", "CDR2_len", "CDR3_len",
        "CDR1", "CDR2", "CDR3", "VHH_AA_sequence",
    ]
    rows: list[list[object]] = [headers]
    status_rows: list[list[object]] = [["ID", "Annotation_status", "Reason"]]
    for translation in translations:
        extraction = extraction_by_index[translation.record_index]
        sequence = extraction.antibody_sequence if extraction.status == "success" else None
        annotation = annotations_by_index[translation.record_index]
        full_read = _full_read_translation(translation, extraction, end_motif)
        record_id = ids_by_index[translation.record_index]
        rows.append([
            record_id,
            full_read or "",
            len(sequence) if sequence else None,
            len((annotation.regions or {}).get("CDR1", "")) if annotation.status == "success" else None,
            len((annotation.regions or {}).get("CDR2", "")) if annotation.status == "success" else None,
            len((annotation.regions or {}).get("CDR3", "")) if annotation.status == "success" else None,
            (annotation.regions or {}).get("CDR1", "") if annotation.status == "success" else "",
            (annotation.regions or {}).get("CDR2", "") if annotation.status == "success" else "",
            (annotation.regions or {}).get("CDR3", "") if annotation.status == "success" else "",
            sequence,
        ])
        status_row = annotation.status_row(record_id)
        status_row.update({
            "Expected_start_motif": translation.input_start_motif or extraction.input_start_motif or "",
            "Detected_start_motif": translation.matched_start_motif or extraction.detected_start_motif or "",
            "Start_mismatch_count": (
                translation.start_mismatch_count
                if translation.start_mismatch_count is not None
                else extraction.start_mismatch_count if extraction.start_mismatch_count is not None else ""
            ),
            "Start_match_type": translation.start_match_type or extraction.start_match_type or "",
            "Expected_end_motif": end_motif,
            "Detected_end_motif_position": extraction.tag_start_position or "",
            "Extraction_candidate_details": "; ".join(
                f"{item.get('reading_frame')}:{item.get('actual_start_motif')} "
                f"({item.get('mismatch_count')} mismatch; end {item.get('end_position')})"
                for item in translation.candidate_details
            ),
            "Translation_status": translation.status,
            "Reading_frame": translation.reading_frame or "",
            "Strand": translation.strand or "",
            "Translation_failure_reason": "; ".join(translation.failure_reasons),
            "Translation_diagnostics": "; ".join(translation.diagnostics),
            "Extraction_status": extraction.status,
            "Extraction_failure_reason": "; ".join(extraction.failure_reasons),
            "Extraction_diagnostics": "; ".join(extraction.diagnostics),
        })
        status_rows.append(list(status_row.values()))

    status_rows[0] = list(next(iter(annotations_by_index.values())).status_row("ID").keys()) if annotations_by_index else [
        "ID", "Annotation_status", "Numbering_scheme", "Chain_type", "Score", "FR1", "CDR1", "FR2",
        "CDR2", "FR3", "CDR3", "FR4", "Numbering_result", "Ambiguity",
        "IMGT_annotation_failure_reason",
    ]
    status_rows[0].extend([
        "Expected_start_motif", "Detected_start_motif", "Start_mismatch_count", "Start_match_type",
        "Expected_end_motif", "Detected_end_motif_position", "Extraction_candidate_details",
        "Translation_status", "Reading_frame", "Strand", "Translation_failure_reason",
        "Translation_diagnostics", "Extraction_status", "Extraction_failure_reason",
        "Extraction_diagnostics",
    ])

    def column_name(number: int) -> str:
        result = ""
        while number:
            number, remainder = divmod(number - 1, 26)
            result = chr(65 + remainder) + result
        return result

    def make_sheet_xml(sheet_rows: list[list[object]]) -> str:
        xml_rows: list[str] = []
        for row_number, row in enumerate(sheet_rows, 1):
            cells: list[str] = []
            for column_number, value in enumerate(row, 1):
                if value is None or value == "":
                    continue
                ref = f"{column_name(column_number)}{row_number}"
                if isinstance(value, (int, float)) and not isinstance(value, bool):
                    cells.append(f'<c r="{ref}"><v>{value}</v></c>')
                else:
                    cells.append(
                        f'<c r="{ref}" t="inlineStr"><is><t xml:space="preserve">'
                        f'{escape(str(value))}</t></is></c>'
                    )
            xml_rows.append(f'<row r="{row_number}">{"".join(cells)}</row>')
        last_col = column_name(len(sheet_rows[0]))
        return (
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">'
            '<sheetViews><sheetView workbookViewId="0"><pane ySplit="1" topLeftCell="A2" '
            'activePane="bottomLeft" state="frozen"/></sheetView></sheetViews>'
            f'<sheetData>{"".join(xml_rows)}</sheetData>'
            f'<autoFilter ref="A1:{last_col}{len(sheet_rows)}"/>'
            '</worksheet>'
        )

    workbook_xml = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main" '
        'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships">'
        '<sheets><sheet name="Antibody_Annotation" sheetId="1" r:id="rId1"/>'
        '<sheet name="Annotation_Status" sheetId="2" r:id="rId2"/></sheets></workbook>'
    )
    with ZipFile(path, "w", compression=ZIP_DEFLATED) as workbook:
        workbook.writestr(
            "[Content_Types].xml",
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">'
            '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'
            '<Default Extension="xml" ContentType="application/xml"/>'
            '<Override PartName="/xl/workbook.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"/>'
            '<Override PartName="/xl/worksheets/sheet1.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/>'
            '<Override PartName="/xl/worksheets/sheet2.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/>'
            '</Types>',
        )
        workbook.writestr(
            "_rels/.rels",
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
            '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="xl/workbook.xml"/>'
            '</Relationships>',
        )
        workbook.writestr("xl/workbook.xml", workbook_xml)
        workbook.writestr(
            "xl/_rels/workbook.xml.rels",
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
            '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet" Target="worksheets/sheet1.xml"/>'
            '<Relationship Id="rId2" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet" Target="worksheets/sheet2.xml"/>'
            '</Relationships>',
        )
        workbook.writestr("xl/worksheets/sheet1.xml", make_sheet_xml(rows))
        workbook.writestr("xl/worksheets/sheet2.xml", make_sheet_xml(status_rows))
    return [dict(zip(headers, row)) for row in rows[1:]]


def _write_representative_fasta(
    path: Path,
    similarity: SimilarityAnalysisResult | None,
    extractions: list[AntibodyExtractionResult],
    ids_by_index: dict[int, str],
) -> None:
    extraction_by_index = {item.record_index: item for item in extractions}
    records: list[tuple[str, str]] = []
    if similarity:
        for representative in similarity.representatives:
            record_indices = str(representative["representative_record_indices"])
            for raw_index in record_indices.split(";"):
                if not raw_index:
                    continue
                index = int(raw_index)
                extraction = extraction_by_index.get(index)
                if extraction and extraction.antibody_sequence:
                    records.append((ids_by_index[index], extraction.antibody_sequence))
    _write_fasta(path, records)


def _write_clustering_archive(path: Path, output_paths: dict[str, Path]) -> None:
    members = (
        ("cluster_assignments", "cluster_assignments.csv"),
        ("representatives", "representative_clones.csv"),
        ("similarity_matrix", "pairwise_similarity_matrix.csv"),
        ("heatmap", "similarity_heatmap.png"),
        ("dendrogram", "clustering_dendrogram.png"),
        ("representative_fasta", "representative_clones.fasta"),
    )
    with ZipFile(path, "w", compression=ZIP_DEFLATED) as archive:
        for key, filename in members:
            member_path = output_paths[key]
            if member_path.exists():
                archive.write(member_path, arcname=filename)


def _write_empty_similarity_artifacts(output_dir: Path) -> dict[str, Path]:
    output_dir.mkdir(parents=True, exist_ok=True)
    paths = {
        "similarity_matrix": output_dir / "pairwise_similarity_matrix.csv",
        "cluster_assignments": output_dir / "cluster_assignments.csv",
        "representatives": output_dir / "representative_clones.csv",
        "heatmap": output_dir / "similarity_heatmap.png",
        "dendrogram": output_dir / "clustering_dendrogram.png",
    }
    paths["similarity_matrix"].write_text("clone_id\n", encoding="utf-8-sig")
    paths["cluster_assignments"].write_text(
        "clone_id,record_index,display_id,status,cluster_id,cluster_size,mean_identity_within_cluster,is_medoid_candidate,cluster_representative_candidates,error\n",
        encoding="utf-8-sig",
    )
    paths["representatives"].write_text(
        "cluster_id,cluster_size,representative_clone_ids,representative_record_indices,mean_identity_within_cluster,selection_status,member_clone_ids\n",
        encoding="utf-8-sig",
    )
    for key, title in (("heatmap", "No antibody sequences available for comparison"), ("dendrogram", "No clusters available")):
        fig, ax = plt.subplots(figsize=(7, 4))
        ax.text(0.5, 0.5, title, ha="center", va="center", wrap=True)
        ax.set_axis_off()
        fig.tight_layout()
        fig.savefig(paths[key], dpi=160)
        plt.close(fig)
    return paths


def analyze_dna_fasta(
    source: str | bytes | Path | TextIO,
    start_motif: str,
    end_motif: str,
    output_dir: str | Path,
    threshold: float = DEFAULT_IDENTITY_THRESHOLD,
    max_start_mismatches: int = DEFAULT_MAX_START_MISMATCHES,
    *,
    input_filename: str | None = None,
) -> PipelineResult:
    """Translate DNA reads, extract between user motifs, and analyze proteins.

    The start motif is treated as the boundary immediately before the antibody
    region and is excluded. The end motif is treated as the last antibody motif
    and is included. A frame is accepted only when both motifs co-occur in a
    unique, ordered candidate. Ambiguous or failed records remain in reports.
    """
    start = start_motif.strip().upper() if isinstance(start_motif, str) else ""
    end = end_motif.strip().upper() if isinstance(end_motif, str) else ""
    if not start or not end:
        raise ValueError("Both amino-acid boundary motifs are required.")
    if not isinstance(threshold, (int, float)) or not math.isfinite(threshold) or not 0 <= threshold <= 1:
        raise ValueError("threshold must be a finite identity fraction between 0 and 1.")
    input_stem = _safe_input_stem(source, input_filename)
    run_timestamp = _new_run_timestamp()

    translations = translate_fasta(
        _source_text(source),
        start,
        end,
        max_start_mismatches=max_start_mismatches,
    )
    extractions = [
        extract_antibody_region(
            item,
            start,
            end,
            include_start_motif=False,
            include_tag_motif=True,
        )
        for item in translations
    ]

    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    ids_by_index = _unique_record_ids(translations)
    extraction_by_index = {item.record_index: item for item in extractions}
    translated_records = []
    for item in translations:
        if item.status != "success":
            continue
        full_read = _full_read_translation(
            item, extraction_by_index[item.record_index], end
        )
        if full_read is not None:
            translated_records.append((ids_by_index[item.record_index], full_read))
    antibody_records = [
        (ids_by_index[item.record_index], item.antibody_sequence)
        for item in extractions
        if item.status == "success" and item.antibody_sequence is not None
    ]

    paths: dict[str, Path] = {
        "translated_fasta": out / f"translated_all_{input_stem}_{run_timestamp}.fasta",
        "antibody_fasta": out / f"antibody_only_{input_stem}_{run_timestamp}.fasta",
        "analysis_workbook": out / f"antibody_analysis_{input_stem}_{run_timestamp}.xlsx",
        "clustering_archive": out / f"clustering_results_{input_stem}_{run_timestamp}.zip",
        "representative_fasta": out / "similarity" / "representative_clones.fasta",
        "processing_report": out / "processing_report.csv",
        "analysis_status": out / "analysis_status.csv",
    }
    _write_fasta(paths["translated_fasta"], translated_records)
    _write_fasta(paths["antibody_fasta"], antibody_records)
    write_processing_report_csv(translations, extractions, paths["processing_report"])
    _write_analysis_status(paths["analysis_status"], translations, extractions)

    similarity: SimilarityAnalysisResult | None = None
    if antibody_records:
        protein_fasta = "".join(f">{record_id}\n{sequence}\n" for record_id, sequence in antibody_records)
        similarity = analyze_sequence_similarity(
            StringIO(protein_fasta), out / "similarity", threshold=threshold
        )
        paths.update(similarity.output_paths)
    else:
        paths.update(_write_empty_similarity_artifacts(out / "similarity"))

    annotatable = [
        (item.record_index, ids_by_index[item.record_index], extraction_by_index[item.record_index].antibody_sequence)
        for item in translations
        if extraction_by_index[item.record_index].status == "success"
        and extraction_by_index[item.record_index].antibody_sequence
    ]
    annotations_by_index = annotate_vhh_sequences(annotatable)
    for item in translations:
        if item.record_index not in annotations_by_index:
            annotations_by_index[item.record_index] = ImgtAnnotationResult(
                record_index=item.record_index,
                status="not_attempted",
                error="IMGT numbering was not attempted because antibody extraction failed.",
            )

    _write_representative_fasta(
        paths["representative_fasta"], similarity, extractions, ids_by_index
    )
    annotation_preview = _write_analysis_workbook(
        paths["analysis_workbook"], translations, extractions, similarity,
        ids_by_index, end, annotations_by_index,
    )
    _write_clustering_archive(paths["clustering_archive"], paths)

    return PipelineResult(
        translations=translations,
        extractions=extractions,
        similarity=similarity,
        output_paths=paths,
        identity_threshold=threshold,
        annotations=[annotations_by_index[item.record_index] for item in translations],
        annotation_preview=annotation_preview,
    )


__all__ = [
    "DEFAULT_IDENTITY_THRESHOLD", "PipelineResult", "analyze_dna_fasta",
    "create_result_archive", "get_annotation_preview",
    "read_annotation_preview_from_workbook",
]
