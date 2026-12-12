"""Describe reported combined-CDS translations without changing consequences.

Positions are translation-string indices, not homologous reference residues.
An empty evaluated alternate can be a genuine zero-length model projection;
an unevaluated blank is unavailable information and must remain blank.
"""

from collections import Counter

from .boundaries import write_table

FIELDS = [
    "sample",
    "feature_id",
    "source_status",
    "source_term",
    "source_warning",
    "observation_status",
    "reference_translation_characters",
    "alternate_translation_characters",
    "reference_first_stop_translation_index_1based",
    "alternate_first_stop_translation_index_1based",
    "reference_stop_state",
    "alternate_stop_state",
    "reference_internal_stop_observed",
    "alternate_internal_stop_observed",
    "reference_prefix_characters",
    "alternate_prefix_characters",
    "reference_prefix_before_stop",
    "alternate_prefix_before_stop",
    "reported_prefixes_equal",
    "reported_full_translations_equal",
    "net_frame_restoration_reported",
    "frame_restored_with_internal_stop",
    "frame_restored_translation_differs",
    "observation_note",
]


def describe(protein):
    first = protein.find("*")
    internal = "*" in protein[:-1]
    state = (
        "empty_translation"
        if not protein
        else "internal_stop_observed"
        if internal
        else "terminal_stop_observed"
        if protein.endswith("*")
        else "no_stop_observed"
    )
    prefix = protein if first < 0 else protein[:first]
    return {
        "translation_characters": len(protein),
        "first_stop_translation_index_1based": first + 1 if first >= 0 else "",
        "stop_state": state,
        "internal_stop_observed": internal,
        "prefix_characters": len(prefix),
        "prefix_before_stop": prefix,
    }


def observe(source):
    row = dict.fromkeys(FIELDS, "")
    row.update(
        sample=source["sample"],
        feature_id=source["feature_id"],
        source_status=source["interpretation_status"],
        source_term=source["term"],
        source_warning=source.get("warning", ""),
    )
    if source["interpretation_status"] != "evaluated":
        row.update(
            observation_status="unavailable_source_interpretation",
            observation_note="Source interpretation is unresolved; blank translations are not treated as gene loss, identity, or stop absence.",
        )
        return row
    for label in ["reference", "alternate"]:
        protein = source["protein_ref" if label == "reference" else "protein_alt"]
        row.update({label + "_" + key: value for key, value in describe(protein).items()})
    same = source["protein_ref"] == source["protein_alt"]
    restored = "frameshift_with_net_frame_restored" in source["term"].split("&")
    row.update(
        observation_status="observed_reported_translations",
        reported_prefixes_equal=row["reference_prefix_before_stop"] == row["alternate_prefix_before_stop"],
        reported_full_translations_equal=same,
        net_frame_restoration_reported=restored,
        frame_restored_with_internal_stop=restored and row["alternate_internal_stop_observed"],
        frame_restored_translation_differs=restored and not same,
        observation_note="Reported string observations only; no expressed-protein, functional-rescue, HGVS or stop-gain/loss consequence is inferred.",
    )
    return row


def write_audit(cds, path):
    required = {"sample", "feature_id", "interpretation_status", "term", "protein_ref", "protein_alt"}
    if any(not required <= set(row) for row in cds):
        raise ValueError("Combined CDS table lacks translation audit fields")
    rows = [observe(row) for row in cds]
    write_table(path, FIELDS, rows)
    summary = {
        "rows": len(rows),
        "observation_status_counts": dict(Counter(r["observation_status"] for r in rows)),
        "alternate_internal_stop_rows": sum(r["alternate_internal_stop_observed"] is True for r in rows),
        "net_frame_restoration_rows": sum(r["net_frame_restoration_reported"] is True for r in rows),
        "frame_restored_with_internal_stop_rows": sum(r["frame_restored_with_internal_stop"] is True for r in rows),
        "frame_restored_translation_differs_rows": sum(r["frame_restored_translation_differs"] is True for r in rows),
        "table": "CDS_translation_audit.tsv",
        "definitions": {
            "unit": "One original combined sample-CDS row; not a variant count.",
            "first_stop": "First asterisk, indexed from 1 in the reported translation; blank means none observed, or unavailable if the source is unresolved.",
            "internal_stop": "An asterisk before the final reported translation character; this does not establish a new stop relative to reference.",
            "prefix": "Characters before the first asterisk, or the entire reported translation if no stop is present. Not proof of an expressed protein.",
            "net_frame_restoration": "Existing frameshift_with_net_frame_restored source term, not inferred from net offset zero alone.",
            "equality": "Literal string equality within the supplied projection, not biological function or homologous residue alignment.",
        },
        "limitations": [
            "Original consequence labels, warnings and full translations remain unchanged.",
            "No translation is extended beyond the original annotated boundary.",
            "Unresolved source rows remain unavailable; their observation fields are blank.",
            "Frameshifted strings do not supply homologous reference residue coordinates.",
            "Reference internal stops may already be present; an alternate internal stop is not automatically stop_gained.",
        ],
    }
    return rows, summary
