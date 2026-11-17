"""Descriptive mapping comparisons for reviewed CDSs, not homology confidence."""
import csv
import json
from collections import Counter
from pathlib import Path

from Bio import AlignIO, SeqIO
from Bio.SeqFeature import ExactPosition
from . import __version__
from .boundaries import digest, write_json, write_table

DNA = set('ACGTRYSWKMBDHVN')
STATES = ['same_query_coordinate', 'gap_in_both', 'different_query_coordinates', 'gap_in_one']
METRICS = ['reference_bases_unique', 'reused_coordinate_occurrences', *STATES,
           'first_changed_reference_position_1based', 'last_changed_reference_position_1based',
           'changed_internal_insertion_anchors', 'changed_boundary_insertion_anchors',
           'changed_insertion_anchors_0_to_L_json']
FIELDS = ['sample', 'feature_id', 'comparison_status', 'mapping_status', *METRICS]


def trace(reference, query):
    """Map each reference base to a 1-based literal query coordinate or None."""
    if len(reference) != len(query):
        raise ValueError('Mapping comparison requires equal aligned lengths')
    positions, insertions = [], {}
    rpos = qpos = 0
    for rb, qb in zip(reference, query):
        qpos += qb != '-'
        if rb != '-':
            rpos += 1
            positions.append(qpos if qb != '-' else None)
        elif qb != '-':
            insertions.setdefault(rpos, []).append(qpos)
    return positions, insertions


def _state(a, b):
    if a is None and b is None:
        return 'gap_in_both'
    if a is None or b is None:
        return 'gap_in_one'
    return 'same_query_coordinate' if a == b else 'different_query_coordinates'


def feature_metrics(feature, left, right):
    """Unique reference positions; fuzzy positions explicitly not evaluated."""
    if feature.location is None or not feature.location.parts:
        return {'mapping_status': 'not_evaluated_missing_location'}
    parts = feature.location.parts
    if any(not isinstance(bound, ExactPosition) for part in parts for bound in [part.start, part.end]):
        return {'mapping_status': 'not_evaluated_fuzzy_location'}
    a, ia = left
    b, ib = right
    intervals = [(int(part.start), int(part.end)) for part in parts]
    if len(a) != len(b) or any(not 0 <= start < end <= len(a) for start, end in intervals):
        raise ValueError('CDS bounds are outside the mapping reference')
    positions = sorted({p for start, end in intervals for p in range(start, end)})
    counts = Counter(_state(a[p], b[p]) for p in positions)
    different = [p+1 for p in positions if _state(a[p], b[p]) in {'different_query_coordinates', 'gap_in_one'}]
    boundary = {bound for start, end in intervals for bound in [start, end]}
    internal = {anchor for start, end in intervals for anchor in range(start+1, end)} - boundary
    changed = {anchor for anchor in set(ia) | set(ib) if ia.get(anchor, []) != ib.get(anchor, [])}
    affected = changed & (internal | boundary)
    return {'mapping_status': 'mapping_disagreement_detected' if different or affected else 'no_mapping_disagreement_under_tested_alignments',
            'reference_bases_unique': len(positions),
            'reused_coordinate_occurrences': sum(end-start for start, end in intervals) - len(positions),
            **{name: counts[name] for name in STATES},
            'first_changed_reference_position_1based': min(different) if different else '',
            'last_changed_reference_position_1based': max(different) if different else '',
            'changed_internal_insertion_anchors': len(changed & internal),
            'changed_boundary_insertion_anchors': len(changed & boundary),
            'changed_insertion_anchors_0_to_L_json': json.dumps(sorted(affected), separators=(',', ':'))}


def write_mapping_review(left_msa, right_msa, genbank, comparison, review, summary):
    """Attach diagnostics after source comparison/review have passed validation."""
    left_msa, right_msa, genbank, comparison, review = map(Path, (left_msa, right_msa, genbank, comparison, review))
    compared = json.loads((comparison / 'comparison_summary.json').read_text())
    reference_id = compared['reference_id']
    alignments = []
    for side, path in [('left', left_msa), ('right', right_msa)]:
        if digest(path) != compared['inputs'][side]['msa_sha256']:
            raise ValueError('Mapping review MSA changed after comparison')
        records = list(AlignIO.read(str(path), 'fasta'))
        if len({r.id for r in records}) != len(records):
            raise ValueError('Mapping review requires unique MSA IDs')
        sequences = {r.id: str(r.seq).upper() for r in records}
        if reference_id not in sequences or any(set(s) - (DNA | {'-'}) for s in sequences.values()):
            raise ValueError('Invalid mapping review reference or MSA characters')
        alignments.append(sequences)
    left, right = alignments
    if {key: seq.replace('-', '') for key, seq in left.items()} != {key: seq.replace('-', '') for key, seq in right.items()}:
        raise ValueError('Mapping review requires identical IDs and literal ungapped genomes')
    if digest(genbank) != summary['genbank_sha256']:
        raise ValueError('Mapping review requires the exact reviewed GenBank')
    records = list(SeqIO.parse(str(genbank), 'genbank'))
    if len(records) != 1 or str(records[0].seq).upper() != left[reference_id].replace('-', ''):
        raise ValueError('Mapping review reference must match single-record GenBank')
    features = {}
    for i, feature in enumerate(f for f in records[0].features if f.type == 'CDS'):
        name = feature.qualifiers.get('locus_tag', [f'CDS_{i+1}'])[0]
        if name in features:
            raise ValueError('Mapping review requires unique CDS IDs')
        features[name] = feature
    with (review / 'CDS_review.tsv').open(newline='') as stream:
        rows = list(csv.DictReader(stream, delimiter='\t'))
    output, cache, seen = [], {}, set()
    for row in rows:
        sample, feature_id = row['sample'], row['feature_id']
        if sample not in left or sample == reference_id or feature_id not in features or (sample, feature_id) in seen:
            raise ValueError('Invalid or duplicate reviewed sample/CDS for mapping comparison')
        seen.add((sample, feature_id))
        if sample not in cache:
            cache[sample] = (trace(left[reference_id], left[sample]), trace(right[reference_id], right[sample]))
        result = {name: '' for name in FIELDS}
        result.update(sample=sample, feature_id=feature_id, comparison_status=row['comparison_status'],
                      **feature_metrics(features[feature_id], *cache[sample]))
        output.append(result)
    report = {'software': 'PhageVar', 'version': __version__, 'schema_version': 1,
              'scope': 'CDS_review.tsv rows only; not an all-CDS or whole-genome mapping scan',
              'status': 'reported' if rows else 'no_review_rows', 'rows': len(output),
              'mapping_status_counts': dict(Counter(r['mapping_status'] for r in output)),
              'source_sha256': {'left_msa': digest(left_msa), 'right_msa': digest(right_msa), 'genbank': digest(genbank),
                                'CDS_review.tsv': digest(review / 'CDS_review.tsv'),
                                'comparison_summary.json': digest(comparison / 'comparison_summary.json')},
              'definitions': {'same_query_coordinate': 'Same literal query coordinate, including retained IUPAC ambiguity; does not prove homologous or known bases.',
                              'gap_in_both': 'Both alignments place a gap; not proof of biological deletion.',
                              'different_query_coordinates': 'Both map a base but choose different query coordinates, even when the letters match.',
                              'gap_in_one': 'Only one alignment maps a query base.',
                              'reference_bases_unique': 'Unique genomic positions within this CDS; reused occurrences deduplicated and counted separately.',
                              'insertion_anchors': 'After reference positions 0..L; anchor 0 precedes the first base. Compared by literal query coordinate lists, not only letters.',
                              'boundary_policy': 'Every exact part start/end is a boundary anchor; boundary classification takes precedence over internal classification.',
                              'changed_position_bounds': 'First/last changed reference base only, not a continuous affected interval; insertion-only changes have blank bounds.'},
              'limitations': ['Descriptive alignment sensitivity only; no confidence score, homology proof or automatic choice of alignment.',
                             'No variants, consequence terms, proteins, source interpretation statuses or GenBank features are changed.',
                             'Only existing reviewed CDSs are covered; same-protein-and-terms rows are not added, and missing summaries are not replaced by invented baseline proteins.',
                             'Agreement does not clear existing ambiguity, annotation or boundary warnings.',
                             'Fuzzy and missing locations remain unevaluated, with blank mapping metrics.',
                             'Overlapping CDS rows are not independent genomic positions or mutation counts.']}
    write_table(review / 'CDS_mapping_stability.tsv', FIELDS, output)
    write_json(review / 'mapping_stability_summary.json', report)
    summary['mapping_stability'] = {'table': 'CDS_mapping_stability.tsv', 'summary': 'mapping_stability_summary.json',
                                    'rows': len(output), 'mapping_status_counts': report['mapping_status_counts']}
    write_json(review / 'review_summary.json', summary)
    return report
