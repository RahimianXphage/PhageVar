"""Optional tree context. Parsimony scores are undirected, model-conditional minima.
No ancestral states, posterior probabilities or directed branch mutations inferred.
"""

import copy
import csv
import hashlib
import json
import math
import re
from collections import Counter
from io import StringIO
from pathlib import Path

from Bio import Phylo
from Bio.Nexus import Nexus
from Bio.Phylo.BaseTree import Clade

STATES = "ACGT"


def midpoint_root(tree):
    """Place a root halfway along a longest tip path, preserving edge distances."""
    graph = {c: [] for c in tree.find_clades()}
    for c in tree.find_clades():
        for ch in c.clades:
            graph[c].append((ch, ch.branch_length, ch.confidence))
            graph[ch].append((c, ch.branch_length, ch.confidence))

    def distances(start):
        dist = {start: 0.0}
        parent = {start: None}
        stack = [start]
        while stack:
            c = stack.pop()
            for other, length, support in graph[c]:
                if other in dist:
                    continue
                dist[other] = dist[c] + length
                parent[other] = c
                stack.append(other)
        return dist, parent

    start = tree.get_terminals()[0]
    dist, _ = distances(start)
    a = max(tree.get_terminals(), key=lambda c: dist[c])
    dist, parent = distances(a)
    b = max(tree.get_terminals(), key=lambda c: dist[c])
    half = dist[b] / 2
    if half <= 0:
        raise ValueError("Midpoint requires positive diameter")
    path = [b]
    while path[-1] is not a:
        path.append(parent[path[-1]])
    path.reverse()

    def orient(node, previous, length=None, support=None):
        clone = copy.copy(node)
        clone.clades = []
        clone.branch_length = length
        clone.confidence = support
        for other, weight, conf in graph[node]:
            if other is not previous:
                clone.clades.append(orient(other, node, weight, conf))
        return clone

    walked = 0.0
    for u, v in zip(path, path[1:]):
        length = next(w for n, w, c in graph[u] if n is v)
        support = next(c for n, w, c in graph[u] if n is v)
        if math.isclose(walked, half, abs_tol=1e-12):
            newroot = orient(u, None)
            break
        if walked + length >= half:
            left = half - walked
            right = length - left
            if math.isclose(right, 0, abs_tol=1e-12):
                newroot = orient(v, None)
            else:
                newroot = Clade(clades=[orient(u, v, left, support), orient(v, u, right, support)])
            break
        walked += length
    else:
        raise ValueError("Could not locate midpoint")
    result = copy.copy(tree)
    result.root = newroot
    result.rooted = True
    return result


def read_nexus_trees(path):
    """Use Nexus syntax/TRANSLATE validation but retain absent edge lengths.

    Bio.Nexus's node representation defaults missing lengths to zero, so parse
    original TREE Newick statements separately rather than losing that distinction.
    """
    text = Path(path).read_text()
    nexus = Nexus.Nexus(str(path))
    statements = []
    start = 0
    depth = 0
    quoted = False
    i = 0
    while i < len(text):
        ch = text[i]
        if quoted:
            if ch == "'":
                if i + 1 < len(text) and text[i + 1] == "'":
                    i += 1
                else:
                    quoted = False
        elif depth:
            if ch == "[":
                depth += 1
            elif ch == "]":
                depth -= 1
        elif ch == "'":
            quoted = True
        elif ch == "[":
            depth = 1
        elif ch == ";":
            statements.append(text[start:i])
            start = i + 1
        i += 1
    raws = []
    for stmt in statements:
        # Leading comments are allowed between Nexus commands.
        stmt = re.sub(r"^\s*(?:\[[^]]*\]\s*)*", "", stmt)
        match = re.match(r"(?is)^u?tree\s+.*?=\s*(.+)$", stmt)
        if match:
            raws.append(match.group(1))
    if len(raws) != len(nexus.trees):
        raise ValueError("Cannot resolve original Nexus TREE statements without changing metadata")
    trees = []
    translation = {str(k): v for k, v in (nexus.translate or {}).items()}
    for raw, old in zip(raws, nexus.trees):
        t = Phylo.read(StringIO(raw + ";"), "newick")
        t.rooted = old.rooted
        t.name = old.name
        for c in t.get_terminals():
            if c.name in translation:
                c.name = translation[c.name]
        trees.append(t)
    return trees


def load_tree(path, ids, fmt="auto", rooting="unrooted"):
    path = Path(path)
    if fmt == "auto":
        fmt = "nexus" if path.read_text().lstrip().upper().startswith("#NEXUS") else "newick"
    if fmt not in ("newick", "nexus"):
        raise ValueError("Tree format must be auto, newick or nexus")
    if rooting not in ("unrooted", "as-provided", "midpoint"):
        raise ValueError("Unsupported tree rooting mode")
    try:
        trees = read_nexus_trees(path) if fmt == "nexus" else list(Phylo.parse(str(path), fmt))
    except Exception as e:
        raise ValueError(f"Cannot parse tree: {e}") from e
    if len(trees) != 1:
        raise ValueError("Supply exactly one tree; multi-tree files need explicit selection before import")
    t = trees[0]
    if fmt == "nexus":
        for c in t.find_clades():
            if c.name and c.name.startswith("'") and c.name.endswith("'"):
                c.name = c.name[1:-1].replace("''", "'")
    tips = [c.name for c in t.get_terminals()]
    if any(not x for x in tips) or len(set(tips)) != len(tips):
        raise ValueError("Tree tips must have unique, nonempty names")
    if set(tips) != set(ids):
        raise ValueError(
            f"Tree/MSA IDs differ; missing tips: {sorted(set(ids) - set(tips))}; extra tips: {sorted(set(tips) - set(ids))}"
        )
    if len(tips) < 2:
        raise ValueError("Tree must contain at least two tips")
    branches = [c for c in t.find_clades() if c is not t.root]
    for c in t.find_clades():
        if c.branch_length is not None and (not math.isfinite(c.branch_length) or c.branch_length < 0):
            raise ValueError("Tree branch lengths must be finite and nonnegative")
    missing = sum(c.branch_length is None for c in branches)
    support_count = sum(c.confidence is not None for c in t.get_nonterminals())
    parsed_rooted = bool(t.rooted)
    if rooting == "midpoint":
        if missing:
            raise ValueError("Midpoint rooting requires a length for every edge")
        if not any((c.branch_length or 0) > 0 for c in branches):
            raise ValueError("Midpoint rooting requires positive tip-to-tip distances")
        t = midpoint_root(t)
    elif rooting == "as-provided":
        t.rooted = True  # Explicit user declaration, never automatic ancestry evidence.
    else:
        t.rooted = False
    warnings = [
        "Tree provenance/model and branch-length units are user-supplied, not inferred.",
        "Equal-cost nucleotide parsimony uses topology only; branch lengths and supports do not weight scores.",
        "No mutation direction, ancestral states, convergence, selection or recombination diagnosis is inferred.",
    ]
    if missing:
        warnings.append("Some branch lengths are missing; topological analyses remain available.")
    if not support_count:
        warnings.append("No parsed numeric node support values; topology uncertainty not quantified.")
    if rooting == "midpoint":
        warnings.append("Midpoint is a distance-based rooting assumption, not an independently established ancestor.")
    if rooting == "as-provided":
        warnings.append("Root location accepted from user declaration; its biological validity is not tested.")
    metadata = dict(
        input_file=path.name,
        sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
        format=fmt,
        rooting_mode=rooting,
        parser_rooted_flag=parsed_rooted,
        treated_as_rooted=t.rooted,
        tip_names=sorted(tips),
        missing_branch_lengths=missing,
        parsed_support_value_count=support_count,
        warnings=warnings,
    )
    return t, metadata


def minimum_steps(tree, states):
    """Sankoff DP for unordered four-state sites, including multifurcations."""
    costs = {}
    inf = 10**12
    for c in tree.find_clades(order="postorder"):
        if c.is_terminal():
            costs[c] = [0 if b == states[c.name] else inf for b in STATES]
        else:
            costs[c] = [sum(min(costs[ch][j] + (i != j) for j in range(4)) for ch in c.clades) for i in range(4)]
    return min(costs[tree.root])


def edge_splits(tree):
    taxa = frozenset(c.name for c in tree.get_terminals())
    splits = set()
    for c in tree.find_clades():
        if c is tree.root:
            continue
        a = frozenset(x.name for x in c.get_terminals())
        b = taxa - a
        if len(a) > 1 and len(b) > 1:
            splits.add(tuple(sorted((tuple(sorted(a)), tuple(sorted(b))))))
    return sorted(splits)


def write_context(tree, metadata, records, coord, outdir):
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    seqs = {r.id: str(r.seq).upper() for r in records}
    names = sorted(seqs)
    splits = edge_splits(tree)
    side_sets = {frozenset(side) for split in splits for side in split}
    fields = [
        "alignment_column_1based",
        "reference_position_1based",
        "observed_states",
        "minimum_substitution_steps",
        "parsimony_excess_steps",
        "allele_carriers",
        "alleles_matching_nontrivial_split_side",
        "status",
    ]
    counts = Counter()
    patterns = {}
    with (out / "tree_site_patterns.tsv").open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        for k in range(len(coord)):
            bases = {n: seqs[n][k] for n in names}
            if any(b not in STATES for b in bases.values()):
                counts["columns_excluded_gap_or_ambiguity"] += 1
                continue
            counts["complete_ACGT_columns"] += 1
            nstates = len(set(bases.values()))
            if nstates == 1:
                counts["constant_complete_columns"] += 1
                continue
            counts["variable_complete_columns"] += 1
            pattern = tuple(bases[n] for n in names)
            if pattern not in patterns:
                patterns[pattern] = minimum_steps(tree, bases)
            steps = patterns[pattern]
            excess = steps - (nstates - 1)
            counts["total_minimum_steps_variable_complete_columns"] += steps
            if excess:
                counts["columns_with_parsimony_excess"] += 1
            carriers = {b: [n for n in names if bases[n] == b] for b in sorted(set(bases.values()))}
            matching = [b for b, ns in carriers.items() if frozenset(ns) in side_sets]
            writer.writerow(
                dict(
                    alignment_column_1based=k + 1,
                    reference_position_1based=coord[k] if coord[k] is not None else "",
                    observed_states="".join(sorted(carriers)),
                    minimum_substitution_steps=steps,
                    parsimony_excess_steps=excess,
                    allele_carriers=json.dumps(carriers, sort_keys=True),
                    alleles_matching_nontrivial_split_side=",".join(matching),
                    status="complete_ACGT_site",
                )
            )
    summary = dict(
        metadata,
        site_counts=dict(counts),
        nontrivial_splits=[{"side_a": list(a), "side_b": list(b)} for a, b in splits],
        directed_branch_mutations_inferred=False,
        limitations=[
            "Gap or ambiguous columns excluded, including all indel-event sites.",
            "Parsimony excess means extra steps required by this topology and equal-cost model; not proof of convergence or recombination.",
            "Counts are sitewise minima on analyzed columns, not observed evolutionary event totals.",
            "Reference-relative variant and protein consequence outputs are unchanged by tree input.",
        ],
    )
    (out / "tree_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")

    # Preserve absent lengths and numeric precision (do not turn unknown into zero).
    def label(name):
        if name is None:
            return ""
        text = str(name)
        return text if re.fullmatch(r"[A-Za-z0-9_.-]+", text) else "'" + text.replace("'", "''") + "'"

    def newick(c):
        children = "(" + ",".join(newick(ch) for ch in c.clades) + ")" if c.clades else ""
        name = label(c.name) if c.name is not None else (str(c.confidence) if c.confidence is not None else "")
        raw_comment = getattr(c, "comment", None)
        comment = "[" + raw_comment + "]" if raw_comment else ""
        length = ":" + format(c.branch_length, ".17g") if c.branch_length is not None else ""
        return children + name + comment + length

    marker = "R" if tree.rooted else "U"
    (out / "tree_used.nexus").write_text(
        "#NEXUS\nBegin trees;\nTree PhageVar = [&" + marker + "] " + newick(tree.root) + ";\nEnd;\n", encoding="utf-8"
    )
    with (out / "tree_splits.tsv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["side_a", "side_b"])
        for a, b in splits:
            w.writerow([",".join(a), ",".join(b)])
    return summary
