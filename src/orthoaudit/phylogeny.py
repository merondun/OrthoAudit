"""Rooted topological tiers, ignoring branch lengths and support values."""
import math
import re
from pathlib import Path

from .common import AuditError


def ranks(path, target):
    raw = Path(path).read_text()
    token_re = re.compile(r"\s+|\[[^\]]*\]|'(?:[^']|'')*'|[(),:;]|[^\s(),:;'\[\]]+")
    tokens, end = [], 0
    for match in token_re.finditer(raw):
        if match.start() != end:
            raise AuditError('invalid Newick quoting or comment')
        end = match.end()
        value = match.group()
        if not value.isspace() and not value.startswith('['):
            tokens.append(value)
    if end != len(raw):
        raise AuditError('invalid Newick text')
    nodes, parents, tips, pos = [], {}, {}, 0

    def subtree():
        nonlocal pos
        children, name = [], ''
        if pos < len(tokens) and tokens[pos] == '(':
            pos += 1
            children.append(subtree())
            while pos < len(tokens) and tokens[pos] == ',':
                pos += 1
                children.append(subtree())
            if pos >= len(tokens) or tokens[pos] != ')':
                raise AuditError('invalid Newick parentheses')
            pos += 1
        if pos < len(tokens) and tokens[pos] not in {':', ',', ')', ';'}:
            name = tokens[pos]
            name = name[1:-1].replace("''", "'") if name.startswith("'") else name
            pos += 1
        if pos < len(tokens) and tokens[pos] == ':':
            pos += 1
            if pos >= len(tokens):
                raise AuditError('missing Newick branch length')
            try:
                number = float(tokens[pos])
                if not math.isfinite(number):
                    raise ValueError()
            except ValueError:
                raise AuditError('invalid Newick branch length') from None
            pos += 1
        n = len(nodes)
        nodes.append(children)
        for c in children:
            parents[c] = n
        if not children:
            if not name or name in tips:
                raise AuditError(f'empty or duplicate species-tree tip: {name!r}')
            tips[name] = n
        return n

    root = subtree()
    if tokens[pos:] != [';'] or len(nodes[root]) < 2 or target not in tips:
        raise AuditError(f'expected one rooted Newick tree containing {target}')
    descendants = {n: {name} for name, n in tips.items()}
    for node, children in enumerate(nodes):
        if children:
            descendants[node] = set().union(*(descendants[c] for c in children))
    result, current, level = {target: 0}, tips[target], 0
    while current in parents:
        ancestor = parents[current]
        level += 1
        for name in descendants[ancestor] - descendants[current]:
            result[name] = level
        current = ancestor
    return result
