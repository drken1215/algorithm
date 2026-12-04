#!/usr/bin/env python3
"""Convert Hatena-style math in source Markdown documentation.

Examples:
    [$ x^2 $]               -> $x^2$
    [tex: A\\_{N-1}]       -> $A_{N-1}$

Only single-line math expressions outside fenced and inline code are converted.
"""

from __future__ import annotations

import argparse
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2] if Path(__file__).parent.name == 'tools' else Path.cwd()
FENCE_OPEN = re.compile(r'^ {0,3}(`{3,}|~{3,})(.*)$')
EXCLUDED_DIRS = {'.git', '.verify-helper', 'node_modules', '.venv', 'venv'}
HATENA_TEX = re.compile(r'\[tex:\s*', re.IGNORECASE)


def restore_hatena_underscores(expr: str) -> str:
    """Remove Markdown escape preceding '_' only for odd backslash runs.

    Single \\_ -> _, while \\\\_ is retained (literal escaped underscore in TeX).
    """
    return re.sub(r'(?<!\\)((?:\\\\)*)\\_', r'\1_', expr)


def match_math(text: str, start: int):
    """Return (end_position, replacement), or None.

    Nested square brackets are allowed inside [tex: ...]. An escaped bracket
    such as \\[ or \\] does not affect delimiter nesting.
    """
    if text.startswith('[$', start):
        end = text.find('$]', start + 2)
        if end < 0:
            return None
        expression = text[start + 2:end].strip()
        if not expression:
            return None
        expression = restore_hatena_underscores(expression)
        return end + 2, f'${expression}$'

    m = HATENA_TEX.match(text, start)
    if not m:
        return None

    depth = 1
    i = m.end()
    while i < len(text):
        ch = text[i]
        if ch == '\\':
            # Do not interpret an escaped bracket as a delimiter.
            i += 2
            continue
        if ch == '[':
            depth += 1
        elif ch == ']':
            depth -= 1
            if depth == 0:
                expression = text[m.end():i].strip()
                if not expression:
                    return None
                expression = restore_hatena_underscores(expression)
                return i + 1, f'${expression}$'
        i += 1
    return None


def convert_line(line: str) -> str:
    """Transform math, skipping complete backtick-delimited code spans."""
    pieces = []
    i = 0
    while i < len(line):
        if line[i] == '`':
            j = i
            while j < len(line) and line[j] == '`':
                j += 1
            marker = line[i:j]
            # CommonMark code span end: equal-length backtick run.
            end = j
            closing = -1
            while end < len(line):
                if line[end] != '`':
                    end += 1
                    continue
                k = end
                while k < len(line) and line[k] == '`':
                    k += 1
                if k - end == len(marker):
                    closing = k
                    break
                end = k
            if closing >= 0:
                pieces.append(line[i:closing])
                i = closing
                continue
            pieces.append(marker)
            i = j
            continue

        if line[i] == '[' and (found := match_math(line, i)):
            end, replacement = found
            pieces.append(replacement)
            i = end
            continue

        pieces.append(line[i])
        i += 1
    return ''.join(pieces)


def convert_document(text: str) -> str:
    output = []
    fence_char = None
    fence_count = 0

    for line in text.splitlines(keepends=True):
        opening = FENCE_OPEN.match(line)
        if fence_char is None:
            if opening:
                marker, rest = opening.groups()
                # Backtick fences cannot have backticks in their info string.
                if marker[0] == '~' or '`' not in rest:
                    fence_char = marker[0]
                    fence_count = len(marker)
                    output.append(line)
                    continue
            output.append(convert_line(line))
        else:
            output.append(line)
            if opening:
                marker, rest = opening.groups()
                if (marker[0] == fence_char
                        and len(marker) >= fence_count
                        and not rest.strip()):
                    fence_char = None
                    fence_count = 0
    return ''.join(output)


def source_markdowns(root: Path):
    for p in sorted(root.rglob('*.md')):
        relative = p.relative_to(root)
        if EXCLUDED_DIRS.intersection(relative.parts):
            continue
        try:
            text = p.read_text(encoding='utf-8')
        except UnicodeDecodeError as exc:
            raise RuntimeError(f'Cannot read UTF-8: {relative}') from exc
        # Source docs, not arbitrary Markdown in the repository.
        if re.search(r'^documentation_of\s*:', text, flags=re.MULTILINE):
            yield p, text


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check', action='store_true', help='Only report pending changes')
    parser.add_argument('--root', type=Path, default=ROOT)
    args = parser.parse_args()
    root = args.root.resolve()
    changes = 0
    for path, original in source_markdowns(root):
        converted = convert_document(original)
        if converted != original:
            print(f'{"Would convert" if args.check else "Converted"}: {path.relative_to(root)}')
            if not args.check:
                path.write_text(converted, encoding='utf-8')
            changes += 1
    print(f'{"Would update" if args.check else "Updated"} {changes} Markdown files.')


if __name__ == '__main__':
    main()
