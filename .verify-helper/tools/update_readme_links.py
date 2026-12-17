#!/usr/bin/env python3
"""Update repository source-code links in all source Markdown files.

Matches the original README update policy:
  - .hpp -> the published .hpp.html documentation page
  - .cpp -> preserve the original .html suffix, if any
  - ambiguous basenames -> leave unchanged, with a warning

Generated/vendor Markdown is not edited. Run from any directory.
"""

import argparse
import re
from collections import defaultdict
from pathlib import Path
from urllib.parse import quote, unquote, urlsplit

ROOT = Path(__file__).resolve().parents[2]
PAGES_BASE = "https://drken1215.github.io/algorithm/"

# Never mutate GitHub metadata, generated documentation, or dependencies.
EXCLUDED = {
    ".git", ".github", ".verify-helper", "__pycache__", ".venv",
    "venv", "node_modules", "vendor", "_site", "build", "dist",
}


def eligible(path):
    rel = path.relative_to(ROOT)
    return not any(part in EXCLUDED or part.startswith(".") for part in rel.parts)


def find_sources():
    index = defaultdict(list)
    for path in ROOT.rglob("*"):
        if not path.is_file() or not eligible(path):
            continue
        rel = path.relative_to(ROOT)
        is_header = path.suffix == ".hpp"
        is_test = (path.suffix == ".cpp" and len(rel.parts) >= 2
                   and rel.parts[0] == "tests")
        if is_header or is_test:
            index[path.name].append(rel.as_posix())
    return index


def find_markdowns():
    return sorted(path for path in ROOT.rglob("*.md")
                  if path.is_file() and eligible(path))


def parse_source_url(url):
    parts = urlsplit(url)
    path = unquote(parts.path)
    if path.endswith((".hpp.html", ".cpp.html")):
        path = path[:-5]
    return path if path.endswith((".hpp", ".cpp")) else None


def choose_path(old_path, index):
    old_path = old_path.lstrip("/")
    basename = Path(old_path).name
    if not basename.endswith((".hpp", ".cpp")):
        return None, None
    candidates = index.get(basename, [])
    if old_path in candidates:
        return old_path, None
    if len(candidates) == 1:
        return candidates[0], None
    if len(candidates) > 1:
        return None, f"Ambiguous: {old_path} -> {candidates}"
    return None, None


def rewrite_url(url, index):
    old_path = parse_source_url(url)
    if old_path is None:
        return url, None
    new_path, warning = choose_path(old_path, index)
    if new_path is None:
        return url, warning
    parts = urlsplit(url)
    suffix = ".html" if (new_path.endswith(".hpp")
                         or parts.path.endswith(".html")) else ""
    result = PAGES_BASE + quote(new_path, safe="/()_.-") + suffix
    if parts.query:
        result += "?" + parts.query
    if parts.fragment:
        result += "#" + parts.fragment
    return result, None


def split_destination(text, start):
    """Find closing ) of a Markdown inline link, including nested parentheses."""
    depth = 1
    pos = start
    while pos < len(text):
        ch = text[pos]
        if ch == "\\":
            pos += 2
            continue
        if ch == "(":
            depth += 1
        elif ch == ")":
            depth -= 1
            if depth == 0:
                return pos
        pos += 1
    return None


def update_links(content, index):
    """Rewrite inline Markdown link targets outside fenced/inline code.

    Preserve other Markdown syntax, image links, URL fragments, and newlines.
    Link destinations with optional titles or whitespace are left untouched.
    """
    changes = []
    warnings = []
    chunks = []
    fenced = None  # (character, minimum length)
    # Work line-by-line so fenced Markdown code is not altered.
    for line in content.splitlines(keepends=True):
        fm = re.match(r"^[ \t]{0,3}(`{3,}|~{3,})(.*)$", line)
        if fenced:
            if fm and fm.group(1)[0] == fenced[0] and len(fm.group(1)) >= fenced[1] and not fm.group(2).strip():
                fenced = None
            chunks.append(line)
            continue
        if fm:
            fenced = (fm.group(1)[0], len(fm.group(1)))
            chunks.append(line)
            continue

        # Inline code spans can contain literal link-shaped characters.
        # Count variable-length backtick delimiters; only rewrite outside spans.
        code_spans = []
        pos = 0
        opener = None
        while pos < len(line):
            if line[pos] == "`":
                end = pos
                while end < len(line) and line[end] == "`":
                    end += 1
                n = end - pos
                if opener is None:
                    opener = (pos, n)
                elif n == opener[1]:
                    code_spans.append((opener[0], end))
                    opener = None
                pos = end
            else:
                pos += 1

        parts = []
        cursor = 0
        for match in re.finditer(r"(?<!\\)\]\(", line):
            start = match.end()
            if start < cursor or any(a <= match.start() < b for a, b in code_spans):
                continue
            end = split_destination(line, start)
            if end is None:
                continue
            url = line[start:end]
            # Skip Markdown images, optional link titles, and unsafe/unusual syntax.
            # Detect image syntax ![alt](...) rather than modifying image URLs.
            label_open = line.rfind("[", 0, match.start())
            is_image = label_open > 0 and line[label_open - 1] == "!"
            if url.startswith("<") or any(c.isspace() for c in url) or is_image:
                continue
            new_url, warning = rewrite_url(url, index)
            if warning:
                warnings.append(warning)
            if new_url != url:
                parts.extend((line[cursor:start], new_url))
                cursor = end
                changes.append((url, new_url))
        parts.append(line[cursor:])
        chunks.append("".join(parts))
    return "".join(chunks), changes, warnings


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true",
                        help="Print proposed updates without writing files")
    args = parser.parse_args()
    index = find_sources()
    markdowns = find_markdowns()
    changed_files = 0
    changed_links = 0
    all_warnings = set()
    for path in markdowns:
        original = path.read_text(encoding="utf-8")
        updated, changes, warnings = update_links(original, index)
        name = path.relative_to(ROOT).as_posix()
        all_warnings.update(f"{name}: {w}" for w in warnings)
        if not changes:
            continue
        changed_files += 1
        changed_links += len(changes)
        print(f"{'WOULD UPDATE' if args.check else 'UPDATE'} {name} ({len(changes)} links)")
        for old, new in changes:
            print(f"  {old}\n  -> {new}")
        if not args.check:
            path.write_text(updated, encoding="utf-8")
    for warning in sorted(all_warnings):
        print("WARNING:", warning)
    print(f"Scanned Markdown files: {len(markdowns)}")
    print(f"{'Would update' if args.check else 'Updated'}: "
          f"{changed_files} files, {changed_links} links")
    if args.check:
        print("Check only: no files modified.")


if __name__ == "__main__":
    main()
