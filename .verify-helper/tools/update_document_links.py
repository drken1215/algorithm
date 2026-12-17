#!/usr/bin/env python3
"""Repair source/image links throughout repository Markdown files.

For Markdown link destinations and HTML <img src>, use the last URL path
component as a filename hint, but ONLY for relative links and recognized URLs
pointing to this repository. If exactly one matching repository file exists,
rewrite the URL as follows:

  *.hpp[.html] -> published .hpp.html page
  *.cpp[.html] -> published .cpp page; keep .html iff originally present
  *.png        -> raw.githubusercontent.com image URL

Ambiguous or unknown filenames are not rewritten. Code fences and inline code
spans, generated/vendor Markdown and non-link text are left untouched.

External hosts/repositories (including misspelled hosts) are never rewritten.
Use --check before editing to inspect the proposed changes.
"""

import argparse
import re
from collections import defaultdict
from pathlib import Path
from urllib.parse import quote, unquote, urlsplit

ROOT = Path(__file__).resolve().parents[2]
PAGES_BASE = "https://drken1215.github.io/algorithm/"
RAW_BASE = "https://raw.githubusercontent.com/drken1215/algorithm/master/"

EXCLUDED = {
    ".git", ".github", ".verify-helper", "__pycache__", ".venv",
    "venv", "node_modules", "vendor", "_site", "build", "dist",
}
SUPPORTED = (".hpp", ".cpp", ".png")
FENCE_RE = re.compile(r"^[ \t]{0,3}(`{3,}|~{3,})(.*)$")
LINK_RE = re.compile(r"(?<!\\)\]\(")
IMG_RE = re.compile(
    r"<img\b[^>]*?\bsrc\s*=\s*(?P<quote>['\"])(?P<url>[^'\"]*)(?P=quote)[^>]*>",
    re.IGNORECASE | re.DOTALL,
)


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
        is_cpp = path.suffix == ".cpp"
        is_image = path.suffix.lower() == ".png"
        if is_header or is_cpp or is_image:
            # normalized basename makes uppercase PNG extensions work too.
            index[path.name.lower()].append(rel.as_posix())
    return index


def find_markdowns():
    return sorted(path for path in ROOT.rglob("*.md") if path.is_file() and eligible(path))


def is_own_or_relative_url(url):
    """Allow local paths and known URLs for drken1215/algorithm only.

    This deliberately rejects unknown hosts, including mistyped GitHub hosts:
    guessing whether an unknown URL belongs to us could hijack third-party links.
    """
    try:
        parts = urlsplit(url)
    except ValueError:
        return False

    if parts.scheme or parts.netloc:
        if parts.scheme.lower() not in ("http", "https"):
            return False
        # Ignore userinfo, non-standard ports and lookalike hostnames.
        if "@" in parts.netloc or ":" in parts.netloc:
            return False
        host = (parts.hostname or "").lower()
        path = unquote(parts.path)
        if host == "drken1215.github.io":
            return path == "/algorithm" or path.startswith("/algorithm/")
        if host == "raw.githubusercontent.com":
            return path.startswith("/drken1215/algorithm/master/")
        if host == "github.com":
            return path.startswith("/drken1215/algorithm/blob/master/") or path.startswith(
                "/drken1215/algorithm/raw/master/"
            )
        return False
    # Relative path only: exclude protocol-relative URLs (//external.example/x).
    return not url.startswith("//")


def parse_source_url(url):
    """Extract (basename, had_html, query_fragment) from safe destinations.

    Only the last slash-delimited component determines the filename. A malformed
    path *within* a recognized repository URL can still be repaired.
    """
    if not is_own_or_relative_url(url):
        return None
    before_fragment, sep_fragment, fragment = url.partition("#")
    before_query, sep_query, query = before_fragment.partition("?")
    basename = unquote(before_query.rsplit("/", 1)[-1])
    had_html = basename.lower().endswith((".hpp.html", ".cpp.html"))
    if had_html:
        basename = basename[:-5]
    if not basename.lower().endswith(SUPPORTED):
        return None
    remainder = ("?" + query if sep_query else "") + ("#" + fragment if sep_fragment else "")
    return basename, had_html, remainder


def choose_path(basename, index):
    """Choose only if the basename is unique across the entire repository."""
    candidates = index.get(basename.lower(), [])
    if len(candidates) == 1:
        return candidates[0], None
    if len(candidates) > 1:
        return None, f"Ambiguous: {basename} -> {candidates}"
    return None, None


def rewrite_url(url, index, markdown_path=None):
    parsed = parse_source_url(url)
    if parsed is None:
        return url, None
    basename, had_html, remainder = parsed
    new_path, warning = choose_path(basename, index)
    if new_path is None:
        return url, warning

    if new_path.lower().endswith(".png"):
        base, suffix = RAW_BASE, ""
    else:
        base = PAGES_BASE
        suffix = ".html" if new_path.lower().endswith(".hpp") or had_html else ""
    # Escape parentheses to keep Markdown destinations valid.
    result = base + quote(new_path, safe="/-._~") + suffix + remainder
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


def code_spans(line):
    spans = []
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
                spans.append((opener[0], end))
                opener = None
            pos = end
        else:
            pos += 1
    return spans


def inside_span(pos, spans):
    return any(a <= pos < b for a, b in spans)


def update_links(content, index, markdown_path):
    """Rewrite inline links/images and HTML img src outside code."""
    changes, warnings, chunks = [], [], []
    fenced = None
    for line in content.splitlines(keepends=True):
        fm = FENCE_RE.match(line)
        if fenced:
            if fm and fm.group(1)[0] == fenced[0] and len(fm.group(1)) >= fenced[1] and not fm.group(2).strip():
                fenced = None
            chunks.append(line)
            continue
        if fm:
            fenced = (fm.group(1)[0], len(fm.group(1)))
            chunks.append(line)
            continue

        spans = code_spans(line)
        replacements = []
        occupied = []
        for match in LINK_RE.finditer(line):
            if inside_span(match.start(), spans):
                continue
            start = match.end()
            end = split_destination(line, start)
            if end is None or inside_span(end, spans):
                continue
            url = line[start:end]
            if url.startswith("<") or any(ch.isspace() for ch in url):
                continue
            new_url, warning = rewrite_url(url, index, markdown_path)
            if warning:
                warnings.append(warning)
            if new_url != url:
                replacements.append((start, end, new_url))
                changes.append((url, new_url))
            occupied.append((match.start(), end + 1))

        # Support explicit HTML images in Markdown, without changing any other HTML.
        for match in IMG_RE.finditer(line):
            if inside_span(match.start(), spans) or any(a <= match.start() < b for a, b in occupied):
                continue
            url = match.group("url")
            new_url, warning = rewrite_url(url, index, markdown_path)
            if warning:
                warnings.append(warning)
            if new_url != url:
                replacements.append((match.start("url"), match.end("url"), new_url))
                changes.append((url, new_url))

        # Apply replacements from right to left, preserving all other source characters.
        updated_line = line
        for start, end, new_url in sorted(replacements, reverse=True):
            updated_line = updated_line[:start] + new_url + updated_line[end:]
        chunks.append(updated_line)
    return "".join(chunks), changes, warnings


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true", help="Print proposed updates without writing files")
    args = parser.parse_args()
    index = find_sources()
    markdowns = find_markdowns()
    changed_files = 0
    changed_links = 0
    all_warnings = set()
    for path in markdowns:
        original = path.read_text(encoding="utf-8")
        updated, changes, warnings = update_links(original, index, path)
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
    print(f"{'Would update' if args.check else 'Updated'}: {changed_files} files, {changed_links} links")
    if args.check:
        print("Check only: no files modified.")


if __name__ == "__main__":
    main()
