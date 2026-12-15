#!/usr/bin/env python3
"""Finalize the generated Jekyll site and create sitemap.xml.

Run after Jekyll builds .verify-helper/markdown/_site, before Pages upload.
Uses only Python's standard library.
"""

import argparse
import html
import re
from html.parser import HTMLParser
from pathlib import Path
from urllib.parse import quote, unquote, urljoin, urlsplit, urlunsplit
from xml.sax.saxutils import escape as xml_escape

BASE_URL = "https://drken1215.github.io/algorithm/"
BASE = urlsplit(BASE_URL)
DEFAULT_SITE = Path(__file__).resolve().parents[2] / ".verify-helper/markdown/_site"

ANCHOR = re.compile(r"<a\b[^>]*>", re.IGNORECASE | re.DOTALL)
HREF = re.compile(r"(\bhref\s*=\s*)([\"'])(.*?)\2", re.IGNORECASE | re.DOTALL)
HEAD_CLOSE = re.compile(r"</head\s*>", re.IGNORECASE)
CANONICAL = re.compile(r"<link\b(?=[^>]*\brel\s*=\s*['\"]canonical['\"])[^>]*>", re.IGNORECASE | re.DOTALL)
DESCRIPTION = re.compile(r"<meta\b(?=[^>]*\bname\s*=\s*['\"]description['\"])[^>]*>", re.IGNORECASE | re.DOTALL)


class OverviewExtractor(HTMLParser):
    """Extract the first substantial paragraph following the 概要 heading."""

    def __init__(self):
        super().__init__(convert_charrefs=True)
        self.heading = None
        self.heading_text = []
        self.after_overview = False
        self.in_paragraph = False
        self.paragraph_text = []
        self.ignored = 0
        self.summary = ""

    def handle_starttag(self, tag, attrs):
        if tag in ("script", "style", "pre"):
            self.ignored += 1
        if self.ignored or self.summary:
            return
        if tag in ("h1", "h2", "h3", "h4"):
            self.heading = tag
            self.heading_text = []
        elif tag == "p" and self.after_overview:
            self.in_paragraph = True
            self.paragraph_text = []

    def handle_data(self, data):
        if self.ignored or self.summary:
            return
        if self.heading is not None:
            self.heading_text.append(data)
        if self.in_paragraph:
            self.paragraph_text.append(data)

    def handle_endtag(self, tag):
        if self.ignored:
            if tag in ("script", "style", "pre"):
                self.ignored -= 1
            return
        if tag == self.heading:
            heading = re.sub(r"\s+", " ", "".join(self.heading_text)).strip()
            self.after_overview = heading in ("概要", "Overview")
            self.heading = None
        if tag == "p" and self.in_paragraph:
            paragraph = re.sub(r"\s+", " ", "".join(self.paragraph_text)).strip()
            if len(paragraph) >= 25:
                self.summary = paragraph[:160].rstrip()
            self.in_paragraph = False


def extract_description(source):
    parser = OverviewExtractor()
    parser.feed(source)
    return parser.summary


def public_url(path, site):
    relative = path.relative_to(site).as_posix()
    if relative == "index.html":
        return BASE_URL
    if relative.endswith("/index.html"):
        relative = relative[:-len("index.html")]
    return BASE_URL + quote(relative, safe="/-._~")


def rewrite_link(href, current_url, site):
    href = html.unescape(href)
    if href.startswith(("#", "mailto:", "tel:", "javascript:", "data:")):
        return href
    absolute = urlsplit(urljoin(current_url, href))
    if (absolute.scheme, absolute.netloc) != (BASE.scheme, BASE.netloc):
        return href
    base_path = BASE.path
    if not absolute.path.startswith(base_path):
        return href
    relative = unquote(absolute.path[len(base_path):])
    if not relative or relative.endswith("/") or relative.endswith(".html"):
        return href
    if not (site / (relative + ".html")).is_file():
        return href
    updated = absolute._replace(path=absolute.path + ".html")
    # Retain the original relative/absolute form of the link when possible.
    if href.startswith(("https://", "http://")):
        return urlunsplit(updated)
    if href.startswith("/"):
        return urlunsplit(("", "", updated.path, updated.query, updated.fragment))
    path_part = urlsplit(href)
    return urlunsplit(("", "", path_part.path + ".html", path_part.query, path_part.fragment))


def finalize_html(path, site):
    source = path.read_text(encoding="utf-8")
    # Some oj-verify auxiliary HTML files are fragments without a document head.
    if not HEAD_CLOSE.search(source) or not re.search(r"<head\b", source, re.IGNORECASE):
        return None
    canonical = public_url(path, site)
    changed_links = 0

    def fix_anchor(match):
        nonlocal changed_links
        tag = match.group(0)
        def fix_href(m):
            nonlocal changed_links
            original = m.group(3)
            new = rewrite_link(original, canonical, site)
            if new != html.unescape(original):
                changed_links += 1
                return m.group(1) + m.group(2) + html.escape(new, quote=True) + m.group(2)
            return m.group(0)
        return HREF.sub(fix_href, tag, count=1)

    source = ANCHOR.sub(fix_anchor, source)
    source = CANONICAL.sub("", source)
    summary = extract_description(source)
    if summary:
        source = DESCRIPTION.sub("", source)
    additions = f'<link rel="canonical" href="{html.escape(canonical, quote=True)}">\n'
    if summary:
        additions += f'<meta name="description" content="{html.escape(summary, quote=True)}">\n'
    source = HEAD_CLOSE.sub(lambda m: additions + m.group(0), source, count=1)
    path.write_text(source, encoding="utf-8")
    return changed_links, bool(summary)


def main():
    argp = argparse.ArgumentParser()
    argp.add_argument("--site", type=Path, default=DEFAULT_SITE)
    args = argp.parse_args()
    site = args.site.resolve()
    if not (site / "index.html").is_file():
        raise RuntimeError(f"Site index.html is missing: {site / 'index.html'}")

    pages = sorted(
        p for p in site.rglob("*.html")
        if p.name != "404.html" and not p.name.startswith("google")
    )
    links = descriptions = 0
    eligible_pages = []
    skipped_pages = []
    for page in pages:
        result = finalize_html(page, site)
        if result is None:
            skipped_pages.append(page.relative_to(site).as_posix())
            continue
        count, has_description = result
        eligible_pages.append(page)
        links += count
        descriptions += int(has_description)

    urls = sorted({public_url(p, site) for p in eligible_pages})
    output = site / "sitemap.xml"
    xml = ['<?xml version="1.0" encoding="UTF-8"?>',
           '<urlset xmlns="http://www.sitemaps.org/schemas/sitemap/0.9">']
    xml.extend(f"  <url><loc>{xml_escape(url)}</loc></url>" for url in urls)
    xml.append("</urlset>")
    output.write_text("\n".join(xml) + "\n", encoding="utf-8")
    if not output.is_file() or output.stat().st_size == 0:
        raise RuntimeError("sitemap.xml was not created")
    print(f"Finalized {len(eligible_pages)} pages; skipped {len(skipped_pages)} HTML fragments; "
          f"rewritten {links} links; generated {descriptions} descriptions.")
    for item in skipped_pages[:20]:
        print(f"  Skipped: {item}")
    print(f"Generated {output} with {len(urls)} URLs ({output.stat().st_size} bytes).")


if __name__ == "__main__":
    main()
