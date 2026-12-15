#!/usr/bin/env python3
"""Finalize oj-verify/Jekyll output before GitHub Pages upload.

- Normalize internal links to the existing .html URLs.
- Set one canonical URL per full HTML document.
- Set one meta description, preferring a source Markdown frontmatter value.
- Synchronize Open Graph, Twitter, and WebPage JSON-LD descriptions.
- Generate sitemap.xml, excluding auxiliary HTML fragments.

Run after `jekyll build`, before `upload-pages-artifact`.
Only Python's standard library is required.
"""

import argparse
import html
import json
import re
from html.parser import HTMLParser
from pathlib import Path
from urllib.parse import quote, unquote, urljoin, urlsplit, urlunsplit
from xml.sax.saxutils import escape as xml_escape

ROOT = Path(__file__).resolve().parents[2]
BASE_URL = "https://drken1215.github.io/algorithm/"
BASE = urlsplit(BASE_URL)
DEFAULT_SITE = ROOT / ".verify-helper/markdown/_site"

ANCHOR = re.compile(r"<a\b[^>]*>", re.IGNORECASE | re.DOTALL)
HREF = re.compile(r"(\bhref\s*=\s*)([\"'])(.*?)\2", re.IGNORECASE | re.DOTALL)
HEAD_OPEN = re.compile(r"<head\b[^>]*>", re.IGNORECASE)
HEAD_CLOSE = re.compile(r"</head\s*>", re.IGNORECASE)
CANONICAL_TAG = re.compile(r"<link\b[^>]*>", re.IGNORECASE | re.DOTALL)
META_TAG = re.compile(r"<meta\b[^>]*>", re.IGNORECASE | re.DOTALL)
ATTRIBUTE = re.compile(r"([\w:-]+)\s*=\s*([\"'])(.*?)\2", re.DOTALL)
LD_JSON = re.compile(
    r"(<script\b[^>]*\btype\s*=\s*['\"]application/ld\+json['\"][^>]*>)"
    r"(.*?)"
    r"(</script\s*>)",
    re.IGNORECASE | re.DOTALL,
)
FRONT_MATTER = re.compile(r"\A\ufeff?---[ \t]*\r?\n(.*?)\r?\n---[ \t]*(?:\r?\n|\Z)", re.DOTALL)


def attrs(tag):
    return {m.group(1).lower(): html.unescape(m.group(3)) for m in ATTRIBUTE.finditer(tag)}


def is_canonical(tag):
    return "canonical" in attrs(tag).get("rel", "").lower().split()


def description_kind(tag):
    a = attrs(tag)
    if a.get("name", "").lower() == "description":
        return "description"
    if a.get("property", "").lower() == "og:description":
        return "og:description"
    if a.get("name", "").lower() == "twitter:description":
        return "twitter:description"
    return None


def clean_text(value, max_chars=160):
    value = re.sub(r"\s+", " ", html.unescape(value)).strip()
    return value[:max_chars].rstrip() if max_chars else value


class OverviewExtractor(HTMLParser):
    """Use prose (not inline code) from the first useful 概要/Overview paragraph."""

    def __init__(self):
        super().__init__(convert_charrefs=True)
        self.heading_tag = None
        self.heading_parts = []
        self.in_overview = False
        self.in_paragraph = False
        self.paragraph_parts = []
        self.ignored = []
        self.summary = ""

    def handle_starttag(self, tag, attributes):
        if tag in ("script", "style", "pre", "code"):
            self.ignored.append(tag)
            return
        if self.ignored or self.summary:
            return
        if tag in ("h1", "h2", "h3", "h4", "h5", "h6"):
            self.heading_tag = tag
            self.heading_parts = []
        elif tag == "p" and self.in_overview:
            self.in_paragraph = True
            self.paragraph_parts = []

    def handle_data(self, data):
        if self.ignored or self.summary:
            return
        if self.heading_tag:
            self.heading_parts.append(data)
        if self.in_paragraph:
            self.paragraph_parts.append(data)

    def handle_endtag(self, tag):
        if self.ignored:
            if tag == self.ignored[-1]:
                self.ignored.pop()
            return
        if tag == self.heading_tag:
            heading = clean_text("".join(self.heading_parts), max_chars=None)
            self.in_overview = heading in ("概要", "Overview")
            self.heading_tag = None
        if tag == "p" and self.in_paragraph:
            paragraph = clean_text("".join(self.paragraph_parts), max_chars=None)
            if len(paragraph) >= 25:
                self.summary = paragraph[:160].rstrip()
            self.in_paragraph = False


def extract_description(source):
    parser = OverviewExtractor()
    parser.feed(source)
    return parser.summary


def parse_description_frontmatter(text):
    """Read a simple YAML description without needing a YAML dependency.

    Supports plain scalar, single/double quoted scalar, and |/> block scalar.
    For complex YAML use an explicitly quoted one-line description instead.
    """
    match = FRONT_MATTER.match(text)
    if not match:
        return None
    lines = match.group(1).splitlines()
    for index, line in enumerate(lines):
        found = re.match(r"^description\s*:\s*(.*)$", line)
        if not found:
            continue
        value = found.group(1).strip()
        if not value or value in ("null", "~"):
            return None
        if value[0] in ("|", ">") and re.fullmatch(r"[|>][+-]?", value):
            parts = []
            for next_line in lines[index + 1:]:
                if next_line.strip() and not next_line.startswith((" ", "\t")):
                    break
                parts.append(next_line.strip())
            return clean_text(" ".join(parts), max_chars=None) or None
        if value.startswith("\"") and value.endswith("\""):
            try:
                return clean_text(json.loads(value), max_chars=None) or None
            except (json.JSONDecodeError, TypeError):
                # Many YAML strings use escape sequences not supported by JSON.
                return clean_text(value[1:-1].replace('\\"', '"'), max_chars=None) or None
        if value.startswith("'") and value.endswith("'"):
            return clean_text(value[1:-1].replace("''", "'"), max_chars=None) or None
        return clean_text(re.split(r"\s+#\s", value, maxsplit=1)[0], max_chars=None) or None
    return None


def source_markdown(html_path, site):
    """Map generated foo.hpp.html/foo.cpp.html/foo.test.cpp.html to source .md."""
    relative = html_path.relative_to(site).as_posix()
    if relative.endswith(".test.cpp.html"):
        md = relative[:-len(".test.cpp.html")] + ".test.md"
    elif relative.endswith((".hpp.html", ".cpp.html")):
        md = relative[:-len(".html")]
        md = md.rsplit(".", 1)[0] + ".md"
    else:
        return None
    candidate = ROOT / md
    return candidate if candidate.is_file() else None


def manual_description(html_path, site):
    md = source_markdown(html_path, site)
    if md is None:
        return None
    return parse_description_frontmatter(md.read_text(encoding="utf-8"))


def public_url(path, site):
    relative = path.relative_to(site).as_posix()
    if relative == "index.html":
        return BASE_URL
    if relative.endswith("/index.html"):
        relative = relative[:-len("index.html")]
    return BASE_URL + quote(relative, safe="/-._~")


def rewrite_link(href, current_url, site):
    original = html.unescape(href)
    if original.startswith(("#", "mailto:", "tel:", "javascript:", "data:")):
        return original
    url = urlsplit(urljoin(current_url, original))
    if (url.scheme, url.netloc) != (BASE.scheme, BASE.netloc):
        return original
    if not url.path.startswith(BASE.path):
        return original
    relative = unquote(url.path[len(BASE.path):])
    if not relative or relative.endswith("/") or relative.endswith(".html"):
        return original
    if not (site / (relative + ".html")).is_file():
        return original
    url = url._replace(path=url.path + ".html")
    if original.startswith(("https://", "http://")):
        return urlunsplit(url)
    if original.startswith("/"):
        return urlunsplit(("", "", url.path, url.query, url.fragment))
    parts = urlsplit(original)
    return urlunsplit(("", "", parts.path + ".html", parts.query, parts.fragment))


def sync_jsonld(source, description):
    if not description:
        return source

    def replace(match):
        try:
            data = json.loads(match.group(2))
        except json.JSONDecodeError:
            return match.group(0)
        # The generated Jekyll SEO schema is a WebPage JSON-LD object.
        if not isinstance(data, dict) or "description" not in data:
            return match.group(0)
        schema_type = data.get("@type", "")
        if schema_type not in ("WebPage", "Article", "TechArticle"):
            return match.group(0)
        data["description"] = description
        payload = json.dumps(data, ensure_ascii=False, separators=(",", ":"))
        payload = payload.replace("</", "<\\/")
        return match.group(1) + payload + match.group(3)

    return LD_JSON.sub(replace, source)


def finalize_html(path, site):
    source = path.read_text(encoding="utf-8")
    if not HEAD_OPEN.search(source) or not HEAD_CLOSE.search(source):
        return None  # oj-verify's auxiliary fragments, including bits/stdc++.h.html

    canonical = public_url(path, site)
    changed_links = 0

    def fix_anchor(match):
        nonlocal changed_links
        tag = match.group(0)

        def fix_href(m):
            nonlocal changed_links
            new = rewrite_link(m.group(3), canonical, site)
            if new == html.unescape(m.group(3)):
                return m.group(0)
            changed_links += 1
            return m.group(1) + m.group(2) + html.escape(new, quote=True) + m.group(2)

        return HREF.sub(fix_href, tag, count=1)

    source = ANCHOR.sub(fix_anchor, source)

    # Extract the Jekyll SEO Tag fallback before removing duplicate tags.
    current_meta = next(
        (attrs(m.group(0)).get("content", "") for m in META_TAG.finditer(source)
         if description_kind(m.group(0)) == "description"),
        "",
    )
    summary = manual_description(path, site) or extract_description(source) or current_meta
    summary = clean_text(summary, max_chars=None)

    source = CANONICAL_TAG.sub(
        lambda m: "" if is_canonical(m.group(0)) else m.group(0), source
    )
    # Rebuild meta tags once, avoiding conflicting Jekyll and custom descriptions.
    source = META_TAG.sub(
        lambda m: "" if description_kind(m.group(0)) else m.group(0), source
    )
    source = sync_jsonld(source, summary)

    tags = [f'<link rel="canonical" href="{html.escape(canonical, quote=True)}">']
    if summary:
        safe = html.escape(summary, quote=True)
        tags.extend([
            f'<meta name="description" content="{safe}">',
            f'<meta property="og:description" content="{safe}">',
            f'<meta name="twitter:description" content="{safe}">',
        ])
    source = HEAD_CLOSE.sub(lambda m: "\n".join(tags) + "\n" + m.group(0), source, count=1)
    path.write_text(source, encoding="utf-8")
    return changed_links, bool(summary)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--site", type=Path, default=DEFAULT_SITE)
    args = parser.parse_args()
    site = args.site.resolve()
    if not (site / "index.html").is_file():
        raise RuntimeError(f"Site index.html is missing: {site / 'index.html'}")

    pages = sorted(
        p for p in site.rglob("*.html")
        if p.name != "404.html" and not p.name.startswith("google")
    )
    links = descriptions = 0
    eligible = []
    skipped = []
    for page in pages:
        result = finalize_html(page, site)
        if result is None:
            skipped.append(page.relative_to(site).as_posix())
            continue
        count, has_description = result
        eligible.append(page)
        links += count
        descriptions += int(has_description)

    urls = sorted({public_url(p, site) for p in eligible})
    lines = [
        '<?xml version="1.0" encoding="UTF-8"?>',
        '<urlset xmlns="http://www.sitemaps.org/schemas/sitemap/0.9">',
    ]
    lines.extend(f"  <url><loc>{xml_escape(url)}</loc></url>" for url in urls)
    lines.append("</urlset>")
    output = site / "sitemap.xml"
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")
    if not output.is_file() or output.stat().st_size == 0:
        raise RuntimeError("sitemap.xml was not created")

    print(f"Finalized {len(eligible)} pages; skipped {len(skipped)} HTML fragments; "
          f"rewritten {links} links; set {descriptions} descriptions.")
    for item in skipped[:20]:
        print(f"  Skipped: {item}")
    print(f"Generated {output} with {len(urls)} URLs ({output.stat().st_size} bytes).")


if __name__ == "__main__":
    main()
