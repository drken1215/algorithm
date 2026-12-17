#!/usr/bin/env python3
"""Finalize oj-verify/Jekyll HTML before GitHub Pages upload.

- Canonical URLs and internal .html links
- Description: homepage fixed; otherwise source Markdown front matter > first 概要 paragraph > existing meta
- Optional index: false, and noindex for pages without corresponding .md
- Synchronize og/twitter descriptions and WebPage JSON-LD
- Emit a sitemap of indexable HTML pages only

Standard-library only. Run after `jekyll build`, before artifact upload.
"""
import argparse
import html
import json
import re
from html.parser import HTMLParser
from pathlib import Path
from urllib.parse import quote, unquote, urljoin, urlsplit, urlunsplit
from xml.sax.saxutils import escape as xml_escape

BASE_URL = "https://drken1215.github.io/algorithm/"
BASE = urlsplit(BASE_URL)
ROOT = Path(__file__).resolve().parents[2]
DEFAULT_SITE = ROOT / ".verify-helper/markdown/_site"
HOME_TITLE = "けんちょんのアルゴリズム集 | 競技プログラミングや研究開発のための C++ 実装例"
HOME_DESCRIPTION = (
    "データ構造やネットワークフローなど、さまざまな分野のアルゴリズムを C++ で実装しています。"
    "競技プログラミングやアルゴリズム系の研究開発といった場面で、"
    "自由に「実装例」「ライブラリ」として使用してください。"
)
HEAD_OPEN = re.compile(r"<head\b[^>]*>", re.I)
HEAD_CLOSE = re.compile(r"</head\s*>", re.I)
ANCHOR = re.compile(r"<a\b[^>]*>", re.I | re.S)
HREF = re.compile(r"(\bhref\s*=\s*)([\"'])(.*?)\2", re.I | re.S)
META = re.compile(r"<meta\b[^>]*>", re.I | re.S)
LINK = re.compile(r"<link\b[^>]*>", re.I | re.S)
ATTR = re.compile(r"([\w:-]+)\s*=\s*([\"'])(.*?)\2", re.I | re.S)
TITLE = re.compile(r"<title\b[^>]*>.*?</title\s*>", re.I | re.S)
JSON_LD = re.compile(r'(<script\b[^>]*\btype\s*=\s*[\"\']application/ld\+json[\"\'][^>]*>)(.*?)(</script\s*>)', re.I | re.S)
TEX_MAP = {r"\le": "≤", r"\leq": "≤", r"\ge": "≥", r"\geq": "≥", r"\times": "×",
           r"\cdot": "·", r"\infty": "∞", r"\lt": "<", r"\gt": ">",
           r"\neq": "≠", r"\ne": "≠", r"\mid": "|", r"\in": "∈", r"\to": "→"}

def attrs(tag):
    return {m.group(1).lower(): html.unescape(m.group(3)) for m in ATTR.finditer(tag)}

def plain(text):
    return re.sub(r"\s+", " ", html.unescape(text)).strip()

def shorten(text, limit=120):
    if len(text) <= limit:
        return text
    cut = text.rfind("。", 0, limit)
    return text[:cut + 1] if cut >= 40 else text[:limit].rstrip() + "…"

def frontmatter(path):
    """Read simple YAML keys (single-line quoted/plain or |/> block scalar).
    Deliberately does not attempt to implement all of YAML. Front matter values
    used here are description/index; other YAML keys are untouched by Jekyll.
    """
    if path is None or not path.is_file():
        return None
    text = path.read_text(encoding="utf-8-sig")
    lines = text.splitlines()
    if not lines or lines[0].strip() != "---":
        return {}
    end = next((i for i in range(1, len(lines)) if lines[i].strip() == "---"), None)
    if end is None:
        return {}
    data = {}
    i = 1
    while i < end:
        match = re.match(r"^([A-Za-z_][\w-]*):\s*(.*)$", lines[i])
        if not match:
            i += 1
            continue
        key, value = match.groups()
        if value in ("|", "|-", ">", ">-"):
            marker = value[0]
            parts = []
            i += 1
            while i < end and (not lines[i].strip() or lines[i].startswith((" ", "\t"))):
                parts.append(lines[i].strip())
                i += 1
            value = (" ".join(p for p in parts if p) if marker == ">" else "\n".join(parts)).strip()
            data[key] = value
            continue
        value = value.strip()
        if len(value) >= 2 and value[0] == value[-1] and value[0] in ('"', "'"):
            if value[0] == "'":
                value = value[1:-1].replace("''", "'")
            else:
                # Preserve ordinary Japanese text and YAML-safe escapes.
                value = value[1:-1].replace('\\"', '"').replace('\\\\', '\\')
        data[key] = value.strip()
        i += 1
    return data

def tex_to_text(tex):
    tex = tex.replace(r"\{", "\x00").replace(r"\}", "\x01")   # エスケープされた波括弧を退避
    tex = re.sub(r"\\[,;:! ]|\\\\", " ", tex)                 # \, \; \! \\ などは空白に
    for k, v in TEX_MAP.items():
        tex = re.sub(re.escape(k) + r"(?![A-Za-z])", v, tex)
    tex = re.sub(r"\\(?:mathrm|mathit|text|operatorname)\{([^}]*)\}", r"\1", tex)
    tex = re.sub(r"\\([A-Za-z]+)", r"\1", tex)
    tex = tex.replace("{", "").replace("}", "")
    return re.sub(r" +", " ", tex.replace("\x00", "{").replace("\x01", "}"))

class OverviewExtractor(HTMLParser):
    def __init__(self):
        super().__init__(convert_charrefs=True)
        self.heading = None
        self.heading_text = []
        self.after = False
        self.paragraph = False
        self.paragraph_text = []
        self.ignore = 0
        self.summary = ""
        self.math = 0

    def handle_starttag(self, tag, attributes):
        a = dict(attributes)
        if tag == "script" and (a.get("type") or "").startswith("math/tex"):
            self.math += 1          # 数式は本文として拾う
            return
        if tag in ("script", "style", "pre"):   # インライン code は拾う
            self.ignore += 1
        if self.ignore or self.summary:
            return
        if tag in ("h1", "h2", "h3", "h4"):
            self.heading = tag
            self.heading_text = []
        elif tag == "p" and self.after:
            self.paragraph = True
            self.paragraph_text = []

    def handle_data(self, data):
        if self.ignore or self.summary:
            return
        if self.math:
            data = tex_to_text(data)
        if self.heading is not None:
            self.heading_text.append(data)
        if self.paragraph:
            self.paragraph_text.append(data)

    def handle_endtag(self, tag):
        if tag == "script" and self.math:
            self.math -= 1
            return
        if tag in ("script", "style", "pre") and self.ignore:
            self.ignore -= 1
            return
        if self.ignore:
            return
        if tag == self.heading:
            self.after = plain("".join(self.heading_text)) in ("概要", "Overview", "問題概要")
            self.heading = None
        if tag == "p" and self.paragraph:
            candidate = plain("".join(self.paragraph_text))
            # Skip formula-only and short paragraphs; prefer natural-language text.
            if len(candidate) >= 30 and re.search(r"[ぁ-んァ-ン一-龥]{3}|[A-Za-z]{4}\s+[A-Za-z]{4}", candidate):
                self.summary = shorten(candidate)
            self.paragraph = False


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


def source_markdown(path, site, root):
    relative = path.relative_to(site).as_posix()
    if relative == "index.html":
        return root / "README.md"
    if relative.endswith("/index.html"):
        return None
    # foo.hpp.html -> foo.md; foo.test.cpp.html -> foo.test.md
    if relative.endswith((".hpp.html", ".cpp.html")):
        return root / re.sub(r"\.(?:hpp|cpp)\.html$", ".md", relative)
    return None


def rewrite_link(href, current_url, site):
    original = html.unescape(href)
    if original.startswith(("#", "mailto:", "tel:", "javascript:", "data:")):
        return original
    absolute = urlsplit(urljoin(current_url, original))
    if (absolute.scheme, absolute.netloc) != (BASE.scheme, BASE.netloc):
        return original
    if not absolute.path.startswith(BASE.path):
        return original
    relative = unquote(absolute.path[len(BASE.path):])
    if not relative or relative.endswith(("/", ".html")):
        return original
    if not (site / (relative + ".html")).is_file():
        return original
    if original.startswith(("https://", "http://")):
        return urlunsplit(absolute._replace(path=absolute.path + ".html"))
    if original.startswith("/"):
        return urlunsplit(("", "", absolute.path + ".html", absolute.query, absolute.fragment))
    parts = urlsplit(original)
    return urlunsplit(("", "", parts.path + ".html", parts.query, parts.fragment))


def meta_tag(*, name=None, prop=None, content=""):
    ident = f'name="{name}"' if name else f'property="{prop}"'
    return f'<meta {ident} content="{html.escape(content, quote=True)}">'


def get_meta(source, *, name=None, prop=None):
    for match in META.finditer(source):
        a = attrs(match.group(0))
        if (name and a.get("name", "").lower() == name.lower()) or (prop and a.get("property", "").lower() == prop.lower()):
            return a.get("content", "")
    return ""


def remove_meta(source, *, name=None, prop=None):
    def remove(match):
        a = attrs(match.group(0))
        if (name and a.get("name", "").lower() == name.lower()) or (prop and a.get("property", "").lower() == prop.lower()):
            return ""
        return match.group(0)
    return META.sub(remove, source)


def sync_json_ld(source, description, canonical):
    def update_node(node):
        if isinstance(node, list):
            for item in node:
                update_node(item)
        elif isinstance(node, dict):
            kind = node.get("@type", "")
            if kind == "WebPage" or (isinstance(kind, list) and "WebPage" in kind):
                if description:
                    node["description"] = description
                node["url"] = canonical
            for key in ("@graph", "mainEntity"):
                if key in node:
                    update_node(node[key])

    def update(match):
        try:
            obj = json.loads(match.group(2))
            update_node(obj)
            return match.group(1) + json.dumps(obj, ensure_ascii=False, separators=(",", ":")).replace("</", "<\\/") + match.group(3)
        except (ValueError, TypeError):
            return match.group(0)
    return JSON_LD.sub(update, source)


def finalize_html(path, site, root):
    source = path.read_text(encoding="utf-8")
    if not HEAD_OPEN.search(source) or not HEAD_CLOSE.search(source):
        return None
    canonical = public_url(path, site)
    relative = path.relative_to(site).as_posix()
    is_home = relative == "index.html"
    md = source_markdown(path, site, root)
    front = frontmatter(md)
    has_md = md is not None and md.is_file()
    index_raw = str((front or {}).get("index", "")).strip().lower()
    if index_raw not in ("", "true", "false"):
        raise RuntimeError(f"Invalid index: {index_raw!r} in {md}; use true, false, or empty")
    indexable = is_home or (has_md and index_raw != "false")
    rewritten = 0

    def fix_anchor(m):
        nonlocal rewritten
        def fix_href(h):
            nonlocal rewritten
            new = rewrite_link(h.group(3), canonical, site)
            if new != html.unescape(h.group(3)):
                rewritten += 1
                return h.group(1) + h.group(2) + html.escape(new, quote=True) + h.group(2)
            return h.group(0)
        return HREF.sub(fix_href, m.group(0), count=1)

    source = ANCHOR.sub(fix_anchor, source)

    # Homepage must use its own description, not a paragraph after 概要.
    if is_home:
        chosen = HOME_DESCRIPTION
    else:
        chosen = plain((front or {}).get("description", ""))
        if not chosen:
            chosen = extract_description(source)
        if not chosen:
            chosen = get_meta(source, name="description")

    # Collapse duplicate metadata while preserving other head entries.
    source = LINK.sub(lambda m: "" if attrs(m.group(0)).get("rel", "").lower() == "canonical" else m.group(0), source)
    for tag in ("description", "robots"):
        source = remove_meta(source, name=tag)
    source = remove_meta(source, prop="og:description")
    source = remove_meta(source, name="twitter:description")
    tags = [f'<link rel="canonical" href="{html.escape(canonical, quote=True)}">']
    if chosen:
        tags.extend((meta_tag(name="description", content=chosen),
                     meta_tag(prop="og:description", content=chosen),
                     meta_tag(name="twitter:description", content=chosen)))
    if not indexable:
        tags.append(meta_tag(name="robots", content="noindex,follow"))
    source = HEAD_CLOSE.sub(lambda m: "\n" + "\n".join(tags) + "\n" + m.group(0), source, count=1)
    source = sync_json_ld(source, chosen, canonical)
    if is_home:
        source = TITLE.sub("<title>" + html.escape(HOME_TITLE) + "</title>", source, count=1)
        source = META.sub(lambda m: meta_tag(prop="og:title", content=HOME_TITLE)
                          if attrs(m.group(0)).get("property", "").lower() == "og:title"
                          else meta_tag(name="twitter:title", content=HOME_TITLE)
                          if attrs(m.group(0)).get("name", "").lower() == "twitter:title"
                          else m.group(0), source)
    path.write_text(source, encoding="utf-8")
    return rewritten, bool(chosen), indexable, has_md


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--site", type=Path, default=DEFAULT_SITE)
    p.add_argument("--root", type=Path, default=ROOT)
    args = p.parse_args()
    site = args.site.resolve()
    root = args.root.resolve()
    if not (site / "index.html").is_file():
        raise RuntimeError(f"Missing site index: {site / 'index.html'}")
    pages = sorted(p for p in site.rglob("*.html") if p.name != "404.html" and not p.name.startswith("google"))
    indexable_urls = []
    count_links = count_descriptions = count_noindex = 0
    fragments = []
    for page in pages:
        result = finalize_html(page, site, root)
        if result is None:
            fragments.append(page.relative_to(site).as_posix())
            continue
        links, desc, indexable, has_md = result
        count_links += links
        count_descriptions += desc
        if indexable:
            indexable_urls.append(public_url(page, site))
        else:
            count_noindex += 1
    urls = sorted(set(indexable_urls))
    if BASE_URL not in urls:
        raise RuntimeError("Homepage missing from sitemap")
    sitemap = site / "sitemap.xml"
    xml = ['<?xml version="1.0" encoding="UTF-8"?>',
           '<urlset xmlns="http://www.sitemaps.org/schemas/sitemap/0.9">']
    xml.extend(f'  <url><loc>{xml_escape(url)}</loc></url>' for url in urls)
    xml.append('</urlset>')
    sitemap.write_text("\n".join(xml) + "\n", encoding="utf-8")
    print(f"Finalized {len(pages) - len(fragments)} HTML pages: {len(urls)} indexed in sitemap, "
          f"{count_noindex} noindex, {len(fragments)} fragments skipped; "
          f"{count_links} links rewritten, {count_descriptions} descriptions.")
    for item in fragments[:10]:
        print("  Skipped fragment:", item)
    print("Generated:", sitemap)


if __name__ == "__main__":
    main()
