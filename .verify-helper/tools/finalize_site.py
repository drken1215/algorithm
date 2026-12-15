#!/usr/bin/env python3
"""Finalize the Jekyll _site for canonical URLs, links, descriptions, and sitemap.

Run after `bundle exec jekyll build`, before uploading the Pages artifact.
Uses only the Python standard library.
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

ANCHOR_TAG = re.compile(r"<a\b[^>]*>", re.IGNORECASE | re.DOTALL)
HREF_ATTR = re.compile(r"(\bhref\s*=\s*)([\"'])(.*?)\2", re.IGNORECASE | re.DOTALL)
HEAD_END = re.compile(r"</head\s*>", re.IGNORECASE)
META_DESCRIPTION = re.compile(
    r"<meta\b(?=[^>]*\bname\s*=\s*['\"]description['\"])[^>]*>",
    re.IGNORECASE | re.DOTALL,
)
CANONICAL_LINK = re.compile(
    r"<link\b(?=[^>]*\brel\s*=\s*['\"]canonical['\"])[^>]*>",
    re.IGNORECASE | re.DOTALL,
)


class OverviewExtractor(HTMLParser):
    """Find the first useful paragraph immediately after the 概要 heading."""

    def __init__(self):
        super().__init__(convert_charrefs=True)
        self.section_depth = 0
        self.section_seen = False
        self.heading_tag = None
        self.heading_parts = []
        self.after_overview = False
        self.in_para = False
        self.para_depth = 0
        self.parts = []
        self.summary = ""
        self.skip_depth = 0

    def handle_starttag(self, tag, attrs):
        if tag == 'section':
            self.section_depth += 1
            self.section_seen = True
        if tag in ('script', 'style'):
            self.skip_depth += 1
        if self.section_depth and not self.summary:
            if tag in ('h1', 'h2', 'h3', 'h4') and not self.in_para:
                self.heading_tag = tag
                self.heading_parts = []
            elif tag == 'p' and self.after_overview and not self.in_para:
                self.in_para = True
                self.para_depth = 1
                self.parts = []
            elif tag == 'p' and self.in_para:
                self.para_depth += 1

    def handle_endtag(self, tag):
        if self.section_depth and not self.summary:
            if self.heading_tag == tag:
                heading = re.sub(r'\s+', ' ', ''.join(self.heading_parts)).strip()
                self.after_overview = (heading == '概要' or heading.lower() == 'overview')
                self.heading_tag = None
            if tag == 'p' and self.in_para:
                self.para_depth -= 1
                if self.para_depth == 0:
                    value = re.sub(r'\s+', ' ', ''.join(self.parts)).strip()
                    if len(value) >= 25:
                        self.summary = value
                    self.in_para = False
        if tag in ('script', 'style'):
            self.skip_depth = max(0, self.skip_depth - 1)
        if tag == 'section':
            self.section_depth = max(0, self.section_depth - 1)

    def handle_data(self, data):
        if self.skip_depth:
            return
        if self.heading_tag is not None:
            self.heading_parts.append(data)
        if self.in_para:
            self.parts.append(data)


def extract_description(source):
    parser = OverviewExtractor()
    parser.feed(source)
    # A short, page-specific snippet: avoid repeating the entire article.
    text = parser.summary
